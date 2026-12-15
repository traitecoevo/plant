## Count what plant's solver spends on fieldtrial's parameter sets, the runs
## the science is waiting on, and fail where a set costs more than its ceiling.
## Part of the real-use gate (.github/workflows/real-use-gate.yaml).
##
## Usage, from the repository root, with plant and fieldtrial installed:
##   Rscript scripts/gate-fieldtrial-attempts.R [out.tsv]
##
## Each packaged set is run as fieldtrial's run_set() runs it, over the patch
## lifetime the set names. An attempt is a step the solver accepted or one it
## rejected, and each costs a step's rate evaluations, so attempts and not
## accepted steps are what a run cost (see ?run).
##
## scripts/gate-fieldtrial-attempts.tsv records each set's attempts, as
## counted on the gate's own runner (Linux on x86-64), and the fieldtrial
## commit they were counted at. A set fails when it does not
## finish, or when it attempts more than `headroom` above its record: where a
## step lands differs between platforms, so the count does by a few per cent,
## and a change worth knowing about moves it by more. To move a record, change
## the file in the pull request that changes the count, and say why there. A
## set that now costs less than its record by the same margin is reported, so
## that the gain is recorded and kept.
##
## A set is loaded without fieldtrial's check that it was built against the
## installed model's scientific version: a version plant has moved on from is
## fieldtrial's to follow, and is reported here beside the counts.

headroom <- 0.10

suppressPackageStartupMessages({
  library(plant)
  library(fieldtrial)
})
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) > 0) args[[1]] else
  file.path(tempdir(), "gate-fieldtrial-attempts.tsv")
message("plant from ", find.package("plant"), ", fieldtrial from ",
        find.package("fieldtrial"))

record_file <- "scripts/gate-fieldtrial-attempts.tsv"
recorded_at <- sub("^# fieldtrial ", "", readLines(record_file, n = 1))
## An installed fieldtrial does not say which commit it was built from, so the
## workflow says, in FIELDTRIAL_REF. Run by hand without it, nothing checks
## that the sets are the ones the records were counted on.
installed_at <- Sys.getenv("FIELDTRIAL_REF")
if (!nzchar(installed_at)) {
  message("FIELDTRIAL_REF is not set: the records were counted at fieldtrial ",
          recorded_at, ", and the installed one is not checked against it.")
} else if (!identical(installed_at, recorded_at)) {
  stop("The records in ", record_file, " were counted at fieldtrial ",
       recorded_at, ", and FIELDTRIAL_REF is ", installed_at,
       ". Count them again at the new commit, in the same change.")
}
record <- utils::read.delim(record_file, comment.char = "#",
                            stringsAsFactors = FALSE)

attempts_of_set <- function(name) {
  set <- parameter_set(name, check = FALSE)
  started <- proc.time()[["elapsed"]]
  res <- run_set(set)
  solver <- res$solver
  steps <- length(solver$ode_times) - 1L
  data.frame(
    set = name, years = set$p$max_patch_lifetime,
    complete = isTRUE(res$complete), steps = steps,
    rejections = solver$ode_rejections,
    attempts = steps + solver$ode_rejections,
    offspring_production = res$offspring_production[[1]],
    height_max = solver$patch$height_max,
    built_against = set$meta$plant_scientific_version,
    model = plant::model_id(set$meta$model),
    seconds = round(proc.time()[["elapsed"]] - started, 1))
}

sets <- list_sets()
unrecorded <- setdiff(sets, record$set)
if (length(unrecorded) > 0) {
  stop("No record in ", record_file, " for: ",
       paste(unrecorded, collapse = ", "))
}
counts <- do.call(rbind, lapply(sets, attempts_of_set))
counts$recorded <- record$attempts[match(counts$set, record$set)]
counts$ratio <- round(counts$attempts / counts$recorded, 3)
utils::write.table(counts, out, sep = "\t", quote = FALSE, row.names = FALSE)
print(counts, row.names = FALSE)
message("written to ", out)

drifted <- counts$built_against != counts$model
if (any(drifted)) {
  message("Built against another scientific version than the one installed: ",
          paste(counts$set[drifted], collapse = ", "))
}
cheaper <- counts$ratio < 1 - headroom
if (any(cheaper)) {
  message("Cheaper than its record by more than the headroom, so lower the ",
          "record: ", paste(counts$set[cheaper], collapse = ", "))
}
unfinished <- !counts$complete
over <- counts$ratio > 1 + headroom
if (any(unfinished | over)) {
  stop(paste(c(
    if (any(unfinished)) paste("Did not finish:",
                               paste(counts$set[unfinished], collapse = ", ")),
    if (any(over)) sprintf(
      "%s attempted %d steps, %.0f%% above its record of %d",
      counts$set[over], counts$attempts[over],
      100 * (counts$ratio[over] - 1), counts$recorded[over])),
    collapse = "\n"), call. = FALSE)
}
