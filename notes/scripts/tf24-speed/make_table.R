## Tabulate the runs saved by run_one.R, against the reference arm REF at the
## same set and horizon.
##
## Usage: Rscript make_table.R <dir of rds> [out.md]
args <- commandArgs(TRUE)
files <- list.files(args[1], pattern = "\\.rds$", full.names = TRUE)
rs <- lapply(files, readRDS)
row <- function(r) {
  data.frame(set = r$set, years = r$years, arm = r$arm, threads = r$threads,
             eta = r$eta,
             rdmax = if (is.null(r$rooting_depth_max)) NA_real_ else r$rooting_depth_max, odelia = r$packages$odelia[["version"]],
             substep = r$ctrl$ode_soil_substep, scale_soil = r$ctrl$ode_tol_scale_soil,
             tol = r$ctrl$ode_tol_rel, layers = length(r$soil_layer_widths),
             depth = sum(r$soil_layer_widths), complete = r$complete,
             steps = r$steps, rejections = r$rejections, attempts = r$attempts,
             wall = r$wall, offspring = r$offspring, height = r$height_max)
}
d <- do.call(rbind, lapply(rs, row))
if (!all(d$complete)) stop("Runs that did not finish: ", paste(files[!d$complete], collapse = ", "))
key <- paste(d$set, d$years, d$arm, d$threads)
if (anyDuplicated(key)) stop("More than one run of ", paste(unique(key[duplicated(key)]), collapse = ", "))
## A run's result does not depend on its threads, so one run per arm serves.
first_of <- function(x) x[!duplicated(paste(x$set, x$years)), ]
ref <- first_of(d[d$arm == "REF", c("set", "years", "eta", "rdmax", "offspring", "height")])
names(ref)[3:6] <- c("eta_ref", "rdmax_ref", "offspring_ref", "height_ref")
d <- merge(d, ref, by = c("set", "years"), all.x = TRUE)
## A run at another root profile is another model, so REF does not measure its error.
same_model <- d$eta == d$eta_ref & mapply(identical, d$rdmax, d$rdmax_ref)
d$err_offspring <- ifelse(same_model, d$offspring / d$offspring_ref - 1, NA)
d$err_height <- ifelse(same_model, d$height / d$height_ref - 1, NA)
r1 <- first_of(d[d$arm == "R1", c("set", "years", "attempts")])
names(r1)[3] <- "attempts_R1"
d <- merge(d, r1, by = c("set", "years"), all.x = TRUE)
d$speedup_vs_R1 <- d$attempts_R1 / d$attempts
arm_order <- c("R0", "R1", "R2", "R3", "R4", "S1", "S2", "S3", "S4", "REF", "REF9")
d <- d[order(d$set, d$years, match(d$arm, arm_order), d$threads), ]

pct <- function(x) ifelse(is.na(x), "", sprintf("%+.3f%%", 100 * x))
tab <- data.frame(
  set = d$set, years = d$years, arm = d$arm, threads = d$threads, eta = d$eta,
  rooting_depth_max = d$rdmax,
  odelia = d$odelia, substep = d$substep, scale_soil = d$scale_soil, tol = d$tol,
  steps = d$steps, rejections = d$rejections, attempts = d$attempts,
  `R1/attempts` = sprintf("%.2f", d$speedup_vs_R1), wall_s = sprintf("%.0f", d$wall),
  offspring = sprintf("%.6g", d$offspring), tallest_m = sprintf("%.6f", d$height),
  err_offspring = pct(d$err_offspring), err_tallest = pct(d$err_height),
  check.names = FALSE)
md <- c(paste0("| ", paste(names(tab), collapse = " | "), " |"),
        paste0("|", paste(rep("---", ncol(tab)), collapse = "|"), "|"),
        apply(tab, 1, function(x) paste0("| ", paste(trimws(x), collapse = " | "), " |")))
if (length(args) >= 2L) writeLines(md, args[2]) else writeLines(md)
invisible(d)
