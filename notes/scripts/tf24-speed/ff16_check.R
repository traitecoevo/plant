## FF16 has no substepped subsystem, so it must give the same bits on both
## stacks: a check that the two libraries differ only in odelia's coupling error.
##
## Usage: Rscript ff16_check.R run <lib> <out.rds>
##        Rscript ff16_check.R compare <a.rds> <b.rds>
args <- commandArgs(TRUE)
if (args[1] == "run") {
  if (!dir.exists(args[2])) stop("No library at ", args[2])
  .libPaths(c(args[2], .Library))
  suppressPackageStartupMessages(library(plant))
  stopifnot(startsWith(find.package("plant"), normalizePath(args[2])))
  res <- plant::run(plant::default_parameters("FF16"))
  saveRDS(list(odelia = as.character(packageVersion("odelia")), lib = find.package("plant"),
               offspring = res$offspring_production, ode_times = res$solver$ode_times,
               rejections = res$solver$ode_rejections, state = res$solver$patch$ode_state),
          args[3])
  cat("odelia", as.character(packageVersion("odelia")), "offspring",
      format(res$offspring_production, digits = 17), "steps", length(res$solver$ode_times) - 1L,
      "rejections", res$solver$ode_rejections, "\n")
} else {
  a <- readRDS(args[2]); b <- readRDS(args[3])
  stopifnot(a$odelia != b$odelia, a$lib != b$lib)
  same <- vapply(c("offspring", "ode_times", "rejections", "state"),
                 function(k) identical(a[[k]], b[[k]]), logical(1))
  print(same)
  cat(if (all(same)) "FF16 bit-identical between odelia" else "FF16 DIFFERS between odelia",
      a$odelia, "and", b$odelia, "\n")
  if (!all(same)) quit(status = 1)
}
