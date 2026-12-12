## Run one arm of the TF24 speed comparison on one fieldtrial set to one
## horizon, and save what it cost and what it gave.
##
## Usage: Rscript run_one.R <arm> <set> <years> <out.rds> [threads]
##
## The arm decides the odelia version it needs, and the library is taken from
## TF24_LIB_0127 or TF24_LIB_0129 (see README.md), so a run cannot land on the
## wrong stack. The set is fieldtrial's installed one, with the arm's root
## profile, control fields and the horizon written into its YAML, so drivers
## and the node schedule are built for that lifetime.
arms <- list(
  ## eta: the set's root_depth_shape_eta; odelia: the version required;
  ## ctrl: fields written to the set's control block.
  R0   = list(eta = 0.2, odelia = "0.12.7", ctrl = list()),
  R1   = list(eta = 1,   odelia = "0.12.7", ctrl = list()),
  R2   = list(eta = 1,   odelia = "0.12.9", ctrl = list()),
  R3   = list(eta = 1,   odelia = "0.12.9", ctrl = list(ode_tol_scale_soil = 3)),
  R4   = list(eta = 1,   odelia = "0.12.7", ctrl = list(ode_tol_scale_soil = 3)),
  ## The same four with ode_soil_substep on. odelia substeps the soil on a step
  ## that spans a driver knot either way; this also substeps it where it is stiff.
  S1   = list(eta = 1,   odelia = "0.12.7", ctrl = list(ode_soil_substep = TRUE)),
  S2   = list(eta = 1,   odelia = "0.12.9", ctrl = list(ode_soil_substep = TRUE)),
  S3   = list(eta = 1,   odelia = "0.12.9", ctrl = list(ode_soil_substep = TRUE, ode_tol_scale_soil = 3)),
  S4   = list(eta = 1,   odelia = "0.12.7", ctrl = list(ode_soil_substep = TRUE, ode_tol_scale_soil = 3)),
  REF  = list(eta = 1,   odelia = "0.12.7", ctrl = list(ode_tol_rel = 1e-7, ode_tol_abs = 1e-7)),
  REF9 = list(eta = 1,   odelia = "0.12.9", ctrl = list(ode_tol_rel = 1e-7, ode_tol_abs = 1e-7)))

args <- commandArgs(TRUE)
if (length(args) < 4L) stop("Usage: Rscript run_one.R <arm> <set> <years> <out.rds> [threads]")
arm <- args[1]; name <- args[2]; years <- as.numeric(args[3]); out <- args[4]
threads <- if (length(args) >= 5L) as.integer(args[5]) else 1L
a <- arms[[arm]]
if (is.null(a)) stop("Unknown arm ", arm, "; one of ", paste(names(arms), collapse = ", "))

lib_var <- paste0("TF24_LIB_", gsub(".", "", a$odelia, fixed = TRUE))
lib <- Sys.getenv(lib_var)
if (!nzchar(lib) || !dir.exists(lib)) stop("Set ", lib_var, " to the library built with odelia ", a$odelia)
.libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages(library(fieldtrial))
if (as.character(packageVersion("odelia")) != a$odelia) {
  stop("Arm ", arm, " needs odelia ", a$odelia, "; ", lib, " loads ", packageVersion("odelia"))
}

y <- yaml::read_yaml(system.file("sets", paste0(name, ".yml"), package = "fieldtrial"))
y$pars$root_depth_shape_eta$value <- a$eta
y$run$max_patch_lifetime <- years
for (k in names(a$ctrl)) y$control[[k]] <- a$ctrl[[k]]
f <- tempfile(fileext = ".yml")
yaml::write_yaml(y, f)
set <- parameter_set(f)

## What is in effect, read back from the objects the run is given.
ctrl_fields <- c("ode_tol_rel", "ode_tol_abs", "ode_tol_scale_soil", "ode_soil_substep",
                 "ode_soil_substep_tol", "ode_step_size_max", "schedule_eps")
ctrl <- setNames(lapply(ctrl_fields, function(k) set$ctrl[[k]]), ctrl_fields)
eta <- set$p$strategies[[1]]$pars$root_depth_shape_eta
stopifnot(identical(eta, as.numeric(a$eta)), isTRUE(all.equal(set$p$max_patch_lifetime, years)))
for (k in names(a$ctrl)) stopifnot(identical(ctrl[[k]], a$ctrl[[k]]))

load_start <- system("uptime", intern = TRUE)
t0 <- proc.time()[["elapsed"]]
res <- run_set(set, threads = threads)
wall <- proc.time()[["elapsed"]] - t0
load_end <- system("uptime", intern = TRUE)

solver <- res$solver
patch <- solver$patch
used <- solver$control
stopifnot(identical(used$ode_tol_rel, ctrl$ode_tol_rel),
          identical(used$ode_tol_scale_soil, ctrl$ode_tol_scale_soil),
          identical(used$ode_soil_substep, ctrl$ode_soil_substep))
pkgs <- c("odelia", "phylloptim", "plant", "fieldtrial")
r <- list(arm = arm, set = name, years = years, threads = threads, eta = eta, ctrl = ctrl,
          soil_layer_widths = patch$environment$get_soil_layer_widths(),
          packages = lapply(setNames(pkgs, pkgs), function(p) {
            d <- packageDescription(p)
            c(version = d$Version, sha = d$RemoteSha %||% NA_character_, path = find.package(p))
          }),
          model_id = plant::model_id(set$meta$model),
          time = res$time, complete = res$complete,
          offspring = res$offspring_production, height_max = patch$height_max,
          steps = length(solver$ode_times) - 1L, rejections = solver$ode_rejections,
          attempts = length(solver$ode_times) - 1L + solver$ode_rejections,
          ode_times = solver$ode_times, ode_state = patch$ode_state,
          wall = wall, load_start = load_start, load_end = load_end)
saveRDS(r, out)
cat(sprintf("%s %s %gy threads %d odelia %s eta %g: steps %d rejections %d attempts %d offspring %.10g height %.8g wall %.1f s\n",
            arm, name, years, threads, r$packages$odelia[["version"]], eta, r$steps, r$rejections,
            r$attempts, r$offspring, r$height_max, wall))
