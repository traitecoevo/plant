## Record what the default runs produce, for
## tests/testthat/test-default-baseline.R, which holds every platform to the
## record at the accuracy contract's 1e-4. Recorded again only when a value
## moves by more than that, in the pull request that moves it.
##
## Usage, from the repository root, against an installed plant:
##   Rscript scripts/capture-default-baseline.R [out.tsv]
##   Rscript scripts/capture-default-baseline.R --states out.rds
##
## The second form saves each case's final ODE state and steps as well. That is
## for a claim that no number moved: capture it from a build of the base and a
## build of the head on one machine and compare the two files with identical().
##
## The cases are built by default_baseline_cases(), in the test's helper, so
## the test and the capture run the same code.

args <- commandArgs(trailingOnly = TRUE)
states <- length(args) > 0 && args[[1]] == "--states"
if (states && length(args) < 2) {
  stop("Usage: Rscript scripts/capture-default-baseline.R --states out.rds")
}
library(plant)
message("plant from ", find.package("plant"))
## helper-plant.R defines testing_parameters(), which the cases use.
source("tests/testthat/helper-plant.R")
source("tests/testthat/helper-default-baseline.R")
cases <- default_baseline_cases(states = states)
if (states) {
  saveRDS(cases, args[[2]])
  message("wrote ", length(cases), " cases with their states to ", args[[2]])
} else {
  out <- if (length(args) > 0) args[[1]] else
    "tests/testthat/test_data/default_baseline.tsv"
  write_default_baseline(default_baseline_table(cases), out)
  message("wrote ", length(cases), " cases to ", out)
}
