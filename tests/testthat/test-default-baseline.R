## Runs that use no opt-in feature are held to a recorded baseline on every
## platform: a regression snapshot under the family's accuracy contract
## (plant-meta, governance/accuracy-contract.md), which puts two stand results
## closer than 1e-4 beyond telling apart. The cases are in
## helper-default-baseline.R and the record is written by
## scripts/capture-default-baseline.R. A value that moves by more than the
## tolerance is a real change: the pull request that moves it explains it and
## records the baseline again. The two tests below it are identities, which
## hold exactly within a build.

test_that("default runs reproduce the recorded baseline", {
  skip_on_cran()
  baseline <- read_default_baseline(test_path("test_data", "default_baseline.tsv"))
  current <- default_baseline_table(default_baseline_cases())
  ## CI keeps each platform's values, so the spread between platforms can be
  ## read off a run and a new baseline taken from any of them.
  out <- Sys.getenv("PLANT_BASELINE_OUT")
  if (nzchar(out)) {
    write_default_baseline(current, out)
  }
  key <- c("case", "output", "index")
  expect_identical(current[key], baseline[key])
  ## Each number against its own, not pooled over the table. A recorded zero
  ## has no relative difference, so only a zero matches it; a value that is not
  ## a number matches nothing.
  difference <- ifelse(baseline$value == 0,
                       ifelse(current$value == 0, 0, Inf),
                       abs(current$value / baseline$value - 1))
  moved <- which(is.na(difference) | difference > 1e-4)
  expect_identical(
    length(moved), 0L,
    info = paste(sprintf("%s %s[%d]: %.10g, recorded %.10g (%.1e apart)",
                         current$case[moved], current$output[moved],
                         current$index[moved], current$value[moved],
                         baseline$value[moved], difference[moved]),
                 collapse = "\n"))
})

test_that("snapshots read the run and do not move it", {
  snapshot_run <- function(interval) {
    p <- testing_parameters("FF16")
    p$fitness_weighting <- "none"
    p$max_patch_lifetime <- 60
    p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 1)
    p$node_schedule_times <- list(node_schedule_times_periodic(0, 60, 1))
    s <- run(p, control = Control(node_density_coordinate = "birth_date"), until = 0)$solver
    s$snapshot_interval <- interval
    s$run()
    s
  }
  a <- snapshot_run(0)
  b <- snapshot_run(5)
  expect_gt(length(b$snapshots), 10)
  expect_identical(b$patch$ode_state, a$patch$ode_state)
  expect_identical(b$ode_times, a$ode_times)
  expect_identical(b$patch$net_reproduction_ratios, a$patch$net_reproduction_ratios)
})

test_that("a fitness window weights the run and does not move it", {
  ## The window is a weighting of arrivals: the stand it weights is the stand
  ## an unweighted run makes, step for step.
  p <- testing_parameters("FF16")
  p$fitness_weighting <- "none"
  p$max_patch_lifetime <- 60
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 1)
  p$node_schedule_times <- list(node_schedule_times_periodic(0, 60, 1))
  ctrl <- Control(node_density_coordinate = "birth_date")
  a <- run(p, control = ctrl)$solver
  b <- run(fitness_window(p, 10, 30), control = ctrl)$solver
  expect_identical(b$patch$ode_state, a$patch$ode_state)
  expect_identical(b$ode_times, a$ode_times)
  expect_false(identical(b$patch$net_reproduction_ratios, a$patch$net_reproduction_ratios))
})
