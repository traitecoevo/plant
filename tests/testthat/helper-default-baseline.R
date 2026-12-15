## Runs that use none of the opt-in features, and what each reports. Shared by
## test-default-baseline.R and scripts/capture-default-baseline.R.
##
## What is held is what a stand run produces: its offspring, its net
## reproduction ratios, its tallest cohort and its competition at the ground
## (the leaf area index, for FF16 and TF24). With `states`, each case also
## carries the final ODE state and the steps taken, which two builds on one
## machine share bit for bit when nothing has moved, and which the recorded
## baseline does not hold: a step lands elsewhere on another platform.
default_baseline_cases <- function(states = FALSE) {
  outputs <- function(solver) {
    patch <- solver$patch
    out <- list(offspring_production = patch$offspring_production,
                net_reproduction_ratios = patch$net_reproduction_ratios,
                height_max = patch$height_max,
                competition_at_ground = patch$compute_competition(0))
    if (states) {
      out$ode_state <- patch$ode_state
      out$ode_times <- solver$ode_times
    }
    out
  }
  ff16 <- function(lifetime) {
    p <- testing_parameters("FF16")
    p$max_patch_lifetime <- lifetime
    p$node_schedule_times <- list()
    add_strategies(p, trait_matrix(0.0825, "lma"))
  }
  out <- list()

  ## FF16 and K93 on the defaults: Weibull patch ages, the height coordinate.
  out$ff16 <- outputs(run(ff16(105.32))$solver)
  p <- testing_parameters("K93")
  p <- add_strategies(p, trait_matrix(0.059, "b_0"), birth_rate = 20)
  out$k93 <- outputs(run(p)$solver)

  ## FF16 on the birth-date coordinate with a harvest, no disturbance regime.
  p <- ff16(40)
  p$fitness_weighting <- "none"
  ev <- events(node_introductions(p), harvest(time = 20, fraction = 0.3))
  out$ff16_birth_date_harvest <-
    outputs(run(p, events = ev,
                control = Control(node_density_coordinate = "birth_date"))$solver)

  ## An invasion of the default FF16 stand.
  solver <- run(ff16(105.32))$solver
  solver$run_mutant(add_mutant(ff16(105.32), trait_matrix(0.1, "lma")))
  out$ff16_invader <- outputs(solver)

  ## A resume of an FF16 stand from its export, under one regime throughout: a
  ## resume re-stamps birth weights from the resuming regime (#661), which under
  ## the Weibull moves with the lifetime.
  fixed <- function(lifetime) {
    p <- ff16(lifetime)
    p$fitness_weighting <- "none"
    p
  }
  first <- run(fixed(10))$solver
  state <- export_patch_state(first)
  p2 <- set_initial_state(fixed(20), state)
  tt <- fixed(20)$node_schedule_times[[1]]
  p2$node_schedule_times <- list(tt[tt > state$time])
  out$ff16_resumed <- outputs(run(p2)$solver)

  ## A TF24 stand under constant rain, run until it reproduces.
  p <- testing_parameters("TF24")
  p$max_patch_lifetime <- 20
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), hyperpar = default_hyperpar("TF24"),
                      birth_rate = 1)
  env <- Environment("TF24")
  env$extrinsic_drivers_set_constant("rainfall", 1)
  out$tf24 <- outputs(run(p, env)$solver)
  out
}

## The cases as one table, a row per number: the form the baseline is recorded
## and compared in.
default_baseline_table <- function(cases) {
  rows <- lapply(names(cases), function(case) {
    do.call(rbind, lapply(names(cases[[case]]), function(output) {
      value <- cases[[case]][[output]]
      data.frame(case = case, output = output, index = seq_along(value),
                 value = value)
    }))
  })
  do.call(rbind, rows)
}

read_default_baseline <- function(path) {
  utils::read.delim(path, comment.char = "#", stringsAsFactors = FALSE)
}

## Every digit of each value, under a comment line saying where it was captured.
write_default_baseline <- function(table, path) {
  table$value <- format(table$value, digits = 17, trim = TRUE)
  writeLines(sprintf("# captured on %s, %s, plant %s", R.version$platform,
                     R.version$version.string,
                     utils::packageVersion("plant")), path)
  suppressWarnings(utils::write.table(table, path, sep = "\t", quote = FALSE,
                                      row.names = FALSE, append = TRUE))
}
