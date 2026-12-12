## Runs that use none of the opt-in features, and what each reports. Shared by
## test-default-baseline.R and scripts/capture-default-baseline.R. The runs go
## through run() (#428), so the capture needs a build that has it. All six
## cases were last captured at TF24's scientific version 18, in the batch NEWS
## lists (chiefly the stem's gravitational head turned on); that moved only the TF24 case (offspring production by -25%, almost all of it the
## head's). The harvest case was captured again when removals gained
## introductions around them: its offspring production moved by 1e-6.
default_baseline_cases <- function() {
  outputs <- function(solver) {
    list(ode_state = solver$patch$ode_state,
         ode_times = solver$ode_times,
         net_reproduction_ratios = solver$patch$net_reproduction_ratios,
         offspring_production = solver$patch$offspring_production)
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

  ## A short TF24 stand under constant rain, on the birth-date coordinate.
  p <- testing_parameters("TF24")
  p$max_patch_lifetime <- 5
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), hyperpar = default_hyperpar("TF24"),
                      birth_rate = 1)
  env <- Environment("TF24")
  env$extrinsic_drivers_set_constant("rainfall", 1)
  out$tf24 <- outputs(run(p, env, Control(node_density_coordinate = "birth_date",
                                          ode_step_size_max = 0.05))$solver)
  out
}
