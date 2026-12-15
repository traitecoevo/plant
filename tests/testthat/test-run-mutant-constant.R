# Invaders of a stand at a fixed point (#519): the resident makes one field, and
# an invader stands in it, constant, for its whole life
# (DeterministicPatchRunner$run_mutant_constant,
# fixed_point_fitness). The referee is the same cohort born into the running
# stand, which sees the field the stand actually makes.

ff16_fixed_point <- function(b = 1, t_eq = 300, absorb = 0.02, by = 1) {
  p <- testing_parameters("FF16")
  p$fitness_weighting <- "none"
  p$max_patch_lifetime <- t_eq + 1
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = b)
  p$node_schedule_times <- list(node_schedule_times_periodic(0, t_eq + 1, by))
  ctrl <- Control(node_density_coordinate = "birth_date", absorb_epsilon = absorb)
  solver <- DeterministicPatchRunner("FF16", "FF16_Env")(p, Environment("FF16"), empty_events(), ctrl)
  solver$run_to(t_eq)
  list(solver = solver, p = p, ctrl = ctrl, t_eq = t_eq, b = b)
}

# The cohorts of each strategy born at the reading year, run out `life` years in
# the stand itself. A window over that year exempts them from absorption.
in_stand_fitness <- function(fp, lma, life = 400) {
  p <- fp$p
  p$max_patch_lifetime <- fp$t_eq + life
  p$node_schedule_times <- list(node_schedule_times_periodic(0, fp$t_eq + life, 1))
  p <- add_strategies(p, trait_matrix(lma, "lma"),
                      birth_rate = fp$b * 1e-6)
  p$node_schedule_times[[2]] <- fp$t_eq
  p <- fitness_window(p, fp$t_eq, fp$t_eq + 1)
  solver <- run(p, control = fp$ctrl)$solver
  sp <- solver$patch$species
  S_D <- p$strategies[[1]]$pars$S_D
  c(resident = sp[[1]]$net_reproduction_ratio_by_node[sp[[1]]$node_times == fp$t_eq] * S_D,
    invader = sp[[2]]$net_reproduction_ratio_by_node[[1]] * S_D)
}

test_that("an invader in the fixed point's constant field scores its cohort in the stand", {
  fp <- ff16_fixed_point()
  lma <- c(0.0825, 0.06, 0.1)
  in_field <- fixed_point_fitness(fp$solver, fp$p, trait_matrix(lma, "lma"), grid_tol = NULL)
  expect_true(all(is.finite(in_field)) && all(in_field > 0))
  for (k in seq_along(lma)) {
    ref <- in_stand_fitness(ff16_fixed_point(), lma[k])
    expect_equal(in_field[[k]], ref[["invader"]], tolerance = 2e-3)
  }
  # The resident's own strategy scores the resident's own cohort.
  expect_equal(in_field[[1]], in_stand_fitness(ff16_fixed_point(), 0.0825)[["resident"]],
               tolerance = 2e-3)
  # A thicker-leaved invader does better in this closed canopy, a thinner one
  # worse: the field is the resident's, not an empty patch's.
  expect_gt(in_field[[3]], in_field[[1]])
  expect_lt(in_field[[2]], in_field[[1]])
})

test_that("every invader stands in the field taken at the first call", {
  fp <- ff16_fixed_point(t_eq = 150)
  a <- fixed_point_fitness(fp$solver, fp$p, trait_matrix(0.1, "lma"), grid_tol = NULL)
  # Run again alone, the same strategy takes the same steps in the same field.
  expect_identical(fixed_point_fitness(fp$solver, fp$p, trait_matrix(0.1, "lma"), grid_tol = NULL), a)
  # Beside another it shares their step sequence, so it agrees to the solver's
  # tolerance rather than bit for bit.
  b <- fixed_point_fitness(fp$solver, fp$p, trait_matrix(c(0.06, 0.1), "lma"), grid_tol = NULL)
  expect_equal(b[[2]], a, tolerance = 1e-3)
})

test_that("a constant field keeps the environment's own state", {
  # TF24's soil is part of the field. Held, the patch stands in it whatever state
  # it is set to, and the soil's own rates are zero, so it does not move either.
  p <- testing_parameters("TF24")
  p$fitness_weighting <- "none"
  p$max_patch_lifetime <- 6
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), hyperpar = default_hyperpar("TF24"),
                      birth_rate = 1)
  p$node_schedule_times <- list(0:5)
  env <- Environment("TF24")
  env$extrinsic_drivers_set_constant("rainfall", 1)
  ctrl <- Control(node_density_coordinate = "birth_date", ode_step_size_max = 0.05)
  solver <- DeterministicPatchRunner("TF24", "TF24_Env")(p, env, empty_events(), ctrl)
  solver$run_to(5)
  pa <- solver$patch
  n_env <- pa$environment$ode_size
  y <- pa$ode_state
  soil <- tail(y, n_env)
  expect_true(any(tail(pa$ode_rates, n_env) != 0))
  pa$use_current_field()
  expect_true(pa$has_constant_field)
  expect_true(all(tail(pa$ode_rates, n_env) == 0))
  # A state with other soil water: the patch still stands in the constant soil.
  y_dry <- y
  y_dry[length(y) - n_env + 1] <- soil[[1]] / 2
  pa$set_ode_state(y_dry, pa$time)
  expect_identical(tail(pa$ode_state, n_env), soil)
  pa$clear_constant_field()
  expect_false(pa$has_constant_field)
  expect_true(any(tail(pa$ode_rates, n_env) != 0))
  # Through the deterministic runner, the invader runs in it and the
  # deterministic runner clears it afterwards.
  R <- fixed_point_fitness(solver, p, trait_matrix(0.0825, "lma"), lifetime = 200,
                           survival_tol = 1, grid_tol = NULL)
  expect_true(is.finite(R))
  expect_false(solver$patch$has_constant_field)
})

test_that("a constant field is cleared once the invaders have run", {
  # A later run of the deterministic runner builds its own field: a rerun of the invaders'
  # parameters is a fresh run of them, not another constant-field one.
  fp <- ff16_fixed_point(t_eq = 150)
  in_field <- fixed_point_fitness(fp$solver, fp$p, trait_matrix(0.1, "lma"), grid_tol = NULL)
  fp$solver$run()
  rerun <- fp$solver$patch$species[[1]]$net_reproduction_ratio_by_node[[1]] *
    fp$p$strategies[[1]]$pars$S_D
  pm <- fp$solver$parameters
  fresh <- run(pm, control = fp$ctrl)$solver
  expect_identical(rerun, fresh$patch$species[[1]]$net_reproduction_ratio_by_node[[1]] *
                     fp$p$strategies[[1]]$pars$S_D)
  expect_false(isTRUE(all.equal(rerun, in_field)))
})

test_that("a field taken inside an interval scores as one taken at its start", {
  # Between two introductions the field swings; on a grid fine enough for a
  # fixed point the swing is small, which is the check a coarse grid fails.
  fp <- ff16_fixed_point(t_eq = 150)
  at_start <- fixed_point_fitness(fp$solver, fp$p, trait_matrix(0.1, "lma"), grid_tol = NULL)
  p <- fp$p
  p$max_patch_lifetime <- 150.5
  mid <- run(p, control = fp$ctrl)$solver
  at_mid <- fixed_point_fitness(mid, p, trait_matrix(0.1, "lma"), grid_tol = NULL)
  expect_equal(at_mid, at_start, tolerance = 1e-2)
})

test_that("a constant field needs a resident to take it from", {
  p <- testing_parameters("FF16")
  p$fitness_weighting <- "none"
  p <- add_strategies(p, trait_matrix(0.0825, "lma"))
  solver <- DeterministicPatchRunner("FF16", "FF16_Env")(p, Environment("FF16"), empty_events(),
                                 Control(node_density_coordinate = "birth_date"))
  expect_error(solver$run_mutant_constant(p), "fixed point")
})

test_that("an invader that outlives its run is refused", {
  fp <- ff16_fixed_point(t_eq = 100)
  expect_error(fixed_point_fitness(fp$solver, fp$p, trait_matrix(0.0825, "lma"),
                                   lifetime = 20),
               "still alive")
  # Survival since establishment, not since seed: in a dense stand a seedling's
  # establishment is far below any tolerance, and a cohort cut off before it
  # reproduces must still count as alive.
  dense <- ff16_fixed_point(b = 68.867, t_eq = 150)
  expect_error(fixed_point_fitness(dense$solver, dense$p, trait_matrix(0.06, "lma"),
                                   lifetime = 40),
               "still alive")
})

## The parameters fixed_point_fitness() builds for one invader.
constant_invader <- function(fp, lma, lifetime = 200) {
  pm <- add_mutant(fp$p, trait_matrix(lma, "lma"), birth_rate = list(1))
  pm$fitness_weighting <- "none"
  pm$max_patch_lifetime <- lifetime
  pm$node_schedule_times <- list(0)
  pm$initial_time <- 0
  pm$ode_times <- numeric(0)
  pm$ode_step_sizes <- numeric(0)
  pm
}

test_that("a gradient refuses a run made in a constant field, after it is cleared", {
  ## The field is cleared when run_mutant_constant() returns, but the outputs, and
  ## any recording, were made in it.
  fp <- ff16_fixed_point(t_eq = 60, absorb = 0)
  fp$solver$run_mutant_constant(constant_invader(fp, 0.1))
  expect_false(fp$solver$patch$has_constant_field)
  expect_error(stand_gradient(fp$solver, metrics = "leaf_area", hyperpar = NULL), "constant field")
  fp <- ff16_fixed_point(t_eq = 60, absorb = 0)
  fp$solver$keep_states <- TRUE
  fp$solver$run_mutant_constant(constant_invader(fp, 0.1))
  expect_error(stand_gradient(fp$solver, metrics = "leaf_area", hyperpar = NULL), "constant field")
  ## A later run of the deterministic runner is its own, and the gradient takes it.
  fp$solver$run()
  expect_true(all(is.finite(stand_gradient(fp$solver, metrics = "leaf_area",
                                           hyperpar = NULL)$gradient)))
})

test_that("a constant field is cleared when the invaders' run fails", {
  fp <- ff16_fixed_point(t_eq = 60)
  ## With the layer on, a zero birth rate is refused at the introduction, which
  ## is inside the invaders' run.
  pm <- constant_invader(fp, 0.1)
  pm$strategies[[1]]$birth_rate_y <- 0
  expect_error(fp$solver$run_mutant_constant(pm), "birth rate zero")
  expect_false(fp$solver$patch$has_constant_field)
  ## And an invader is checked as a resident is: with no asymptote to absorb at,
  ## it is refused before it runs.
  pm <- constant_invader(fp, 0.1)
  pm$strategies[[1]]$pars$a_f2 <- -1
  expect_error(fp$solver$run_mutant_constant(pm), "a_f2")
  expect_false(fp$solver$patch$has_constant_field)
})

test_that("a coarse grid makes the fixed point a periodic orbit", {
  ## Between two introductions the field swings. At the resident's equilibrium
  ## birth rate and a cohort a year the swing is percent-level, so a field taken
  ## at an introduction is not the stand's; a cohort a quarter year shrinks it
  ## a hundredfold. Read with the resident's own strategy.
  b_star <- 68.867
  lma <- trait_matrix(0.0825, "lma")
  ## The referee runs the resident again from empty to mid-interval.
  swing <- function(by) {
    fp <- ff16_fixed_point(b = b_star, t_eq = 150, by = by)
    at_start <- fixed_point_fitness(fp$solver, fp$p, lma, grid_tol = NULL)
    p <- fp$p
    p$max_patch_lifetime <- 150 + by / 2
    tt <- p$node_schedule_times[[1]]
    p$node_schedule_times <- list(tt[tt < p$max_patch_lifetime])
    mid <- run(p, control = fp$ctrl)$solver
    at_mid <- fixed_point_fitness(mid, p, lma, grid_tol = NULL)
    c(start = at_start, mid = at_mid)
  }
  coarse <- swing(1)
  fine <- swing(0.25)
  rel <- function(R) abs(R[["mid"]] / R[["start"]] - 1)
  expect_gt(rel(coarse), 5e-3)
  expect_lt(rel(fine), 1e-3)
  expect_lt(rel(fine), rel(coarse) / 10)

  ## fixed_point_fitness() checks the grid with a copy of the resident resumed
  ## to mid-interval, which scores as the referee does, and warns on the coarse
  ## grid alone.
  fp <- ff16_fixed_point(b = b_star, t_eq = 150, by = 1)
  mid <- mid_interval_scenario(fp$solver)
  expect_equal(mid$scenario$p$max_patch_lifetime, 150.5)
  copy <- run(mid$scenario, from = mid$state)$solver
  expect_equal(copy$time, 150.5)
  expect_equal(fixed_point_fitness(copy, fp$p, lma, grid_tol = NULL), coarse[["mid"]],
               tolerance = 1e-4)
  fp <- ff16_fixed_point(b = b_star, t_eq = 150, by = 1)
  expect_warning(R <- fixed_point_fitness(fp$solver, fp$p, lma),
                 "not at a fixed point between introductions")
  expect_identical(R, coarse[["start"]])
  fp <- ff16_fixed_point(b = b_star, t_eq = 150, by = 0.25)
  expect_no_warning(R <- fixed_point_fitness(fp$solver, fp$p, lma))
  expect_identical(R, fine[["start"]])
  ## An invader far below one (R ~ 1e-23 here) moves by a larger fraction of
  ## itself on the fine grid, but not by one that could carry it across one.
  fp <- ff16_fixed_point(b = b_star, t_eq = 150, by = 0.25)
  expect_no_warning(R <- fixed_point_fitness(fp$solver, fp$p, trait_matrix(0.05, "lma")))
  expect_lt(R, 1e-10)
})

test_that("the grid check takes its copy from a plant_run as from a runner", {
  p <- testing_parameters("FF16")
  p$fitness_weighting <- "none"
  p$max_patch_lifetime <- 60
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 1)
  p$node_schedule_times <- list(node_schedule_times_periodic(0, 60, 2))
  ctrl <- Control(node_density_coordinate = "birth_date", absorb_epsilon = 0.02)
  ## Stopped at an introduction, with the control the scenario carried.
  res <- run(p, control = ctrl, until = 40)
  mid <- mid_interval_scenario(as_solver(res))
  expect_equal(mid$scenario$p$max_patch_lifetime, 41)
  expect_identical(mid$scenario$control$absorb_epsilon, 0.02)
  expect_equal(run(mid$scenario, from = mid$state)$time, 41)
  ## Run to its end, whether or not that end is an introduction, the resident
  ## has none left to resume to, and the grid goes unchecked, with a warning.
  done <- run(p, control = ctrl)
  expect_null(mid_interval_scenario(as_solver(done)))
  expect_warning(fixed_point_fitness(done, p, trait_matrix(0.0825, "lma"), lifetime = 200,
                                     survival_tol = 1),
                 "cannot be checked")
  p$max_patch_lifetime <- 41
  p$node_schedule_times <- list(node_schedule_times_periodic(0, 41, 2))
  expect_null(mid_interval_scenario(run(p, control = ctrl)$solver))
})

test_that("the grid check's copy carries a bare runner's environment and control", {
  ## TF24 under constant rain: the copy takes the soil and the driver from the
  ## runner's patch, and the control from the runner, and lands where a run from
  ## empty to the same instant does.
  p <- testing_parameters("TF24")
  p$fitness_weighting <- "none"
  p$max_patch_lifetime <- 7
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), hyperpar = default_hyperpar("TF24"),
                      birth_rate = 1)
  p$node_schedule_times <- list(0:6)
  ## Not TF24's default rainfall, which the default environment would carry.
  env <- Environment("TF24")
  env$extrinsic_drivers_set_constant("rainfall", 0.4)
  ctrl <- Control(node_density_coordinate = "birth_date", ode_step_size_max = 0.05)
  solver <- DeterministicPatchRunner("TF24", "TF24_Env")(p, env, empty_events(), ctrl)
  solver$run_to(5)
  mid <- mid_interval_scenario(solver)
  expect_identical(mid$scenario$control$ode_step_size_max, 0.05)
  copy <- run(mid$scenario, from = mid$state)$solver
  expect_equal(copy$time, 5.5)
  p$max_patch_lifetime <- 5.5
  p$node_schedule_times <- list(0:5)
  ref <- run(p, env = env, control = ctrl)$solver$patch$ode_state
  ## Entry by entry: the copy takes its own steps, so it agrees to what two
  ## step sequences agree to; in the default rain it would be off by tens of
  ## times (21 at root_depth_shape_eta = 1, 5.8 at 0.2). Each entry is read
  ## against itself or 1e-2, whichever is larger. A reserve nearly spent moves
  ## by its absolute share of that and no less: at eta 1 the third cohort's
  ## storage, at 1.9e-3, moves by 3.5e-6, which on its own value reads 1.9e-3,
  ## and the steps are capped at 0.05 years, so a tighter tolerance does not
  ## shrink it. Measured: 3.5e-4 at eta 1, 3.7e-6 at 0.2.
  y <- copy$patch$ode_state
  expect_lt(max(abs(y - ref) / pmax(abs(ref), 1e-2)), 1e-3)
})

test_that("the grid check reads half the longest species interval on", {
  ## A species introduced every 4 years swings the field over 4 years, however
  ## often another is introduced.
  p <- testing_parameters("FF16")
  p$fitness_weighting <- "none"
  p$max_patch_lifetime <- 40
  p <- add_strategies(p, trait_matrix(c(0.0825, 0.1), "lma"), birth_rate = c(1, 1))
  p$node_schedule_times <- list(node_schedule_times_periodic(0, 40, 0.25),
                                node_schedule_times_periodic(0, 40, 4))
  ctrl <- Control(node_density_coordinate = "birth_date")
  solver <- run(p, control = ctrl, until = 20)$solver
  expect_equal(solver$time, 20)
  mid <- mid_interval_scenario(solver)
  expect_equal(mid$scenario$p$max_patch_lifetime, 22)
  expect_equal(run(mid$scenario, from = mid$state)$time, 22)
})

test_that("a grid check that fails warns, and keeps the fitness", {
  fp <- ff16_fixed_point(t_eq = 60)
  R <- fixed_point_fitness(fp$solver, fp$p, trait_matrix(0.1, "lma"), grid_tol = NULL)
  fp <- ff16_fixed_point(t_eq = 60)
  local_mocked_bindings(run = function(...) stop("the copy failed"))
  expect_warning(R_failed <- fixed_point_fitness(fp$solver, fp$p, trait_matrix(0.1, "lma")),
                 "could not be checked.*the copy failed")
  expect_identical(R_failed, R)
  expect_error(fixed_point_fitness(fp$solver, fp$p, trait_matrix(0.1, "lma"), grid_tol = NA),
               "grid_tol")
})
