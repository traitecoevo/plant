# Cohorts rated on worker copies of their strategy (Patch::rate_cohorts_on_workers)
# give the run that rating them one after another gives, to the last bit: the
# states, the steps, the seed output, the clamp and operating-point tallies, the
# recorded leaf points, and the error where there is one.
#
# The comparisons here are made on one thread. A negative `threads` deals the
# cohorts over that many worker copies, last first, so every cohort is rated on
# a copy other than its neighbour's and in the opposite order to the plain loop.
# That shows, with nothing left to chance, whether a result depends on the copy
# it was computed on, on what the strategy rated before it, or on the order the
# workers' results are put back in. Each run also has to say it used workers,
# because one that quietly did not passes every comparison.

worker_control <- function(...) {
  Control(node_density_coordinate = "birth_date", ode_tol_rel = 1e-6,
          ode_tol_abs = 1e-6, ...)
}

# One species of `model` on twelve introductions over six years, dense enough
# to shade itself.
worker_stand <- function(model, birth_rate = 10, lifetime = 6, n = 12) {
  p <- testing_parameters(model)
  p$max_patch_lifetime <- lifetime
  p <- add_strategies(p, trait_matrix(0.0825, "lma"),
                      hyperpar = default_hyperpar(model), birth_rate = birth_rate)
  thin_node_schedule(p, n)
}

worker_environment <- function(model) {
  env <- Environment(model)
  env$set_soil_water_state(rep(0.428 * 0.5, env$get_soil_number_of_depths()))
  env$extrinsic_drivers_set_constant("rainfall", 1)
  env
}

worker_solver <- function(p, threads, env = NULL, control = worker_control(),
                          keep_states = FALSE) {
  types <- extract_RcppR6_template_types(p, "Parameters")
  if (is.null(env)) {
    env <- worker_environment(types[[1]])
  }
  solver <- do.call("DeterministicPatchRunner", types)(p, env, empty_events(),
                                                       control)
  solver$threads <- threads
  solver$keep_states <- keep_states
  solver
}

# Everything a run leaves that a caller can read. The tallies exist only for
# the models that declare a census.
worker_outputs <- function(solver) {
  model <- extract_RcppR6_template_types(solver$parameters, "Parameters")[[1]]
  out <- list(ode_state = solver$patch$ode_state,
              ode_times = solver$ode_times,
              ode_step_sizes = solver$ode_step_sizes,
              net_reproduction_ratios = solver$patch$net_reproduction_ratios,
              offspring_production = solver$patch$offspring_production)
  if (model %in% c("TF24", "TF24f")) {
    out$clamps <- census_clamp_counts(solver, model)
    out$kinds <- census_operating_point_counts(solver, model)
  }
  out
}

# Tests of threads use two, never more: R CMD check allows a test two cores.

# `p` run plainly and dealt over three worker copies: the two runs' outputs,
# having checked that the second used workers and the first did not.
worker_pair <- function(p, ...) {
  plain <- worker_solver(p, 1L, ...)
  plain$run()
  dealt <- worker_solver(p, -3L, ...)
  dealt$run()
  expect_identical(plain$cohorts_rated_on_workers, 0)
  expect_gt(dealt$cohorts_rated_on_workers, 0)
  list(plain = worker_outputs(plain), dealt = worker_outputs(dealt),
       plain_solver = plain, dealt_solver = dealt)
}

for (model in c("TF24", "TF24f", "TF24t", "TF24w")) {
  test_that(paste(model, "rated on worker copies is the plain run"), {
    runs <- worker_pair(worker_stand(model))
    expect_identical(runs$dealt, runs$plain)
  })
}

test_that("the operating-point tally the plain run leaves is not all zero", {
  # Or the comparisons above of it compare nothing.
  runs <- worker_pair(worker_stand("TF24"))
  expect_gt(sum(runs$plain$kinds[[1]]), 0)
})

# The stands above clamp nothing, so their clamp counts compare zeros. These
# two clamp: a soil dry enough to reach the potential's ceiling, which the
# environment counts, and a leaf cooled to its dew point in humid air, which
# the leaf counts.
dry_environment <- function() {
  env <- Environment("TF24")
  env$set_soil_water_state(rep(0.12 * 0.428, env$get_soil_number_of_depths()))
  env$extrinsic_drivers_set_constant("rainfall", 0)
  env
}
humid_stand <- function() {
  p <- worker_stand("TF24")
  p$strategies[[1]]$pars$use_energy_balance <- 1
  p
}
humid_environment <- function() {
  env <- worker_environment("TF24")
  env$extrinsic_drivers_set_constant("atm_vpd", 0.05)
  env
}

test_that("the environment's clamp counts on worker copies are the plain run's", {
  runs <- worker_pair(worker_stand("TF24"), env = dry_environment())
  expect_gt(runs$plain$clamps[1, "soil_potential_ceiling"], 0)
  expect_identical(runs$dealt, runs$plain)
})

test_that("the leaf's clamp counts on worker copies are the plain run's", {
  runs <- worker_pair(humid_stand(), env = humid_environment())
  expect_gt(runs$plain$clamps[1, "vpd_leaf_floor"], 0)
  expect_identical(runs$dealt, runs$plain)
})

test_that("worker copies on the height coordinate are the plain run", {
  # The density's rate there takes a second rate evaluation at a displaced
  # height, on a copy of the individual that holds the borrowed strategy.
  control <- Control(ode_tol_rel = 1e-6, ode_tol_abs = 1e-6)
  runs <- worker_pair(worker_stand("TF24"), control = control)
  expect_identical(runs$dealt, runs$plain)
})

test_that("worker copies with the leaf's energy balance on are the plain run", {
  p <- worker_stand("TF24")
  p$strategies[[1]]$pars$use_energy_balance <- 1
  runs <- worker_pair(p)
  expect_identical(runs$dealt, runs$plain)
})

test_that("worker copies with sapwood acclimation on are the plain run", {
  # Two further leaf solves for each cohort, each of which puts the leaf back.
  p <- worker_stand("TF24")
  p$strategies[[1]]$pars$a_sw <- 0.5
  runs <- worker_pair(p)
  expect_identical(runs$dealt, runs$plain)
})

test_that("worker copies of two species are the plain run", {
  p <- testing_parameters("TF24")
  p$max_patch_lifetime <- 6
  p <- add_strategies(p, trait_matrix(c(0.0825, 0.15), "lma"),
                      hyperpar = default_hyperpar("TF24"), birth_rate = c(10, 5))
  full <- p$node_schedule_times[[1]]
  keep <- full[round(seq(1, length(full), length.out = 10))]
  p$node_schedule_times <- list(keep, keep)
  runs <- worker_pair(p)
  expect_identical(runs$dealt, runs$plain)
})

test_that("worker copies under the absorbing top layer are the plain run", {
  # Retired cohorts are not rated, so the last rated cohort is not the last.
  p <- testing_parameters("TF24")
  p$fitness_weighting <- "none"
  p$max_patch_lifetime <- 25
  p <- add_strategies(p, trait_matrix(c(0.0825, 2), c("lma", "hmat")),
                      hyperpar = default_hyperpar("TF24"), birth_rate = 1)
  p$node_schedule_times <- list(node_schedule_times_periodic(0, 25, 1))
  env <- Environment("TF24")
  env$extrinsic_drivers_set_constant("rainfall", 1)
  control <- Control(node_density_coordinate = "birth_date", absorb_epsilon = 0.05,
                     ode_step_size_max = 0.05)
  runs <- worker_pair(p, env = env, control = control)
  expect_gt(runs$plain_solver$patch$species[[1]]$top_layer$density, 0)
  expect_identical(runs$dealt, runs$plain)
})

test_that("the leaf points worker copies record are the plain run's", {
  # The sweep places every leaf at the point its run recorded, in the order the
  # run solved them, so a record out of order gives another gradient or none.
  p <- tf24_fitness_stand_parameters()
  plain <- worker_solver(p, 1L, env = tf24_half_wet_environment(),
                         keep_states = TRUE)
  plain$run()
  dealt <- worker_solver(p, -3L, env = tf24_half_wet_environment(),
                         keep_states = TRUE)
  dealt$run()
  expect_gt(dealt$cohorts_rated_on_workers, 0)
  expect_identical(stand_gradient(dealt, hyperpar = NULL),
                   stand_gradient(plain, hyperpar = NULL))
})

test_that("a trait written into the live strategy reaches the worker copies", {
  # The trait difference moves each trait in place and takes the stand's rates
  # again. A worker copy kept from the run would rate its cohorts at the
  # trait's old value.
  p <- tf24_fitness_stand_parameters()
  plain <- worker_solver(p, 1L, env = tf24_half_wet_environment())
  plain$run()
  dealt <- worker_solver(p, -3L, env = tf24_half_wet_environment())
  dealt$run()
  before <- dealt$cohorts_rated_on_workers
  difference <- ladder_rhs_trait_difference_tf24(dealt$patch, 1e-6)
  expect_gt(dealt$cohorts_rated_on_workers, before)
  expect_identical(difference,
                   ladder_rhs_trait_difference_tf24(plain$patch, 1e-6))
  expect_true(any(difference != 0))
})

test_that("a cohort that cannot be rated fails on a worker as it does plainly", {
  # One cohort among the workers' is put below its stem's terminal segment,
  # where the rates refuse it. The workers' attempt is dropped and the plain
  # loop rates the stand again, so the error is the plain loop's.
  p <- worker_stand("TF24")
  plain <- worker_solver(p, 1L)
  plain$run()
  dealt <- worker_solver(p, -3L)
  dealt$run()

  refused <- function(solver) {
    patch <- solver$patch
    heights <- patch$species[[1]]$heights
    low <- heights
    low[4] <- 1e-4
    set_node_states(patch, "height", low)
    error <- tryCatch({
      patch$ode_rates
      NULL
    }, error = function(e) list(message = conditionMessage(e), class = class(e)))
    # And the patch rates as before once the cohort is put back.
    set_node_states(patch, "height", heights)
    list(error = error, rates = patch$ode_rates)
  }
  expected <- refused(plain)
  expect_match(expected$error$message, "shorter than its stem's terminal segment")
  before <- dealt$cohorts_rated_on_workers
  expect_identical(refused(dealt), expected)
  # Only the evaluation after the refused one counts: a dropped attempt rates
  # nothing.
  expect_identical(dealt$cohorts_rated_on_workers - before,
                   length(plain$patch$species[[1]]$heights) - 1)

  # And on two threads, where the error is raised on a thread that is not R's.
  two <- worker_solver(p, 2L)
  two$run()
  expect_identical(refused(two), expected)
})

test_that("a run with refused stages leaves the plain run's tallies", {
  # The leaf's root-find is held to too few iterations to converge everywhere,
  # so stages are refused, each attempt by the workers is dropped and the
  # stage is rated again. The counts the dropped attempts made must not stay.
  # Where a leaf copy cannot count alone, a dropped attempt's leaf clamps do
  # stay (see rate_cohorts_on_workers), so this needs the leaf that can.
  control <- worker_control(ci_niter = 20)
  for (threads in c(-3L, 2L)) {
    outputs <- lapply(c(1L, threads), function(n) {
      solver <- worker_solver(humid_stand(), n, env = humid_environment(),
                              control = control)
      error <- tryCatch({
        solver$run()
        NULL
      }, error = conditionMessage)
      c(worker_outputs(solver), list(error = error))
    })
    expect_gt(outputs[[1]]$clamps[1, "vpd_leaf_floor"], 0)
    expect_identical(outputs[[2]], outputs[[1]])
  }
})

test_that("stop() on a worker raises an exception a thread may throw", {
  # Rcpp::stop's exception takes a stack trace through state that is R's
  # thread's alone, so a worker's stop is a plain exception, which the patch
  # drops before running the evaluation again where Rcpp::stop is safe.
  expect_identical(
    test_stop_as_worker(),
    c(stop = "Rcpp::exception", stop_as_worker = "std::runtime_error",
      check_length_as_worker = "std::runtime_error",
      stop_afterwards = "Rcpp::exception"))
})

test_that("a worker thread computes at the calling thread's floating-point settings", {
  # A thread does not start with the settings of the one that hands it work.
  # With the caller rounding upwards, work handed to another thread has to
  # round upwards too. Where a thread started plainly also differs from the
  # caller as it stands, say so: there every cohort rated on a worker would
  # show it.
  got <- test_worker_arithmetic()
  expect_false(identical(got$caller, got$plain))
  expect_gt(got$off_caller, 0)
  expect_identical(got$off_caller_same, got$off_caller)
  if (!identical(got$fresh, got$plain)) {
    cat(sprintf("  a thread started plainly computes %s where the caller computes %s\n",
                paste(sprintf("%.17g", got$fresh), collapse = " "),
                paste(sprintf("%.17g", got$plain), collapse = " ")))
  }
})


for (model in c("TF24", "TF24f", "TF24t", "TF24w")) {
  test_that(paste(model, "rated on two threads is the run on one"), {
    p <- worker_stand(model)
    one <- worker_solver(p, 1L)
    one$run()
    two <- worker_solver(p, 2L)
    two$run()
    expect_gt(two$cohorts_rated_on_workers, 0)
    expect_identical(worker_outputs(two), worker_outputs(one))
  })
}

test_that("two threads count the clamps one thread counts", {
  for (case in list(list(p = worker_stand("TF24"), env = dry_environment()),
                    list(p = humid_stand(), env = humid_environment()))) {
    one <- worker_solver(case$p, 1L, env = case$env)
    one$run()
    two <- worker_solver(case$p, 2L, env = case$env)
    two$run()
    expect_gt(two$cohorts_rated_on_workers, 0)
    expect_gt(sum(worker_outputs(one)$clamps), 0)
    expect_identical(worker_outputs(two), worker_outputs(one))
  }
})

test_that("two threads record the leaf points one thread records", {
  p <- tf24_fitness_stand_parameters()
  one <- worker_solver(p, 1L, env = tf24_half_wet_environment(),
                       keep_states = TRUE)
  one$run()
  two <- worker_solver(p, 2L, env = tf24_half_wet_environment(),
                       keep_states = TRUE)
  two$run()
  expect_gt(two$cohorts_rated_on_workers, 0)
  expect_identical(stand_gradient(two, hyperpar = NULL),
                   stand_gradient(one, hyperpar = NULL))
})

test_that("run() takes threads, and the result does not depend on them", {
  p <- worker_stand("TF24")
  env <- worker_environment("TF24")
  one <- run(p, env, worker_control())
  expect_identical(one$solver$threads, 1L)
  expect_error(run(p, env, worker_control(), threads = 0), "whole number")
  expect_error(run(p, env, worker_control(), threads = 1.5), "whole number")
  expect_error(run(p, env, worker_control(), threads = c(1, 2)), "whole number")
  expect_error(run(p, env, worker_control(), threads = 1e10), "whole number")

  two <- run(p, env, worker_control(), threads = 2)
  expect_gt(two$solver$cohorts_rated_on_workers, 0)
  expect_identical(worker_outputs(two$solver), worker_outputs(one$solver))
  expect_identical(two$offspring_production, one$offspring_production)

  # The option is the default.
  withr::local_options(plant.threads = 2L)
  by_option <- run(p, env, worker_control())
  expect_identical(by_option$solver$threads, 2L)
  expect_identical(worker_outputs(by_option$solver), worker_outputs(one$solver))
})

test_that("a process forked from this one rates its cohorts on one thread", {
  skip_on_os("windows")
  p <- worker_stand("TF24")
  # mcparallel() always forks; mclapply() on one core does not.
  forked <- parallel::mccollect(parallel::mcparallel({
    solver <- worker_solver(p, 2L)
    solver$run()
    list(on_workers = solver$cohorts_rated_on_workers,
         outputs = worker_outputs(solver))
  }))[[1]]
  here <- worker_solver(p, 1L)
  here$run()
  expect_identical(forked$on_workers, 0)
  expect_identical(forked$outputs, worker_outputs(here))
})

test_that("one worker, and a model that does not rate on workers, use none", {
  solver <- worker_solver(worker_stand("TF24"), 1L)
  solver$run()
  expect_identical(solver$cohorts_rated_on_workers, 0)

  p <- ff16_parameters(5)
  solver <- worker_solver(p, -3L, env = Environment("FF16"), control = Control())
  solver$run()
  expect_identical(solver$cohorts_rated_on_workers, 0)
})
