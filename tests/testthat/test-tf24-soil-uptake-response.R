# The soil's substeps take the uptake at each substep's own water, to first
# order, from the uptake's slopes in each layer's water
# (Control::ode_soil_uptake_response, #954).

uptake_response_stand <- function(model = "TF24", lifetime = 5, rainfall = 1,
                                  ...) {
  p0 <- testing_parameters(model)
  p0$max_patch_lifetime <- lifetime
  p <- add_strategies(p0, trait_matrix(0.1978791, "lma"))
  env <- Environment(model)
  env$extrinsic_drivers_set_constant("rainfall", rainfall)
  run(p, env, Control(ode_soil_substep = TRUE, ...))$solver
}

# The patch's soil inputs at its own state, and the uptake's slope from layer a
# in layer b's water against a central difference of the uptake in it.
uptake_slopes_and_difference <- function(patch) {
  y <- patch$ode_state
  t <- patch$time
  n <- patch$environment$get_soil_number_of_depths()
  soil <- length(y) - patch$environment$ode_size + seq_len(n)
  inputs_at <- function(state) {
    patch$set_ode_state(state, t)
    patch$ode_rates
    patch$soil_subsystem_inputs
  }
  inputs <- inputs_at(y)
  difference <- matrix(NA_real_, n, n)
  for (b in seq_len(n)) {
    d <- 1e-5 * y[soil[b]]
    up <- replace(y, soil[b], y[soil[b]] + d)
    down <- replace(y, soil[b], y[soil[b]] - d)
    difference[, b] <-
      (inputs_at(up)[seq_len(n)] - inputs_at(down)[seq_len(n)]) / (2 * d)
  }
  list(n = n, theta = y[soil], inputs = inputs,
       slopes = matrix(inputs[2 * n + seq_len(n * n)], n, n, byrow = TRUE),
       difference = difference)
}

test_that("the soil's inputs carry the uptake's own slopes in each layer's water", {
  solver <- uptake_response_stand()
  # No leaf refused its slopes, which would have zeroed the patch's.
  expect_equal(solver$patch$environment$uptake_response_refusals, 0)
  got <- uptake_slopes_and_difference(solver$patch)
  n <- got$n
  expect_length(got$inputs, n * (n + 2))
  expect_identical(got$inputs[n + seq_len(n)], got$theta)
  # The leaf's derivative, the collar's movement included, against a central
  # difference of the whole rate evaluation: 1e-9 measured.
  scale <- max(abs(got$difference))
  expect_gt(scale, 0)
  expect_lt(max(abs(got$slopes - got$difference)) / scale, 1e-6)
})

test_that("TF24f's soil takes no slopes, its collar not being the optimum", {
  got <- uptake_slopes_and_difference(uptake_response_stand("TF24f")$patch)
  expect_length(got$inputs, got$n * (got$n + 2))
  expect_true(all(got$slopes == 0))
  expect_gt(max(abs(got$difference)), 0)
})

test_that("the slopes change nothing where the soil is never substepped", {
  # Constant rain and the control not substepping: no step substeps, so the
  # soil's inputs are the uptake alone and the run is the same either way.
  p0 <- testing_parameters("TF24")
  p0$max_patch_lifetime <- 2
  p <- add_strategies(p0, trait_matrix(0.1978791, "lma"))
  run_with <- function(response) {
    run(p, Environment("TF24"),
        Control(ode_soil_uptake_response = response))$solver
  }
  on <- run_with(TRUE)
  off <- run_with(FALSE)
  expect_identical(on$ode_times, off$ode_times)
  expect_identical(on$patch$ode_state, off$patch$ode_state)
  expect_length(on$patch$soil_subsystem_inputs,
                on$patch$environment$get_soil_number_of_depths())
})

test_that("with the slopes, a stand's substepped soil takes longer steps to the same answer", {
  # Forty years at a metre of rain, where the soil's response to its own water
  # limits the steps the substeps cannot take over without the slopes: 505
  # attempts without them, 373 with, at the default tolerance.
  attempts <- function(solver) length(solver$ode_times) - 1 + solver$ode_rejections
  fitness <- function(solver) sum(solver$patch$offspring_production)
  on <- uptake_response_stand(lifetime = 40)
  off <- uptake_response_stand(lifetime = 40, ode_soil_uptake_response = FALSE)
  reference <- fitness(uptake_response_stand(lifetime = 40, ode_tol_rel = 1e-8,
                                             ode_tol_abs = 1e-8,
                                             ode_soil_uptake_response = FALSE))
  expect_lt(attempts(on), 0.85 * attempts(off))
  # Within the tolerance's budget, as without them: 6.8e-4 and 2.3e-4 measured.
  expect_lt(abs(fitness(on) / reference - 1), 2e-3)
  expect_lt(abs(fitness(off) / reference - 1), 2e-3)
})

# A year of seasonal rain, whose knots substep the soil wherever a step spans
# one, so the slopes are taken whatever ode_soil_substep says.
seasonal_rain_scenario <- function(...) {
  p0 <- testing_parameters("TF24")
  p0$max_patch_lifetime <- 1
  p <- add_strategies(p0, trait_matrix(c(0.1978791, 0.1), "lma"),
                      birth_rate = c(1, 1))
  env <- function() {
    e <- Environment("TF24")
    t <- seq(0, 1, length.out = 101)
    e$extrinsic_drivers_set_variable("rainfall", t,
                                     0.5 * (1 + 0.9 * sin(2 * pi * t)))
    e
  }
  list(p = p, env = env,
       ctrl = Control(node_density_coordinate = "birth_date", ...))
}

test_that("the gradient refuses a run whose soil takes the slopes, run or not", {
  sc <- seasonal_rain_scenario()
  # Asked before the run: the recording would run it after the check.
  fresh <- DeterministicPatchRunner("TF24", "TF24_Env")(sc$p, sc$env(),
                                                       empty_events(), sc$ctrl)
  expect_error(census_trait_gradient(fresh, "TF24"),
               "ode_soil_uptake_response = FALSE")
  ran <- run(sc$p, sc$env(), sc$ctrl, record = "states")$solver
  expect_gt(sum(lengths(ran$ode_soil_substep_ends) > 0), 0)
  expect_error(stand_gradient(ran, hyperpar = NULL),
               "ode_soil_uptake_response = FALSE")
})

test_that("a schedule recorded with the slopes one way runs only that way", {
  off <- seasonal_rain_scenario(ode_soil_uptake_response = FALSE)
  recorded <- run(off$p, off$env(), off$ctrl)$solver
  q <- pin_steps(recorded)
  expect_identical(run(q, off$env(), off$ctrl)$solver$patch$ode_state,
                   recorded$patch$ode_state)
  on <- seasonal_rain_scenario()
  expect_error(run(q, on$env(), on$ctrl), "ode_soil_uptake_response off")
})

test_that("the slopes are the same on any number of threads", {
  sc <- seasonal_rain_scenario()
  one <- run(sc$p, sc$env(), sc$ctrl, threads = 1)$solver
  two <- run(sc$p, sc$env(), sc$ctrl, threads = 2)$solver
  expect_gt(sum(lengths(one$ode_soil_substep_ends) > 0), 0)
  expect_identical(two$ode_times, one$ode_times)
  expect_identical(two$ode_soil_input_slopes, one$ode_soil_input_slopes)
  expect_identical(two$patch$ode_state, one$patch$ode_state)
})
