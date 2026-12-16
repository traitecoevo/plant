test_that("Defaults", {
  # TF24f carries TF24's parameter struct, so its defaults are TF24's, which
  # test-model-tf24.R pins value by value.
  expected_pars <- unclass(TF24_Model()$pars)

  # Top-level strategy fields: the pars sub-object plus infrastructure, and
  # TF24f's acclimation gain.
  expected_top <- c("pars", "control", "collect_all_auxiliary",
                    "birth_rate_x", "birth_rate_y", "is_variable_birth_rate",
                    "birth_rate_interpolation",
                    "k_acclim")

  s <- TF24f_Model()
  expect_inherits(s, "TF24f_Model")

  expect_identical(sort(names(s)), sort(expected_top))
  expect_identical(s$control, Control())
  expect_identical(s$collect_all_auxiliary, FALSE)
  expect_identical(s$birth_rate_x, numeric(0))
  expect_identical(s$birth_rate_y, c(1.0))
  expect_identical(s$is_variable_birth_rate, FALSE)

  pars_keys <- sort(names(expected_pars))
  expect_identical(sort(names(s$pars)), pars_keys)
  expect_identical(unclass(s$pars)[pars_keys], expected_pars[pars_keys])
})

test_that("TF24f validates acclimation knobs", {
  # k_acclim must be finite and >= 0.
  p1 <- testing_parameters("TF24f") |>
    add_strategies(trait_matrix(0.0825, "lma"), birth_rate = 20)
  s1 <- p1$strategies[[1]]; s1$k_acclim <- -1; p1$strategies[[1]] <- s1
  expect_error(run(p1), "k_acclim")
})

test_that("TF24f collect_all_auxiliary option", {

  s <- TF24f_Model()
  p <- TF24f_Individual(s)
  expect_equal(p$aux_size, 16)
  expect_equal(length(p$internals$auxs), 16)
expect_equal(p$aux_names, c(
    "competition_effect",
    "height_inverse",
    "net_mass_production_dt",
    "root_mass",
    "opt_psi_leaf",
    "opt_root_psi",
    "transpiration",
    "E_up_",
    "profit",
    "shadow_cost",
    "stom_cond_CO2",
    "assimilation",
    "Tleaf", "leaf_marginal_return", "sapwood_marginal_return",
    "maintenance_flux"
  ))

  s <- TF24f_Model(collect_all_auxiliary=TRUE)
  expect_true(s$collect_all_auxiliary)
  p <- TF24f_Individual(s)
  expect_equal(p$aux_size, 17)
  expect_equal(length(p$internals$auxs), 17)
  expect_equal(p$aux_names, c(
    "competition_effect",
    "height_inverse",
    "net_mass_production_dt",
    "root_mass",
    "opt_psi_leaf",
    "opt_root_psi",
    "transpiration",
    "E_up_",
    "profit",
    "shadow_cost",
    "stom_cond_CO2",
    "assimilation",
    "Tleaf", "leaf_marginal_return", "sapwood_marginal_return",
    "maintenance_flux", "area_sapwood"
  ))
})

test_that("TF24f_Model hyper-parameterisation", {
  s <- TF24f_Model()

  # lma
  lma <- c(0.1,1)
  ret <- default_hyperpar("TF24")(trait_matrix(lma, "lma"), s)

  expect_true(all(c("lma", "k_l", "r_l") %in% colnames(ret)))
  expect_equal(ret[, "lma"], lma)
  expect_equal(ret[, "k_l"], c(1.46678,0.028600), tolerance=1e-5)
  expect_equal(ret[, "r_l"], c(505.33080, 220.63308), tolerance=1e-5)

  # wood density
  rho <- c(200,300)
  tf24f_hyperpar_rho <- default_hyperpar("TF24", B_hks2 = 1)
  ret <- tf24f_hyperpar_rho(trait_matrix(rho, "rho"), s)
  expect_true(all(c("rho", "TF24_cost_scale", "r_s", "r_b") %in% colnames(ret)))
  expect_equal(ret[, "rho"], rho)
  expect_equal(ret[, "TF24_cost_scale"], 7.5 * (rho / 608)^(-1), tolerance = 1e-8)
  expect_equal(ret[, "r_s"], c(20.06000,13.37333), tolerance=1e-5)
  expect_equal(ret[, "r_b"], 2*ret[, "r_s"])

  # sapwood conductivity and hydraulic traits
  K_s <- c(1, 2, 3)
  ret <- default_hyperpar("TF24")(trait_matrix(K_s, "K_s"), s)
  expect_true(all(c("K_s", "stem_P50", "stem_b", "psi_crit") %in% colnames(ret)))
  # B_c2 = 0 makes stem_c the default at every K_s, so the filter drops it.
  expect_false("stem_c" %in% colnames(ret))
  expect_equal(ret[, "K_s"], K_s)
  expect_true(all(diff(ret[, "stem_P50"]) < 0))

  # vcmax_25 contributes to leaf N and therefore respiration
  vcmax_25 <- c(0, 96, 160)
  ret <- default_hyperpar("TF24")(trait_matrix(vcmax_25, "vcmax_25"), s)
  expect_true(all(c("vcmax_25", "r_l") %in% colnames(ret)))
  expect_equal(ret[, "vcmax_25"], vcmax_25)
  expect_true(all(diff(ret[, "r_l"]) > 0))

  # seed mass
  omega <- 3.8e-5*c(1,2,3)
  ret <- default_hyperpar("TF24")(trait_matrix(omega, "omega"), s)
  expect_true(all(c("omega", "a_f3") %in% colnames(ret)))
  expect_equal(ret[, "omega"], omega)
  expect_equal(ret[, "a_f3"], 3*omega)

  expect_false(any(c("a_p1", "a_p2") %in% colnames(ret)))


  ## Empty trait matrix:
  ret <- default_hyperpar("TF24")(trait_matrix(numeric(0), "lma"), s)
  expect_equal(ret, trait_matrix(numeric(0), "lma"))
})

test_that("the TF24 trade-off function sources k_I from the strategy", {
  m <- trait_matrix(c(96, 120), "vcmax_25")

  s <- TF24f_Model()
  expect_equal(s$pars$k_I, 0.5)
  ret <- default_hyperpar("TF24")(m, s)

  s2 <- TF24f_Model()
  s2$pars$k_I <- 0.8
  ret2 <- default_hyperpar("TF24")(m, s2)

  # TF24f now follows TF24's updated hyperparameterisation, which no longer
  # computes the legacy assimilation-fit columns a_p1/a_p2 from k_I.
  expect_equal(ret, ret2, tolerance = 1e-12)
})

test_that("narea calculation", {
  x <- c(1.38, 3.07, 2.94)
  p0 <- TF24f_Parameters()
  m <- trait_matrix(x, "hmat")
  expect_silent(sl <- plant:::generate_strategy(p0, m, hyperpar = default_hyperpar("TF24"), birth_rate = 1.0))

  cmp <- lapply(x, function(xi) generate_strategy(p0, trait_matrix(xi, "hmat"), hyperpar = default_hyperpar("TF24"), birth_rate = 1.0)[[1]])
  expect_equal(sl, cmp)
})

# TF24f is TF24 with a plastic hydraulic operating point: instead of solving the
# leaf's optimal root-collar potential afresh at every step (as TF24 does), it
# carries an extra ODE state `collar_position`, the logit of the collar's
# position between the wet and dry ends of its feasible interval, which climbs
# the exact gradient of profit at the gain `k_acclim`.
#
# We do NOT re-pin a full demographic regression here -- that is TF24's job, and
# the two strategies share all of that machinery. Instead this integration test
# targets what is *unique* to TF24f, cheaply: (1) it runs end-to-end, (2) the
# acclimation/gradient feedback is actually live (the gain materially changes
# fitness), and (3) in the strong-acclimation limit it reproduces TF24's
# directly-optimised result. The short patch + low hmat configuration matches
# test-model-tf24.R so the cross-strategy comparison in (3) is like-for-like.

tf24f_stand <- function(strat, lifetime = 5, lma = 0.0825, k_acclim = NULL) {
  p <- testing_parameters(strat)
  p$max_patch_lifetime <- lifetime
  p <- add_strategies(p, trait_matrix(c(lma, 5), c("lma", "hmat")),
                      hyperpar = default_hyperpar(strat), birth_rate = list(20))
  if (!is.null(k_acclim)) {
    s <- p$strategies[[1]]
    s$k_acclim <- k_acclim
    p$strategies[[1]] <- s
  }
  p
}

# A five-layer soil under a rain that moves the feasible interval through the
# year: dry pulses, where profit still rises at the interval's dry end for half
# of each year, or a seasonal rain, where shaded plants sit at its wet end.
tf24f_soil <- function(strat, rain, lifetime = 10) {
  env <- Environment(strat)
  env$set_soil_number_of_depths(5)
  env$set_soil_water_state(rep(0.2, 5))
  x <- seq(0, lifetime, length.out = if (rain == "dry pulses") 400 else 100)
  y <- if (rain == "dry pulses") 0.9 * pmax(sin(2 * pi * x), 0)
       else 0.25 * sin(2 * pi * x) + 1
  env$extrinsic_drivers_set_variable("rainfall", x = x, y = y)
  env
}

test_that("acclimation runs, is active, and converges to TF24", {

  # (1) The acclimation state is part of the ODE system (TF24 has no such
  #     state), and a full patch runs end-to-end to a finite, positive
  #     offspring count.
  expect_true("collar_position" %in% TF24f_Individual()$ode_names)
  at_gain <- function(k) {
    run(tf24f_stand("TF24f", k_acclim = k), Environment("TF24f"),
        Control())$offspring_production
  }
  fast <- at_gain(10)
  expect_length(fast, 1)
  expect_true(is.finite(fast) && fast > 0)

  # (2) Acclimation is genuinely active: the gain k_acclim materially changes
  #     fitness, so the tracked position is feeding back into the demography
  #     rather than being a no-op.
  #
  #     ⚠️ Offspring production is NOT monotone in k_acclim: it has a minimum
  #     near 0.1, so two gains on either side of it can sit at the same height
  #     and differ by little with the feedback fully live. The contrast is the
  #     range over three gains that span the minimum. Measured here at hmat = 5,
  #     max_patch_lifetime = 5, on the birth-date coordinate TF24f defaults to:
  #
  #       k_acclim                      0.01     0.1      1       10      100
  #       root_depth_shape_eta = 1     253.8   229.9   273.0   286.7   287.9
  #       root_depth_shape_eta = 0.2   358.1   306.1   312.4   321.9   322.7
  #
  #     The range over 0.01, 0.1 and 1 is 19% and 17% of its minimum.
  gains <- vapply(c(0.01, 0.1, 1), at_gain, numeric(1))
  expect_gt(diff(range(gains)) / min(gains), 0.1)

  # (3) As the acclimation gain grows, TF24f tracks the optimum that TF24
  #     computes directly each step, so its offspring production converges
  #     onto TF24's. Measured gap against TF24 as the gain rises:
  #
  #       k_acclim                      1       3       10      30      100
  #       root_depth_shape_eta = 1     5.3%    1.6%    0.47%   0.15%   0.046%
  #       root_depth_shape_eta = 0.2   3.2%    1.0%    0.27%   0.084%  0.024%
  #
  #     TF24 is integrated to 1e-6 here. Monotone to zero from k = 1, which is
  #     what makes this a tracking lag and not a structural divergence between
  #     the two strategies.
  tight <- Control()
  tight$ode_tol_rel <- 1e-6
  tight$ode_tol_abs <- 1e-6
  tf24 <- run(tf24f_stand("TF24"), Environment("TF24"), tight)$offspring_production
  converged <- at_gain(100)
  expect_equal(converged, tf24, tolerance = 1e-3)
  # ...and the approach is monotone: a higher gain is never further away.
  expect_lt(abs(converged - tf24), abs(fast - tf24))
})

test_that("under drought the barrier holds the position, and TF24f follows TF24", {
  # Under dry pulses profit still rises at the dry end of the feasible interval
  # for about half of each year, and the interval itself moves by megapascals
  # as the soil dries and rewets. The position is the collar's place between
  # the ends, so it moves with them. At k_acclim = 100 it climbs to the dry end
  # within a dry spell and the barrier holds it there, near 10: above 9.21, the
  # logit of 1 - seed_margin, where a newborn with its optimum on that end is
  # seated, so the dynamics reached it; and bounded, where without the barrier
  # it would run on by about 20 in each dry spell. At k_acclim = 30 and
  # root_depth_shape_eta = 1 the position peaks at 9.49, barely off where a
  # newborn is seated, so it no longer shows the climb; at 100 it reaches the
  # dry end at either eta.
  #
  # The pulses peak at 0.9 m/yr, about 0.29 m a year, dry for half of each
  # year. At 0.3 m/yr, with fine roots spread down the profile
  # (root_depth_shape_eta = 1), the stand barely reproduces (1.03 under TF24
  # against 26.5 at eta 0.2), and a relative gap on so small a number wanders
  # with the gain (+29%, -10%, -5% at 1, 10, 30). Measured gap in offspring
  # production against TF24 at the default tolerance, and the largest
  # position:
  #
  #   k_acclim                        1       10      30      100
  #   eta = 1 (TF24 104.1)  gap    +2.2%   -4.0%   -1.8%   -0.45%
  #                         max     9.21    9.21    9.49   10.05
  #   eta = 0.2 (TF24 65.7) gap    +3.7%   -2.9%   -0.6%   +0.08%
  #                         max     9.21    9.40   10.00   10.01
  lifetime <- 10
  at_gain <- function(k) {
    run(tf24f_stand("TF24f", lifetime, lma = 0.07, k_acclim = k),
        tf24f_soil("TF24f", "dry pulses"), Control(), record = "steps")
  }
  tf24 <- run(tf24f_stand("TF24", lifetime, lma = 0.07),
              tf24f_soil("TF24", "dry pulses"), Control())$offspring_production
  expect_equal(at_gain(1)$offspring_production, tf24, tolerance = 0.08)
  fast <- at_gain(100)
  expect_equal(fast$offspring_production, tf24, tolerance = 0.03)
  # NA pads the nodes not yet born at a step; a NaN is a position that failed.
  position <- tidy(fast)$species$collar_position
  expect_false(any(is.nan(position)))
  expect_gt(max(position, na.rm = TRUE), 9.3)
  expect_lt(max(position, na.rm = TRUE), 12)
})

# One individual at a given position, in a soil and light that keep its leaf
# open: the collar it is evaluated at, and the position's rate.
tf24f_at_position <- function(z, k_acclim = 1) {
  s <- TF24f_Model()
  s$k_acclim <- k_acclim
  ind <- TF24f_Individual(s)
  ind$set_state("height", 5)
  ind$set_state("collar_position", z)
  ind$compute_rates(tf24f_open_soil())
  vars <- ind$internals
  list(collar = stats::setNames(vars$auxs, ind$aux_names)[["opt_root_psi"]],
       rate = vars$rates[ind$ode_names == "collar_position"])
}

tf24f_open_soil <- function() {
  env <- TF24_Environment()
  env$extrinsic_drivers_set_constant("SWdown", 1800 / (0.5 * 4.57))
  env$set_soil_number_of_depths(5)
  env$set_soil_water_state(rep(0.25, 5))
  env
}

test_that("a position names the collar a + (b - a) u between the ends", {
  logistic <- function(z) 1 / (1 + exp(-z))
  collar <- function(z) tf24f_at_position(z)$collar
  # The ends from two positions, then every other position from them.
  width <- (collar(2) - collar(-2)) / (logistic(2) - logistic(-2))
  wet_end <- collar(0) - width / 2
  expect_gt(width, 1)
  expect_gt(wet_end, 0)
  for (z in c(-12, -5, 1, 5, 12)) {
    expect_equal(collar(z), wet_end + width * logistic(z), tolerance = 1e-10)
  }
})

test_that("the position's rate is k [(b - a) dP/dpsi - 2 mu sinh z]", {
  # The gain multiplies the whole rate, and at zero the position is frozen.
  expect_identical(tf24f_at_position(1, k_acclim = 0)$rate, 0)
  expect_equal(tf24f_at_position(1, k_acclim = 3)$rate,
               3 * tf24f_at_position(1)$rate, tolerance = 1e-12)
  # In the middle the barrier is nothing, and profit rises towards a drier
  # collar in this soil and light.
  expect_gt(tf24f_at_position(0)$rate, 0)
  # Far towards the dry end the barrier is nearly the whole rate, 1.5e-3 of it
  # left to the marginal at z = 20: mu is barrier_fraction (1e-5) of
  # TF24_cost_scale.
  mu <- 1e-5 * TF24f_Model()$pars$TF24_cost_scale
  expect_equal(tf24f_at_position(20)$rate, -2 * mu * sinh(20),
               tolerance = 5e-3)
})

test_that("a newborn is seated at TF24's optimum", {
  seated <- function(model) {
    ind <- get(paste0(model, "_Individual"))()
    env <- tf24f_open_soil()
    ind$set_initial_states(env)
    ind$compute_rates(env)
    vars <- ind$internals
    list(collar = stats::setNames(vars$auxs, ind$aux_names)[["opt_root_psi"]],
         rate = vars$rates[ind$ode_names == "collar_position"])
  }
  tf24f <- seated("TF24f")
  # The collar is TF24's but for the seed's margin, 1e-4 of the interval at
  # most; and at the optimum the marginal is nothing, so the position rests.
  expect_equal(tf24f$collar, seated("TF24")$collar, tolerance = 1e-4)
  expect_lt(abs(tf24f$rate), 0.01)
})

test_that("offspring production is smooth in a trait at the interval's ends", {
  # Under a seasonal rain shaded plants sit at the wet end of the interval,
  # where no water flows. A state clamped to that end read the no-flow marginal,
  # an exact zero beside a finite value, so offspring production jumped as a
  # trait moved: its response to lma, differenced over runs pinned to the
  # recorded steps, went from -1566 to -301,097 between relative steps of 1e-7
  # and 1e-6. A smooth model gives the same response at every step.
  lifetime <- 10
  ctrl <- Control()
  env <- function() tf24f_soil("TF24f", "seasonal")
  base <- run(tf24f_stand("TF24f", lifetime, lma = 0.07), env(), ctrl,
              record = "states")$solver
  pinned <- base$parameters
  pinned$ode_times <- base$ode_times
  pinned$ode_step_sizes <- base$ode_step_sizes
  pinned$ode_soil_input_slopes <- base$ode_soil_input_slopes
  pinned$ode_soil_substep_ends <- base$ode_soil_substep_ends
  at <- function(factor) {
    q <- pinned
    q$strategies[[1]]$pars$lma <- q$strategies[[1]]$pars$lma * factor
    run(q, env(), ctrl)$offspring_production
  }
  # d(offspring) / d(ln lma), centred, on the pinned steps.
  response <- function(rel) (at(1 + rel) - at(1 - rel)) / (2 * rel)
  expect_lt(response(1e-4), -1000)
  expect_equal(response(1e-6), response(1e-4), tolerance = 1e-3)
})

# Water mass-balance: the transpiration integrated up the stem side of every
# individual must match the water depleted from the soil on the root side. This
# exercises the coupled soil-water / hydraulics machinery end-to-end under a
# time-varying rainfall driver.
#
# Reduced to 5 soil depths (from 15) purely for speed -- ~5x faster with no
# material change to the closure.
#
# Two-sided check (#533): the original assertion was one-sided (1 - ratio < tol),
# which could only catch the stem side falling *below* the root side, not an
# overshoot. The overshoot it would otherwise have masked is a short-patch
# transient, not a conservation gap: the end-of-patch closure converges to 1.0 as
# the patch lengthens (ratio ~1.25 at lifetime 2 -> ~1.01 at lifetime 10 -> ~1.00
# at lifetime 40), because the size distribution and the tracked leaf states are
# still equilibrating early in a short patch. We therefore run a longer patch
# (lifetime 10, ~2.4s) where instantaneous flux balance has settled and assert a
# genuine two-sided closure |1 - ratio| < tol.

test_that("E conservation", {

  max_patch_lifetime <- 10
  p0 <- testing_parameters("TF24f")
  p0$max_patch_lifetime <- max_patch_lifetime
  traits <- trait_matrix(c(0.07), c("lma"))
  p1 <- add_strategies(p0, traits)

  env <- Environment("TF24f")
  env$set_soil_number_of_depths(5)
  env$set_soil_water_state(rep(c(0.2), times = 5))
  x <- seq(0, max_patch_lifetime, length.out = 100)
  y <- 0.25 * sin(2 * pi * x) + 1
  env$extrinsic_drivers_set_variable("rainfall", x = x, y = y)
  ctrl <- Control()

  # The stem side is the stand's transpiration at the end; the root side is the
  # depletion differenced over the record before it. A census stop puts that
  # record 1e-3 years before the end, so both are rates at one time. Without
  # it the record before is the last introduction, a year earlier, and the
  # closure reads how far the end's rate sits from its year's mean under the
  # seasonal rain (0.956 at root_depth_shape_eta = 0.2, 0.914 at 1) instead of
  # conservation. Measured over the short interval: 0.9983 and 0.9987.
  results <- tidy(run(p1, env = env, control = ctrl,
                      events = events(census(max_patch_lifetime - 1e-3)),
                      record = "steps"))

  results %>%
    expand_state() %>%
    purrr::pluck("species") %>%
    dplyr::mutate(E_indiv = E_up_ * area_leaf * 60 * 60 * 12 * 365 / 1000) %>%
    integrate_over_size_distribution() %>%
    dplyr::pull(E_indiv) -> stem_side

  results$env$soil_moist_cumulative_flux %>%
    dplyr::mutate(
      root_side = (sum_resource_depletion - dplyr::lag(sum_resource_depletion)) /
                  (time - dplyr::lag(time))) -> root_side

  closure <- (stem_side / root_side$root_side[-1])[length(stem_side)]
  expect_equal(closure, 1, tolerance = 1e-2)
})

test_that("TF24f AD gradient tracks TF24 (#527)", {
  # End-to-end regression: with the exact AD/IFT gradient, a TF24f patch tracks
  # the TF24 (full-optimisation) patch closely at a moderate acclimation gain.
  #
  # Short patch + low hmat (matching the offspring-arrival / acclimation tests):
  # the tracking property is about per-step optimisation accuracy, not patch
  # length, so a 5-year patch reproduces it (cohorts agree to <1% at every step)
  # while running ~35x faster than the default horizon.
  base <- function(type) {
    p0 <- testing_parameters(type)
    p0$max_patch_lifetime <- 5
    add_strategies(p0, trait_matrix(c(0.0825, 5), c("lma", "hmat")),
                   hyperpar = default_hyperpar(type), birth_rate = 20)
  }
  ref <- tidy(run(base("TF24"), record = "steps"))$species

  p <- base("TF24f")
  s <- p$strategies[[1]]
  s$k_acclim <- 10
  p$strategies[[1]] <- s
  res <- tidy(run(p, record = "steps"))$species

  expect_equal(nrow(res), nrow(ref))
  dh <- abs(res$height - ref$height)
  expect_gt(mean(dh <= 0.01 * pmax(ref$height, 1e-3), na.rm = TRUE), 0.90)
  expect_lt(median(dh, na.rm = TRUE), 0.05)
})
