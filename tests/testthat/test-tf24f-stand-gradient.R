# TF24f's stand gradient: TF24's census and fitness, with the collar's tracked
# position carried through the sweep as an ODE state. Refereed against central
# differences of runs pinned to the recorded steps, as TF24's and FF16's are
# (test-tf24-fitness-gradient.R, test-ff16-stand-gradient.R).
#
# Two environments. On the default soil (five years, hmat 5, a birth rate of
# 20, as test-model-tf24f.R runs it, at two lma) the position stays near the
# middle of the feasible interval. Under dry pulses, at a gain high enough to reach it, the
# position is held at the interval's dry end through each dry spell, and the
# interval itself moves as the soil dries, so the collar's rows there are the
# end's rows.

tf24f_gradient_parameters <- function(model = "TF24f", k_acclim = 1,
                                      lifetime = 5, lma = 0.0825) {
  p <- testing_parameters(model)
  p$max_patch_lifetime <- lifetime
  p <- add_strategies(p, trait_matrix(c(lma, 5), c("lma", "hmat")),
                      hyperpar = default_hyperpar(model), birth_rate = 20)
  if (model == "TF24f") {
    s <- p$strategies[[1]]
    s$k_acclim <- k_acclim
    p$strategies[[1]] <- s
  }
  p
}

tf24f_dry_pulses <- function(lifetime) {
  env <- Environment("TF24f")
  env$set_soil_number_of_depths(5)
  env$set_soil_water_state(rep(0.2, 5))
  x <- seq(0, lifetime, length.out = 400)
  env$extrinsic_drivers_set_variable("rainfall", x = x,
                                     y = 0.3 * pmax(sin(2 * pi * x), 0))
  env
}

# The stand the dry-pulse tests run at lma: five years at k_acclim = 10, on
# twenty introductions.
tf24f_dry_parameters <- function(lma) {
  thin_node_schedule(
    tf24f_gradient_parameters(k_acclim = 10, lifetime = 5, lma = lma), 20)
}

# The test stand of `model` at `k_acclim` in its default environment, run once
# and recorded: three tests below read it.
tf24f_default_run <- local({
  cache <- list()
  function(model = "TF24f", k_acclim = 1) {
    key <- paste(model, k_acclim)
    if (is.null(cache[[key]])) {
      cache[[key]] <<- run(tf24f_gradient_parameters(model, k_acclim),
                           Environment(model), Control(),
                           record = "states")$solver
    }
    cache[[key]]
  }
})

# The gradient of `metrics` and its refereed difference over runs pinned to the
# recorded steps (referee_difference() at `tolerance`), as relative errors: one
# row per metric, one column per trait. `solver` is the recorded run of p in
# env(), or NULL to run it here.
tf24f_gradient_errors <- function(p, env, metrics, traits, tolerance,
                                  solver = NULL) {
  ctrl <- Control()
  if (is.null(solver)) {
    solver <- run(p, env(), ctrl, record = "states")$solver
  }
  g <- stand_gradient(solver, metrics = metrics, traits = paste0("1.", traits),
                      hyperpar = NULL)
  expect_false(any(stand_gradient_refused(g)))
  pinned <- pin_steps(solver)
  metrics_of <- function(q) {
    s <- run(q, env(), ctrl)$solver
    c(stand_census(s), stand_fitness(s))[metrics]
  }
  expect_equal(metrics_of(pinned), g$value[metrics], tolerance = 1e-12)
  vapply(traits, function(name) {
    fd <- referee_difference(pinned, 1, name, metrics_of, tolerance)$value
    abs(g$gradient[metrics, paste0("1.", name)] - fd) / abs(fd)
  }, numeric(length(metrics)))
}

test_that("TF24f declares TF24's census and fitness", {
  solver <- tf24f_default_run()
  expect_equal(stand_metric_table(solver)$name,
               c("leaf_area", "mass_above_ground", "area_stem",
                 "1.net_reproduction_ratio", "1.offspring_production"))
  expect_identical(stand_fitness(solver)[["1.offspring_production"]],
                   solver$patch$offspring_production)
  # The parameters with no column are TF24's, for TF24's reasons, and the
  # acclimation gain has a column of its own, before the birth rate.
  expect_identical(census_undifferentiable("TF24f"),
                   census_undifferentiable("TF24"))
  columns <- census_trait_names(solver, "TF24f")
  expect_equal(utils::tail(columns, 2), c("1.k_acclim", "1.birth_rate"))
  expect_equal(sum(columns == "1.k_acclim"), 1L)
})

test_that("TF24f's stand gradient is the pinned-step central difference", {
  # The seed (lma), the reproduction schedule (hmat), the stem curve, which
  # moves both ends of the interval and the marginal (stem_P50), the
  # acclimation gain, which reaches the position's rate alone, and the birth
  # rate. Held to 1e-5, and, in the acclimation column alone, on a second
  # stand where that column reads the uptake's rows next to a layer's
  # potential. The full schedule on both: thinned, the hmat column's reference
  # jumps past 1e-5.
  traits <- c("lma", "hmat", "stem_P50", "k_acclim", "birth_rate")
  metrics <- c("leaf_area", "1.offspring_production")
  errors <- tf24f_gradient_errors(
    tf24f_gradient_parameters(), function() Environment("TF24f"),
    metrics, traits, tolerance = 1e-5, solver = tf24f_default_run())
  expect_lt(max(errors), 1e-5)
  errors <- tf24f_gradient_errors(
    tf24f_gradient_parameters(lma = 0.095), function() Environment("TF24f"),
    metrics, "k_acclim", tolerance = 1e-5)
  expect_lt(max(errors), 1e-5)
})

test_that("the gradient holds where the barrier holds the collar at its dry end", {
  # Under dry pulses at k_acclim = 10 the position climbs to the dry end of the
  # interval within a dry spell and the barrier holds it there, while the end
  # itself moves as the soil dries: the collar's rows are then the end's. The
  # stem curve (stem_P50) and the stem's conductance (K_s) move that end; lma
  # does not. Held to 1e-4. Five years and twenty introductions reach the dry
  # end as often as the full schedule does.
  p <- tf24f_dry_parameters(0.07)
  env <- function() tf24f_dry_pulses(p$max_patch_lifetime)
  solver <- run(p, env(), Control(), record = "states")$solver
  # The stand does reach the dry end: past z = 6 the position puts the collar
  # within 0.25% of the interval's width of its dry end, where the barrier
  # holds it. Read off every cohort in every recorded state.
  node <- solver$patch$species[[1]]$new_node
  at <- match("collar_position", node$ode_names)
  z <- unlist(lapply(solver$store_recording(), function(r) {
    r$state[at + node$ode_size * (seq_len(length(r$state) %/% node$ode_size) - 1)]
  }))
  expect_gt(mean(z > 6), 0.1)
  errors <- tf24f_gradient_errors(
    p, env, "1.offspring_production", c("lma", "stem_P50", "K_s", "k_acclim"),
    tolerance = 1e-4, solver = solver)
  expect_lt(max(errors), 1e-4)

  # A newborn is seated at its optimum's place in the interval, held to
  # [0, 1], and where it is held the seat has no rows. Here no newborn's
  # optimum sits outside the interval (one exactly on an end is inside), so
  # the hold never binds, on the run or on the sweep. Counted, so that a zero
  # row from it would read as one.
  fired <- census_clamp_counts(solver, "TF24f")
  swept <- census_clamp_counts(solver, "TF24f", differentiated = TRUE)
  expect_equal(sum(fired[, "seed_position"]), 0)
  expect_equal(sum(swept[, "seed_position"]), 0)
  # No site fires on this stand on either path, so a zero here says only that
  # the tallies are shaped: one row per species, every site named on both.
  expect_equal(dim(fired), c(1L, length(census_clamp_names())))
  expect_equal(colnames(fired), census_clamp_names())
  expect_equal(dimnames(swept), dimnames(fired))
})

test_that("an invader's gradient holds where its collar meets a dry layer's potential", {
  # Under dry pulses the top layer dries past the collar while the deeper ones
  # stay wet, so the collar crosses the top layer's potential. A slope stencil
  # reaching it once read a marginal that was noisy there, and this invader's
  # stem columns were 4% off; with uptake smooth through a layer's potential
  # they agree to 2e-6. Held to 1e-4. On the shared dry stand every collar
  # within the uptake's short span of a layer's potential is at the top layer.
  p <- tf24f_dry_parameters(0.07)
  solver <- run(p, tf24f_dry_pulses(p$max_patch_lifetime), Control(),
                record = "states")$solver
  pm <- tf24f_dry_parameters(0.063)
  solver$run_mutant(pm)
  metric <- "1.net_reproduction_ratio"
  g <- stand_gradient(solver, metrics = metric, traits = "1.stem_P50",
                      hyperpar = NULL)
  expect_false(any(stand_gradient_refused(g)))
  ratio_of <- function(q) {
    solver$run_mutant(q)
    stand_fitness(solver)[metric]
  }
  fd <- referee_difference(pm, 1, "stem_P50", ratio_of, tolerance = 1e-4)$value
  expect_lt(abs(g$gradient[metric, "1.stem_P50"] - fd[[metric]]),
            1e-4 * abs(fd[[metric]]))
})

test_that("the gradient holds where the cooling cap sets the dry end", {
  # With the energy balance on, in still air with wide leaves, a well-plumbed
  # stem and wet soil, a leaf at its dry end transpires as much as cools it
  # 25 K below its shut temperature: the dry end is the collar at which uptake
  # reaches that flux, not the stem's continuity root. Five years, because from
  # the second the shaded cohorts' leaves transpire past what the boundary
  # layer carries and settle on the soft floor under its split of the CO2 path.
  # With that floor 0.01 wide its band was stiff (a rate Jacobian of -730 per
  # year against steps of 0.007 yr) and the gradient diverged: 1.3e16 relative
  # at five years. At 0.05 every lifetime from one to five holds 2e-6. Thirty
  # introductions reach the capped end's rows and the floor's band at least as
  # strongly as the full schedule does.
  cap_parameters <- function() {
    p <- thin_node_schedule(tf24f_gradient_parameters(lifetime = 5), 30)
    s <- p$strategies[[1]]
    s$pars$use_energy_balance <- 1
    s$pars$d <- 0.25
    s$pars$K_s <- 30 * s$pars$K_s
    p$strategies[[1]] <- s
    p
  }
  cap_env <- function() {
    env <- Environment("TF24f")
    env$extrinsic_drivers_set_constant("wind_speed", 0.1)
    env$set_soil_water_state(rep(0.42, env$get_soil_number_of_depths()))
    env$extrinsic_drivers_set_constant("rainfall", 3)
    env
  }

  # The cap binds: a sapling in full light is 25 K cooler at its dry end than
  # at its wet end, where it transpires nothing.
  env <- cap_env()
  env$set_fixed_environment(1, 40)
  leaf_temp_at <- function(z) {
    ind <- TF24f_Individual(cap_parameters()$strategies[[1]])
    ind$set_initial_states(env)
    ind$set_state("height", 0.5)
    ind$set_state("collar_position", z)
    ind$compute_rates(env)
    ind$aux("Tleaf")
  }
  expect_equal(leaf_temp_at(-25) - leaf_temp_at(25), 25, tolerance = 1e-6)

  errors <- tf24f_gradient_errors(cap_parameters(), cap_env,
                                  c("leaf_area", "1.offspring_production"),
                                  c("lma", "stem_P50", "K_s", "birth_rate"),
                                  tolerance = 1e-5)
  expect_lt(max(errors), 1e-5)
})

test_that("TF24f's stand gradient approaches TF24's as k_acclim grows", {
  # The forward counterpart is test-model-tf24f.R's convergence test: a large
  # gain recovers TF24's optimum at every step, so the gradient converges too.
  # TF24 is integrated to 1e-6, where its own gradient moves by up to 0.4%
  # against the default tolerance. Measured gap in the gradient of offspring
  # production, the median over the columns below and the largest:
  #
  #   k_acclim      1        10       100
  #   median      0.033    0.0096   0.0010
  #   largest     0.45     0.034    0.0022
  #
  # k = 100 is not run here: the position is stiff at a high gain, so its run
  # takes eight times the steps.
  traits <- paste0("1.", c("lma", "hmat", "vcmax_25", "stem_P50", "K_s",
                           "omega", "k_I", "d_I", "birth_rate"))
  metric <- "1.offspring_production"
  gradient_of <- function(model, k_acclim = 1, ctrl = NULL) {
    solver <- if (is.null(ctrl)) tf24f_default_run(model, k_acclim) else
      run(tf24f_gradient_parameters(model, k_acclim), Environment(model), ctrl,
          record = "states")$solver
    g <- stand_gradient(solver, metrics = metric, traits = traits,
                        hyperpar = NULL)
    expect_false(any(stand_gradient_refused(g)))
    g$gradient[metric, ]
  }
  tight <- Control()
  tight$ode_tol_rel <- 1e-6
  tight$ode_tol_abs <- 1e-6
  tf24 <- gradient_of("TF24", ctrl = tight)
  gap <- function(k) abs(gradient_of("TF24f", k) - tf24) / abs(tf24)
  slow <- gap(1)
  fast <- gap(10)
  expect_lt(median(fast), median(slow) / 2)
  expect_lt(max(fast), max(slow))
  expect_lt(median(fast), 0.02)
})

test_that("TF24f reports the regimes its leaf solves met, and its curvature margin", {
  # A half-year stand, once in the default soil and once with the soil too dry
  # for any collar to carry the residual flux. A newborn is seated by TF24's
  # optimiser and classified as TF24's solve is; a tracked collar is
  # prescribed; and a leaf with no feasible interval is shut, whatever the
  # position.
  kinds_of <- function(solver) {
    stats::setNames(census_operating_point_counts(solver, "TF24f")[[1]],
                    census_operating_point_names())
  }
  stand <- function(soil = NULL) {
    p <- tf24f_gradient_parameters(lifetime = 0.5)
    p$node_schedule_times <- list(c(0, 0.1, 0.2))
    env <- Environment("TF24f")
    if (!is.null(soil)) {
      env$set_soil_water_state(rep(soil, env$get_soil_number_of_depths()))
      env$extrinsic_drivers_set_constant("rainfall", 0)
    }
    run(p, env, Control(), record = "states")$solver
  }

  open <- stand()
  kinds <- kinds_of(open)
  expect_gt(kinds[["prescribed"]], 0)
  expect_gt(kinds[["interior"]], 0)
  expect_equal(kinds[["hydraulic-shutdown"]], 0)
  # The margin is taken where the sweep runs, so a forward run has none, and a
  # gradient over the seats' interior optima has a positive one.
  expect_equal(census_curvature_margin(open, "TF24f"), -1)
  g <- stand_gradient(open, metrics = "1.offspring_production", hyperpar = NULL)
  expect_false(any(stand_gradient_refused(g)))
  expect_gt(census_curvature_margin(open, "TF24f"), 0)

  shut <- kinds_of(stand(soil = 0.05))
  expect_gt(shut[["hydraulic-shutdown"]], 0)
  expect_equal(sum(shut), shut[["hydraulic-shutdown"]])

  # A model that solves no leaf has none of these, and is told so by name.
  p <- testing_parameters("FF16")
  p$max_patch_lifetime <- 0.3
  p <- add_strategies(p, trait_matrix(0.0825, "lma"))
  ff16 <- run(p, NULL, Control(node_density_coordinate = "birth_date"))$solver
  expect_error(census_operating_point_counts(ff16, "FF16"),
               "The FF16 model solves no leaf")
})
