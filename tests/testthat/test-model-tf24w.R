# TF24w: TF24 with a private root-zone soil column per cohort (#681). The model
# is in inst/include/plant/models/tf24w_model.h and the coupling passes in
# Patch::private_water_aggregates / private_water_exchange.

# A short pulsed stand, the paper's settings: one lma, annual cohorts, rain as
# Poisson pulses from a fixed seed, the continuous driver off, the birth-date
# coordinate.
tf24w_stand <- function(type, mixing = 0, years = 6, birth_rate = 5,
                        rainfall_pulses = TRUE, absorb = 0, seed = 1,
                        schedule = seq(0, years - 1, by = 1), lma = 0.0825,
                        a_pl0 = 0, root_depth_shape_eta = NULL, tol = NULL) {
  p <- testing_parameters(type)
  p$fitness_weighting <- "none"
  p$max_patch_lifetime <- years
  p <- add_strategies(p, trait_matrix(lma, "lma"), hyperpar = default_hyperpar(type),
                      birth_rate = birth_rate)
  p$strategies[[1]]$pars$a_pl0 <- a_pl0
  if (!is.null(root_depth_shape_eta)) {
    p$strategies[[1]]$pars$root_depth_shape_eta <- root_depth_shape_eta
  }
  p$node_schedule_times <- list(schedule)
  env <- Environment(type)
  env$extrinsic_drivers_set_constant("rainfall", 0)
  env$water_mixing_rate <- mixing
  if (rainfall_pulses) {
    set.seed(seed)
    s <- poisson_pulses(0, years, rate = 20, mean_amount = 0.014)
    ev <- events(node_introductions(p), rainfall_pulse(s$time, s$amount))
  } else {
    ev <- events(node_introductions(p))
  }
  ctrl <- control(node_density_coordinate = "birth_date", ode_step_size_max = 0.05,
                  absorb_epsilon = absorb)
  if (!is.null(tol)) {
    ctrl$ode_tol_rel <- tol
    ctrl$ode_tol_abs <- tol
  }
  run(p, env, ctrl, events = ev, until = 0)$solver
}

test_that("TF24w declares its states, readings and version", {
  s <- TF24w_Model()
  nm <- TF24w_Individual(s)$ode_names
  expect_identical(nm, c(TF24_Individual()$ode_names, paste0("water_", 1:5)))
  expect_identical(model_id("TF24w"), paste0("TF24w@v", model_version("TF24"), ".2"))
  expect_true(all(c("water_infiltration", "water_drainage", "crown_area") %in%
                    TF24w_Individual(s)$aux_names))
  # The crown-LAI parameter is TF24's, inert there, and reaches the hyperpar.
  expect_true("L_crown" %in% names(s$pars))
  expect_true("L_crown" %in% names(TF24_Model()$pars))
  env <- Environment("TF24w")
  expect_identical(env$water_mixing_rate, 0)
})

test_that("TF24w refuses the height coordinate", {
  p <- testing_parameters("TF24w")
  p$max_patch_lifetime <- 2
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), hyperpar = default_hyperpar("TF24"))
  expect_error(run(p, Environment("TF24w"),
                   control(node_density_coordinate = "height"), until = 0),
               "birth-date")
})

# Each node's water column, as a matrix of layers by node, and the environment's.
tf24w_columns <- function(solver) {
  sp <- solver$patch$species[[1]]
  nodes <- sp$nodes
  nm <- nodes[[1]]$ode_names
  first <- which(nm == "water_1")
  list(water = sapply(nodes, function(n) n$ode_state[first:(first + 4)]),
       log_density = sapply(nodes, function(n) n$ode_state[which(nm == "log_density")]),
       height = sapply(nodes, function(n) n$ode_state[which(nm == "height")]),
       departure = sapply(nodes, function(n) n$ode_state[which(nm == "log_area_leaf_departure")]),
       bare = solver$patch$environment$get_soil_water_state())
}

test_that("every column holds a water content inside the soil's range", {
  solver <- tf24w_stand("TF24w", years = 3)
  solver$run_to(2.5)
  cols <- tf24w_columns(solver)
  expect_true(all(cols$water >= 0))
  expect_true(all(cols$water <= 0.428))
  expect_equal(nrow(cols$water), 5)
})

test_that("with no mixing a cohort dries its own column and leaves the bare ground wet", {
  # A single cohort at a vanishing density: on TF24 it could never dry the patch
  # soil, which is the zero-density problem #681 exists to remove. Here its
  # column is its own, however rare it is. No rain, so the bare column only
  # drains.
  dry <- function(mixing) {
    solver <- tf24w_stand("TF24w", mixing = mixing, years = 2, birth_rate = 1e-6,
                          rainfall_pulses = FALSE, schedule = 0)
    solver$run_to(2)
    cols <- tf24w_columns(solver)
    list(own = cols$water[1, 1], bare = cols$bare[1])
  }
  private <- dry(0)
  expect_lt(private$own, 0.75 * private$bare)
  pooled <- dry(200)
  expect_equal(pooled$own, pooled$bare, tolerance = 0.1)
  expect_lt(abs(pooled$own - pooled$bare), 0.2 * abs(private$own - private$bare))
})

test_that("the pooled limit reproduces TF24", {
  # At a large mixing rate every column holds the patch mean, rain and drainage
  # per unit area are the same everywhere, and the summed uptake per m2 is
  # TF24's depletion: the two models should agree to the mixing lag.
  ref <- tf24w_stand("TF24", years = 6)
  ref$run()
  w <- tf24w_stand("TF24w", mixing = 200, years = 6)
  w$run()
  # solver$patch$environment is a copy, so it is read after the run.
  ew <- w$patch$environment
  er <- ref$patch$environment
  expect_equal(ew$get_soil_water_state(), er$get_soil_water_state(),
               tolerance = 0.03)
  expect_equal(w$patch$net_reproduction_ratios, ref$patch$net_reproduction_ratios,
               tolerance = 0.03)
  # And the accumulated budget terms, area-weighted over every column in TF24w,
  # agree with the one column of TF24.
  fw <- ew$get_soil_water_state_cumulative_flux()
  fr <- er$get_soil_water_state_cumulative_flux()
  expect_gt(fr[2], 0)
  expect_equal(fw, fr, tolerance = 0.03)
})

test_that("the resident's own copy, introduced as a rare second species, scores exactly 0", {
  p <- testing_parameters("TF24w")
  p$fitness_weighting <- "none"
  p$max_patch_lifetime <- 4
  p <- add_strategies(p, trait_matrix(c(0.0825, 0.0825), "lma"),
                      hyperpar = default_hyperpar("TF24"), birth_rate = list(5, 5e-6))
  p$node_schedule_times <- list(0:3, 0:3)
  env <- Environment("TF24w")
  env$extrinsic_drivers_set_constant("rainfall", 0.3)
  env$water_mixing_rate <- 1
  solver <- run(p, env, control(node_density_coordinate = "birth_date",
                                ode_step_size_max = 0.05), until = 0)$solver
  solver$run()
  R <- solver$patch$net_reproduction_ratios
  expect_equal(R[[2]], R[[1]], tolerance = 1e-10)
})

# The patch's water, as the area-weighted total over every column, in metres:
# each node's share is its crown area (from its height through the leaf-area
# allometry and L_crown) times its density times its trapezium weight on the
# birth-date grid, the boundary node closing the grid but owning no ground;
# shares are scaled where crowns overlap; the bare ground is what crowns leave.
tf24w_storage <- function(solver, dz = 0.3) {
  sp <- solver$patch$species[[1]]
  s <- solver$patch$parameters$strategies[[1]]$pars
  # The crown is the carried leaf area, A*(h) exp(departure), over L_crown.
  crown <- function(h, departure) (h / s$a_l1)^(1 / s$a_l2) * exp(departure) / s$L_crown
  cols <- tf24w_columns(solver)
  x <- c(sp$node_times, solver$patch$time)
  n <- exp(cols$log_density)
  h <- cols$height
  water <- cols$water
  m <- length(x)
  w <- numeric(m - 1)
  for (k in seq_len(m - 1)) {
    left <- if (k > 1) x[k] - x[k - 1] else 0
    right <- x[k + 1] - x[k]
    w[k] <- (left + right) / 2
  }
  share <- w * n * crown(h, cols$departure)
  cover <- sum(share)
  share <- share / max(1, cover)
  bare <- max(0, 1 - cover)
  list(total = sum(share * colSums(water) * dz) + bare * sum(cols$bare * dz),
       cover = cover, columns_mean = drop(water %*% share) / sum(share),
       bare = cols$bare)
}

test_that("the water budget closes over births, growth, death and pulses", {
  # Storage change equals infiltration (pulses included) minus drainage minus
  # uptake, all area-weighted over the columns: the land-transfer terms are what
  # make this hold while shares move. Storage is each column's share times its
  # content, and the shares are read from the cohorts' states rather than
  # integrated, so it is not a sum the integrator keeps exactly: the budget
  # closes to the ODE tolerance. At a tolerance of 1e-8 it closes to 2.5e-7 of
  # the infiltration (5.5e-6 at the default). This stand's cover reaches 1.2,
  # with fine roots spread down the profile (root_depth_shape_eta = 1); at 0.2
  # it stayed near 0.02, its shares hardly moved, and the default sufficed.
  solver <- tf24w_stand("TF24w", mixing = 1, years = 12, birth_rate = 20,
                        tol = 1e-8)
  # Every column starts at the environment's content. solver$patch$environment is
  # a copy, so the fluxes are read from a fresh handle after the run.
  start <- sum(solver$patch$environment$get_soil_water_state() * 0.3)
  solver$run()
  flux <- solver$patch$environment$get_soil_water_state_cumulative_flux()
  st <- tf24w_storage(solver)
  # sum_rainfall, sum_infiltration, sum_drainage, sum_resource_depletion, sum_pulse_runoff
  budget <- (st$total - start) - (flux[[2]] - flux[[3]] - flux[[4]])
  expect_gt(flux[[2]], 0)
  expect_gt(st$cover, 0)
  expect_lt(abs(budget), 1e-6 * flux[[2]])
})

test_that("the water budget closes with flexible allometry on", {
  # A crown is the carried leaf area, which moves with the leaf departure as
  # well as the height, so its relative growth rate has a term for each. At the
  # same tolerance as above the budget closes to 2.1e-8 (4.8e-6 at the
  # default, the stand's cover reaching 1.2).
  solver <- tf24w_stand("TF24w", mixing = 1, years = 12, birth_rate = 20, a_pl0 = 1,
                        tol = 1e-8)
  start <- sum(solver$patch$environment$get_soil_water_state() * 0.3)
  solver$run()
  expect_lt(min(tf24w_columns(solver)$departure), -0.01)
  flux <- solver$patch$environment$get_soil_water_state_cumulative_flux()
  st <- tf24w_storage(solver)
  budget <- (st$total - start) - (flux[[2]] - flux[[3]] - flux[[4]])
  expect_lt(abs(budget), 1e-6 * flux[[2]])
})

test_that("the bare ground's column stays in range when a thinning stand uncovers it", {
  # With fine roots spread down the profile (root_depth_shape_eta = 1, as
  # fieldtrial's sets run) this stand closes its canopy at t = 2.56, cover
  # reaching 1.3, and thins back through cover 1 near t = 3.08 and again near
  # t = 6.49, the cover falling at about 4.5 per year as crowns shed leaves. As
  # the ground reopens the bare column relaxes toward the released land's
  # content at bare' / bare, about 4.5e6 per year at a floor of 1e-6, which the
  # solver's minimum step of 1e-6 years could not integrate stably: the gap the
  # column carried (0.13, as rootless soil left to its own rain and drainage)
  # was amplified and the run stopped with its layer 1 at 3.8e6 (#931). The
  # floor is now 1e-5, and while the ground is covered the column follows the
  # columns' mean, here to within 1.2e-3 by t = 3, 0.44 years after the canopy
  # closed. Above cover 1 the budget closes only to the ODE tolerance, hence
  # 1e-4 here.
  solver <- tf24w_stand("TF24w", mixing = 1, years = 12, birth_rate = 20,
                        root_depth_shape_eta = 1)
  start <- sum(solver$patch$environment$get_soil_water_state() * 0.3)
  # 3 is an introduction, so the steps are the plain run's.
  solver$run_to(3)
  closed <- tf24w_storage(solver)
  expect_gt(closed$cover, 1)
  expect_lt(max(abs(closed$bare - closed$columns_mean)), 5e-3)
  err <- tryCatch({
    solver$run()
    NULL
  }, error = conditionMessage)
  expect_null(err)
  if (!is.null(err)) {
    return(invisible())
  }
  st <- tf24w_storage(solver)
  expect_lt(st$cover, 1)
  cols <- tf24w_columns(solver)
  expect_true(all(cols$bare >= 0 & cols$bare <= 0.428))
  flux <- solver$patch$environment$get_soil_water_state_cumulative_flux()
  budget <- (st$total - start) - (flux[[2]] - flux[[3]] - flux[[4]])
  expect_lt(abs(budget), 1e-4 * flux[[2]])
})

test_that("TF24w's invaders are refused", {
  # Its private water is exchanged outside the field a replay reads, so a copy
  # of the resident would not reproduce it.
  s <- tf24w_stand("TF24w", mixing = 0, rainfall_pulses = FALSE)
  expect_error(s$run_mutant(s$parameters), "TF24w's private root-zone water")
})
