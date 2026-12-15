# Transitions, offspring dispersal and the landscape patch runner both landscape
# solvers share.

test_that("transition() and the hazards check what they are given", {
  tr <- stand_replacing(0.1)
  expect_s3_class(tr, "plant_transition")
  expect_identical(tr$hazard$kind, "constant")
  expect_identical(tr$hazard$rate, 0.1)
  expect_identical(tr$outcome$type, "reset")
  expect_identical(tr$store, "release")

  surface <- transition("partial", hazard_weibull(20),
                                harvest(fraction = 0.999, size_max = 2))
  expect_identical(surface$store, "keep")
  expect_identical(surface$outcome$params,
                   list(fraction = 0.999, size_min = 0, size_max = 2))
  expect_identical(transition("f", 1, harvest(fraction = 0.5),
                                      store = "lose")$store, "lose")

  expect_error(transition("", 1), "one string")
  expect_error(transition("f", "often"), "hazard")
  expect_error(transition("f", -1), "zero or more")
  expect_error(transition("f", 1, outcome = "reset"), "patch_reset()")
  expect_error(transition("f", 1, harvest(fraction = 1)), "below 1")
  expect_error(transition("f", 1, store = TRUE), "\"lose\"")
  expect_error(transition("f", 1, store = "spill"), "\"lose\"")
  expect_identical(patch_reset(offspring = c(2, 0))$offspring, c(2, 0))
  expect_error(patch_reset(offspring = -1), "zero or more")
  expect_error(patch_reset(offspring = NA), "zero or more")
  ## A reset brings one amount of seed per species the patch holds.
  two <- transition("arrival", 1, patch_reset(offspring = c(1, 2)))
  expect_error(plant:::landscape_patch_runner(scenario(landscape_parameters(5),
                                             events = events(two))),
               "\"arrival\" brings 2 amount\\(s\\).*holds 1 species: give 1")
  ## The graph refuses it by the same check, before any patch starts.
  expect_error(run(landscape(scenario(landscape_parameters(5),
                                      events = events(two))), as = "graph"),
               "\"arrival\" brings 2 amount\\(s\\).*holds 1 species: give 1")
  ## Only a reset brings offspring in: `offspring` on any other outcome is
  ## refused.
  thinning <- harvest(fraction = 0.5)
  thinning$offspring <- 2
  thin <- transition("thinning", 1, thinning)
  expect_error(plant:::landscape_patch_runner(scenario(landscape_parameters(5),
                                             events = events(thin))),
               "\"thinning\": only patch_reset\\(\\) brings offspring in")

  expect_error(hazard_weibull(-30), "mean_interval")
  expect_error(hazard_weibull(30, shape = 0), "shape")
  expect_error(hazard_age("f"), "function of age")
  expect_error(hazard_age(function(a) -a), "finite rates")
  expect_error(hazard_age(function(a) 1), "finite rates")
  expect_error(hazard_state(function(state) 1), "max")
  expect_error(hazard_state(function(state) 1, max = Inf), "max")

  expect_error(harvest(), "fraction")
  expect_error(harvest(fraction = 2), "between 0 and 1")
  expect_error(harvest(fraction = c(0.1, 0.2)), "one")
})

test_that("events() without a transition is what it was, and carries one beside", {
  rows <- events(harvest(time = 20, fraction = 0.3),
                 harvest(time = 5, fraction = 0.1, size_max = 2))
  expect_identical(rows, Events(time = c(5, 20), type = c("harvest", "harvest"),
                                target = c("patch", "patch"),
                                target_index = c(1L, 1L),
                                params = list(c(0.1, 0, 2), c(0.3, 0, Inf))))
  expect_identical(names(attributes(rows)), c("names", "class"))
  expect_identical(events(), plant:::empty_events())
  expect_identical(harvest(time = 20, fraction = 0.3),
                   list(time = 20, type = "harvest", target = "patch",
                        target_index = 1L, params = list(c(0.3, 0, Inf))))

  ev <- events(harvest(time = 20, fraction = 0.3), stand_replacing(0.1),
               harvest(time = 5, fraction = 0.1, size_max = 2))
  expect_s3_class(ev, "Events")
  expect_identical(plant:::strip_transitions(ev), rows)
  expect_identical(vapply(plant:::event_transitions(ev), `[[`, "", "name"),
                   "stand-replacing")
  ## An Events object given whole brings its transitions along.
  more <- events(ev, harvest(time = 30, fraction = 0.2))
  expect_length(plant:::event_transitions(more), 1)
  expect_length(more$time, 3)
  expect_error(events(stand_replacing(0.1), stand_replacing(1)), "named \"stand-replacing\"")

  p <- landscape_parameters(5)
  sc <- scenario(p, events = ev)
  expect_identical(plant:::scenario_transitions(sc),
                   plant:::event_transitions(ev))
  expect_identical(scenario(p, events = rows)$events, rows)
  expect_output(print(sc), "1 transition")
  expect_error(run(sc), "single run cannot take")
  expect_error(run(p, events = ev), "single run cannot take")
  expect_error(run(sc, method = "stochastic"), "single run cannot take")
})

test_that("landscape() without its new arguments is as before; n and layout copy", {
  sc <- scenario(landscape_parameters(5))
  land <- landscape(list(a = sc, b = sc))
  expect_identical(land, structure(
    list(patches = list(a = sc, b = sc),
         flows = plant:::bind_flows(list(plant:::empty_flows())),
         area = c(a = 1, b = 1)),
    class = "plant_landscape"))

  copies <- landscape(sc, n = 3)
  expect_named(copies$patches, c("1", "2", "3"))
  expect_true(all(vapply(copies$patches, identical, logical(1), sc)))
  expect_named(copies, c("patches", "flows", "area"))
  expect_named(landscape(sc)$patches, "1")

  cells <- matrix(c("a", "b", "c", "d", "e", "f"), 2, 3)
  grid <- landscape(sc, layout = cells,
                    lattice_flows(cells, "offspring", stay = 0.5))
  expect_named(grid$patches, as.vector(cells))
  expect_identical(grid$layout, cells)
  expect_gt(nrow(grid$flows), 0)

  dispersal <- offspring_dispersal(dispersed = 0.2, store_lifetime = 10)
  coupled <- landscape(sc, n = 2, dispersal = dispersal)
  expect_identical(coupled$dispersal, dispersal)
  expect_named(coupled, c("patches", "flows", "area", "dispersal"))

  expect_error(landscape(list(a = sc), n = 2), "one scenario")
  expect_error(landscape(sc, n = 2, layout = cells), "not both")
  expect_error(landscape(sc, n = 0), "1 or more")
  expect_error(landscape(sc, n = 1.5), "whole number")
  expect_error(landscape(sc, layout = matrix(1:4, 2)), "character matrix")
  expect_error(landscape(sc, layout = matrix("a", 1, 2)), "its own")
  expect_error(landscape(sc, dispersal = "even"), "offspring_dispersal")
  expect_error(landscape(sc, dispersal = offspring_dispersal(dispersed = c(0.1, 0.2))),
               "1 species")
})

test_that("offspring_dispersal(), finite_patches() and trajectory_graph() check settings", {
  dispersal <- offspring_dispersal()
  expect_identical(unclass(dispersal), list(dispersed = 1, store_lifetime = Inf,
                                       release_period = 0.1,
                                       arrivals = "closed"))
  expect_identical(offspring_dispersal(arrivals = "prescribed")$arrivals,
                   "prescribed")
  expect_identical(plant:::dispersal_per_species(
    offspring_dispersal(dispersed = c(0.1, 0.3)), 2)$dispersed, c(0.1, 0.3))
  expect_identical(plant:::dispersal_per_species(dispersal, 3)$store_lifetime, rep(Inf, 3))
  expect_error(offspring_dispersal(dispersed = 1.5), "between 0 and 1")
  expect_error(offspring_dispersal(store_lifetime = 0), "positive")
  expect_error(offspring_dispersal(release_period = 0), "positive")
  expect_error(offspring_dispersal(arrivals = NA), "closed.*prescribed")
  expect_error(offspring_dispersal(arrivals = "open"), "should be one of")

  fp <- finite_patches(census_interval = 1, window = c(100, 200))
  expect_s3_class(fp, "plant_finite_patches")
  expect_error(finite_patches(census_interval = 0), "interval")
  expect_error(finite_patches(window = c(5, 1)), "window")

  tg <- trajectory_graph(merge_on = "leaf_area")
  expect_s3_class(tg, "plant_graph_settings")
  expect_identical(tg$n_fork_ages, 16L)
  expect_error(trajectory_graph(n_fork_ages = 0), "n_fork_ages")
  expect_error(trajectory_graph(prune = 1), "prune")
  expect_error(trajectory_graph(merge_tolerance = -1), "merge_tolerance")
  expect_error(trajectory_graph(max_depth = -1), "max_depth")
  expect_error(trajectory_graph(merge_on = 1), "merge_on")

  expect_s3_class(plant:::landscape_solver("patches"), "plant_finite_patches")
  expect_s3_class(plant:::landscape_solver("graph"), "plant_graph_settings")
  expect_error(plant:::landscape_solver("lattice"), "`as`")
})

test_that("run(landscape) is unchanged without transitions or dispersal", {
  a <- scenario(landscape_parameters(5))
  b <- scenario(landscape_parameters(5, "K93"))
  weighted <- landscape_parameters(5)
  weighted$fitness_weighting <- "patch_age"
  land <- landscape(list(a = a, b = b, c = scenario(weighted)))
  for (as in list("patches", NULL)) {
    res <- if (is.null(as)) run(land) else run(land, as = as)
    expect_null(res$settings)
    for (patch in names(land$patches)) {
      alone <- run(land$patches[[patch]])
      expect_identical(res$patches[[patch]]$offspring_production,
                       alone$offspring_production)
      expect_identical(res$patches[[patch]]$solver$patch$ode_state,
                       alone$solver$patch$ode_state)
    }
  }
  expect_error(run(land, until = 2), "cannot take `until`")
})

test_that("finite_patches() given runs finite patches, whatever the landscape", {
  ## No transitions, at a prescribed rain: each patch runs from bare ground
  ## and is reset only at its lifetime.
  settings <- finite_patches(census_interval = 1)
  land <- landscape(scenario(landscape_parameters(5)), n = 2,
                    dispersal = prescribed_arrivals())
  res <- run(land, as = settings, until = 8)
  expect_identical(res$settings, settings)
  expect_identical(res$time, 8)
  expect_identical(res$history$transitions$transition,
                   rep("max_patch_lifetime", 2))
  expect_identical(res$history$transitions$time, c(5, 5))

  ## Weighted by patch age, the regime is carried as a transition.
  weighted <- landscape_parameters(5)
  weighted$fitness_weighting <- "patch_age"
  set.seed(1)
  res <- run(landscape(scenario(weighted), n = 2, dispersal = prescribed_arrivals()),
             as = settings, until = 5)
  expect_identical(res$settings, settings)
  expect_identical(res$landscape$patches[[1]]$p$fitness_weighting, "none")
  expect_true(all(res$history$transitions$transition == "stand-replacing"))
  expect_error(run(landscape(scenario(fitness_window(weighted, 1, 4)),
                             dispersal = prescribed_arrivals()),
                   as = settings, until = 5), "must be \"none\"")
})

test_that("run(landscape) runs finite patches and refuses the rest by name", {
  p <- landscape_parameters(5)
  disturbed <- scenario(p, events = events(stand_replacing(0.1)))
  set.seed(1)
  open <- landscape(disturbed, n = 2, dispersal = prescribed_arrivals())
  expect_s3_class(run(open), "plant_landscape_run")
  ## A closed seed rain couples the patches, which finite patches refuse.
  expect_error(run(landscape(disturbed, n = 2)),
               "independent.*not built")
  expect_error(run(landscape(scenario(p), n = 2,
                             dispersal = offspring_dispersal(dispersed = 0.5)),
                   until = 1), "independent")
  expect_error(run(open, method = "stochastic"), "deterministic")
  expect_error(run(open, as = "trees"), "`as`")

  weighted <- p
  weighted$fitness_weighting <- "patch_age"
  expect_error(run(landscape(scenario(weighted, events = events(stand_replacing(0.1))))),
               "must be \"none\"")
})

test_that("a patch started at t0 = 50 runs as one started at 0", {
  sc <- scenario(landscape_parameters())
  ref <- run(sc)

  ## From 0, stepping entry by entry is the run itself.
  lpr <- plant:::landscape_patch_runner(sc)
  plant:::start_trajectory(lpr, 0)
  plant:::patch_advance(lpr, lpr$cpp$horizon)
  census <- plant:::patch_census(lpr)
  expect_identical(nrow(census), length(lpr$cpp$entries))
  expect_identical(census$offspring_1[[nrow(census)]], ref$offspring_production)
  expect_identical(lpr$cpp$patch$ode_state, ref$solver$patch$ode_state)

  ## From 50, on calendar time, to the solver's tolerance.
  late <- plant:::landscape_patch_runner(sc)
  plant:::start_trajectory(late, 50)
  plant:::patch_advance(late, late$cpp$horizon)
  shifted <- plant:::patch_census(late)
  expect_identical(shifted$time[[1]], 50)
  expect_equal(shifted$age, shifted$time - 50)
  expect_equal(shifted$offspring_1[[nrow(shifted)]], ref$offspring_production,
               tolerance = 1e-8)
  expect_equal(shifted$height_max, census$height_max, tolerance = 1e-8)
  ## The seed that arrived is the birth rate over the run.
  expect_equal(plant:::patch_seed_account(late)$arrived, 20 * late$max_age,
               tolerance = 1e-12)
})

test_that("a patch reads its drivers at calendar time, not at its age", {
  ## Shortwave that brightens year on year: a straight line, which the
  ## driver's interpolation reproduces on any knots, so a series shifted by
  ## 50 years is the same curve read 50 years earlier.
  light <- function(t) 500 + 8 * t
  p <- landscape_parameters(3, model = "TF24")
  calendar <- TF24_Environment()
  knots <- seq(0, 60, by = 0.5)
  calendar$extrinsic_drivers_set_variable("SWdown", knots, light(knots))
  shifted <- TF24_Environment()
  knots <- seq(0, 10, by = 0.5)
  shifted$extrinsic_drivers_set_variable("SWdown", knots, light(knots + 50))

  late <- plant:::landscape_patch_runner(scenario(p, env = calendar))
  plant:::start_trajectory(late, 50)
  plant:::patch_advance(late, late$cpp$horizon)
  census <- plant:::patch_census(late)
  ref <- run(scenario(p, env = shifted))
  expect_equal(census$offspring_1[[nrow(census)]], ref$offspring_production,
               tolerance = 1e-8)
  ## Read at its age, the patch would have had the light of years 0 to 3.
  young <- run(scenario(p, env = calendar))
  expect_gt(abs(young$offspring_production / ref$offspring_production - 1),
            0.01)
})

test_that("a trajectory from bare ground starts from the scenario's environment", {
  ## A reset begins a new trajectory from bare ground on the environment the
  ## scenario gives, so the soil water the stand before it left does not
  ## carry over.
  p <- landscape_parameters(3, model = "TF24")
  env <- TF24_Environment()
  initial <- env$get_soil_water_state()
  lpr <- plant:::landscape_patch_runner(scenario(p, env = env), stops = 2)
  plant:::start_trajectory(lpr, 0, draw = FALSE)
  plant:::patch_advance(lpr, 2)
  expect_false(isTRUE(all.equal(
    lpr$cpp$patch$environment$get_soil_water_state(), initial)))
  plant:::start_trajectory(lpr, 2, draw = FALSE)
  expect_identical(lpr$cpp$patch$environment$get_soil_water_state(), initial)
})

test_that("the census has its generic columns, and a model's metrics where declared", {
  p <- landscape_parameters(5)
  p2 <- add_strategies(p, trait_matrix(0.15, "lma"), birth_rate = 5)
  lpr <- plant:::landscape_patch_runner(scenario(p2))
  plant:::start_trajectory(lpr, 0)
  plant:::patch_advance(lpr, lpr$cpp$horizon)
  census <- plant:::patch_census(lpr)
  expect_named(census, c("time", "age", "height_max", "leaf_area",
                         "mass_above_ground", "area_stem",
                         "height_max_1", "density_1", "offspring_1", "store_1",
                         "leaf_area_1", "mass_above_ground_1", "area_stem_1",
                         "height_max_2", "density_2", "offspring_2", "store_2",
                         "leaf_area_2", "mass_above_ground_2", "area_stem_2"))
  last <- census[nrow(census), ]
  expect_equal(unlist(last[c("leaf_area", "mass_above_ground", "area_stem")]),
               stand_census(lpr$cpp$runner(FALSE))[c("leaf_area", "mass_above_ground",
                                                       "area_stem")])
  species <- lpr$cpp$patch$species
  expect_identical(c(last$height_max_1, last$height_max_2),
                   vapply(species, function(s) s$height_max, numeric(1)))
  expect_identical(c(last$offspring_1, last$offspring_2),
                   lpr$cpp$patch$offspring_production)
  expect_true(all(diff(census$offspring_1) >= 0))

  ## The density against the tidied run's integral over size, on the same steps.
  one <- scenario(p)
  pe1 <- plant:::landscape_patch_runner(one)
  plant:::start_trajectory(pe1, 0)
  plant:::patch_advance(pe1, pe1$cpp$horizon)
  totals <- integrate_over_size_distribution(tidy(run(one, record = "steps"))$species)
  expect_equal(plant:::patch_census(pe1)$density_1[-1], totals$density,
               tolerance = 1e-12)

  ## K93 declares no census metrics, so it has the generic columns alone.
  k93 <- plant:::landscape_patch_runner(scenario(landscape_parameters(5, "K93")))
  plant:::start_trajectory(k93, 0)
  plant:::patch_advance(k93, k93$cpp$horizon)
  expect_named(plant:::patch_census(k93),
               c("time", "age", "height_max", "height_max_1", "density_1",
                 "offspring_1", "store_1"))
})

## Two species at seed rain and a third with none, whose cohorts hold no
## plants; the scenario, and its patch's census from bare ground to the end.
three_species <- once(function() {
  p <- landscape_parameters(5)
  p <- add_strategies(p, trait_matrix(0.15, "lma"), birth_rate = 5)
  p <- add_strategies(p, trait_matrix(0.1, "lma"), birth_rate = 0)
  sc <- scenario(p)
  lpr <- plant:::landscape_patch_runner(sc)
  plant:::start_trajectory(lpr, 0)
  plant:::patch_advance(lpr, lpr$cpp$horizon)
  list(scenario = sc, census = plant:::patch_census(lpr),
       metrics = lpr$cpp$metrics)
})

test_that("a patch's census metric is exactly the sum of its species' columns", {
  x <- three_species()
  for (m in x$metrics) {
    s <- x$census[plant:::species_column(m, 1:3)]
    ## Both species with plants carry some of it, so the sum is not one term.
    expect_true(all(s[[1]][-1] > 0 & s[[2]][-1] > 0))
    ## Added in species order, as the patch's is, so to the last bit.
    expect_identical(x$census[[m]], s[[1]] + s[[2]] + s[[3]])
  }
})

test_that("a species without plants reads zero in each census metric", {
  x <- three_species()
  expect_true(all(x$census$density_3 == 0))
  expect_true(all(x$census[plant:::species_column(x$metrics, 3)] == 0))
  ## Its cohorts still have a height, which height_max_3 reports.
  expect_gt(max(x$census$height_max_3), 1)
})

test_that("a species' leaf area is the tidied run's, integrated over its sizes", {
  ## FF16's competition effect is a plant's leaf area, so its integral over
  ## the size distribution of each species, from the steps of a plain run,
  ## is that species' leaf area at each entry after the first.
  x <- three_species()
  totals <- integrate_over_size_distribution(
    tidy(run(x$scenario, record = "steps"))$species)
  for (i in 1:2) {
    expect_equal(x$census[[plant:::species_column("leaf_area", i)]][-1],
                 totals$competition_effect[totals$species == i],
                 tolerance = 1e-12)
  }
})

test_that("a state hazard reads a species' census metric in the graph and finite patches", {
  ## A disturbance while the first species holds most of the stand's
  ## above-ground mass, which it does from some age on.
  p <- landscape_parameters(10, every = 0.5)
  p <- add_strategies(p, trait_matrix(0.15, "lma"), birth_rate = 5)
  gated <- transition("disturbance", hazard_state(
    function(s) 0.2 * (s$mass_above_ground_1 > 0.5 * s$mass_above_ground), 0.2))
  land <- landscape(scenario(p, events = events(gated)),
                    dispersal = prescribed_arrivals())
  g <- run(land, as = trajectory_graph(n_fork_ages = 2, max_depth = 1))
  expect_gt(nrow(g$transitions), 0)
  census <- tidy(g)$census
  expect_setequal(census$species[census$metric == "mass_above_ground"],
                  c(NA, "1", "2"))
  set.seed(2)
  fp <- run(landscape(scenario(p, events = events(gated)), n = 2,
                      dispersal = prescribed_arrivals()),
            as = finite_patches(census_interval = 1), until = 30)
  expect_gt(nrow(fp$history$transitions), 0)
  census <- tidy(fp)$census
  expect_setequal(census$species[census$metric == "mass_above_ground"],
                  c(NA, "1", "2"))
})

test_that("transition times are drawn with the right distributions", {
  set.seed(910)
  weibull <- stand_replacing()
  n <- 4000
  ages <- vapply(seq_len(n), function(i) {
    plant:::draw_transitions(list(weibull), 0, 1e4)$time
  }, numeric(1))
  sd_weibull <- 30 * sqrt(4 / pi - 1)
  expect_lt(abs(mean(ages) - 30), 4 * sd_weibull / sqrt(n))

  ## The same regime written as a rate in age, drawn by numerical inversion.
  rate <- function(a) plant:::weibull_at(weibull$hazard, "rate", a)
  by_age <- transition("disturbance", hazard_age(rate))
  m <- 400
  ages <- vapply(seq_len(m), function(i) {
    plant:::draw_transitions(list(by_age), 0, 1e4)$time
  }, numeric(1))
  expect_lt(abs(mean(ages) - 30), 4 * sd_weibull / sqrt(m))
  ## A draw beyond the trajectory's end is no draw.
  expect_identical(nrow(plant:::draw_transitions(list(stand_replacing(1e-9)), 0, 10)), 0L)

  ## A state hazard by thinning: proposals at max, each accepted with
  ## probability h / max. Here h is 0.1 after age 10 and 0 before, so the
  ## first transition comes at 10 plus an exponential of mean 10.
  thinned <- transition(
    "disturbance", hazard_state(function(state) 0.1 * (state$age > 10), max = 0.25))
  n <- 2000
  first <- numeric(n)
  accepted <- 0
  late <- 0
  kinds <- character(0)
  for (i in seq_len(n)) {
    draws <- plant:::draw_transitions(list(thinned), 0, 200)
    kinds <- union(kinds, draws$kind)
    occurs <- plant:::is_draw_accepted(draws, thinned,
                                data.frame(time = draws$time, age = draws$time))
    first[[i]] <- draws$time[occurs][[1]]
    late <- late + sum(draws$time > 10)
    accepted <- accepted + sum(occurs)
  }
  expect_identical(kinds, "proposal")
  expect_lt(abs(mean(first) - 20), 4 * 10 / sqrt(n))
  expect_lt(abs(accepted / late - 0.4), 4 * sqrt(0.4 * 0.6 / late))
})

test_that("a Weibull hazard's numbers are the patch-age regime's", {
  regime <- Weibull_Disturbance_Regime(105.32)
  expect_identical(plant:::weibull_patch_age_cpp(105.32),
                   c(mean_interval = regime$mean_interval(), shape = 2))
  h <- hazard_weibull(regime$mean_interval(), 2)
  ages <- c(0.5, 3, 30, 80, 105.32)
  survival <- vapply(ages, regime$pr_survival, numeric(1))
  expect_equal(exp(-plant:::hazard_cumulative(h, ages)), survival,
               tolerance = 1e-14)
  ## log survival is quadratic in age at shape 2, so a central difference
  ## gives its slope to rounding.
  d <- 1e-4
  slope <- (log(vapply(ages - d, regime$pr_survival, numeric(1))) -
              log(vapply(ages + d, regime$pr_survival, numeric(1)))) / (2 * d)
  expect_equal(plant:::hazard_rate(h, data.frame(age = ages)), slope,
               tolerance = 1e-8)
  expect_identical(plant:::hazard_rate(h, data.frame(age = 0)), 0)
  e <- c(1e-6, 0.1, 1, 9)
  expect_equal(vapply(e, function(x) plant:::age_at_cumulative_hazard(h, x, Inf),
                      numeric(1)),
               vapply(exp(-e), regime$icdf, numeric(1)), tolerance = 1e-13)

  ## Other shapes, against R's Weibull distribution of the same mean.
  for (k in c(0.7, 1, 1.5, 3)) {
    h <- hazard_weibull(20, k)
    s <- 20 / gamma(1 + 1 / k)
    a <- c(0.1, 1, 10, 40)
    expect_equal(plant:::hazard_cumulative(h, a),
                 -pweibull(a, k, s, lower.tail = FALSE, log.p = TRUE),
                 tolerance = 1e-12)
    expect_equal(plant:::hazard_rate(h, data.frame(age = a)),
                 dweibull(a, k, s) / pweibull(a, k, s, lower.tail = FALSE),
                 tolerance = 1e-12)
    expect_equal(vapply(e, function(x) plant:::age_at_cumulative_hazard(h, x, Inf),
                        numeric(1)),
                 qweibull(-e, k, s, lower.tail = FALSE, log.p = TRUE),
                 tolerance = 1e-12)
  }
  expect_error(plant:::weibull_hazard_cpp(30, 2, "density", 1), "\"rate\"")
  expect_error(plant:::weibull_hazard_cpp(-1, 2, "rate", 1), "mean interval")
  expect_error(plant:::weibull_hazard_cpp(30, 0, "rate", 1), "shape")
})

test_that("a patch's transitions occur at their draws and start new trajectories", {
  set.seed(1)
  p <- landscape_parameters(10)
  sc <- scenario(p, events = events(stand_replacing(0.3)))
  lpr <- plant:::landscape_patch_runner(sc, stops = 30)
  plant:::start_trajectory(lpr, 0)
  drawn <- lpr$draws$time
  out <- plant:::patch_advance(lpr, 30)
  log <- plant:::patch_transitions(lpr)
  expect_gt(nrow(log), 1)
  expect_true(all(log$transition %in% c("stand-replacing", "max_patch_lifetime")))
  expect_identical(log$trajectory, seq_len(nrow(log)) + 1L)
  ## The first transition is the first draw, or the trajectory's end.
  expect_identical(log$time[[1]], min(drawn, 10))
  ## Each trajectory ends where the next starts, on bare ground.
  for (k in seq_len(nrow(log))) {
    ended <- out$census[out$census$trajectory == k, ]
    started <- out$census[out$census$trajectory == k + 1L, ]
    expect_identical(ended$time[[nrow(ended)]], log$time[[k]])
    expect_identical(started$time[[1]], log$time[[k]])
    expect_identical(started$age[[1]], 0)
    expect_identical(started$density_1[[1]], 0)
  }
  expect_identical(lpr$cpp$time, 30)
  expect_error(plant:::patch_advance(lpr, 31), "cannot stop")
  expect_error(plant:::patch_advance(lpr, 20), "past `to`")

  ## A state hazard above its max stops the run, naming it.
  hot <- scenario(p, events = events(transition(
    "partial", hazard_state(function(state) rep(5, nrow(state)),
                                         max = 2),
    harvest(fraction = 0.5))))
  lpr <- plant:::landscape_patch_runner(hot)
  plant:::start_trajectory(lpr, 0)
  expect_error(plant:::patch_advance(lpr, lpr$cpp$horizon),
               "\"partial\": its hazard is 5 .* above its max of 2")
})

test_that("a harvest outcome removes what it should", {
  p <- landscape_parameters(30)
  lpr <- plant:::landscape_patch_runner(scenario(p), stops = 20)
  plant:::start_trajectory(lpr, 0)
  plant:::patch_advance(lpr, 20)
  before <- lpr$cpp$patch$species[[1]]
  arrival <- plant:::patch_census(lpr)[lpr$cpp$rows, ]
  start <- plant:::start_point_after_transition(lpr, harvest(fraction = 0.999, size_max = 2),
                                                store = "keep",
                                                transition = "partial")
  expect_identical(start$time, 20)
  expect_identical(start$outcome$type, "harvest")

  plant:::start_trajectory(lpr, 20, start)
  ## The first row is the patch on arrival, before the harvest at its instant.
  first <- plant:::patch_census(lpr)
  expect_identical(nrow(first), 1L)
  ## The state the new trajectory resumed is the one the patch had on arrival.
  same <- c("time", "height_max", "leaf_area", "height_max_1", "density_1")
  expect_identical(unlist(first[1, same]), unlist(arrival[1, same]))
  expect_identical(lpr$cpp$patch$species[[1]]$size, before$size)
  plant:::patch_advance(lpr, lpr$cpp$entries[[2]])
  census <- plant:::patch_census(lpr)
  expect_lt(census$density_1[[2]], census$density_1[[1]])

  log <- lpr$cpp$event_log
  expect_identical(log$type, "harvest")
  expect_identical(log$time, 20)
  after <- lpr$cpp$patch$species[[1]]
  old <- seq_len(before$size)
  change <- after$log_densities[old] - before$log_densities
  small <- before$heights < 1.9
  tall <- before$heights > 2.1
  expect_gt(sum(small), 0)
  expect_gt(sum(tall), 0)
  expect_equal(change[small], rep(log(0.001), sum(small)), tolerance = 1e-3)
  expect_equal(change[tall], rep(0, sum(tall)), tolerance = 1e-3)

  ## A patch that keeps its states makes a start point at any census row, as
  ## the graph does at a fork age, from the state recorded there.
  kept <- plant:::landscape_patch_runner(scenario(p), keep_states = TRUE)
  plant:::start_trajectory(kept, 0, draw = FALSE)
  plant:::patch_advance(kept, kept$cpp$horizon)
  census <- plant:::patch_census(kept)
  k <- which(census$time >= 20)[[1]]
  start <- plant:::start_point_after_transition(kept, harvest(fraction = 0.5), "keep",
                                                step = k)
  expect_identical(start$time, census$time[[k]])
  expect_identical(start$from$row, k)
  child <- plant:::landscape_patch_runner(scenario(p))
  plant:::start_trajectory(child, start$time, start, draw = FALSE)
  resumed <- plant:::patch_census(child)
  expect_identical(unlist(resumed[1, same]), unlist(census[k, same]))
  plant:::patch_advance(child, child$cpp$entries[[2]])
  expect_identical(child$cpp$event_log$type, "harvest")
  expect_error(plant:::start_point_after_transition(lpr, patch_reset(), "release",
                                                    step = 1),
               "keep_states = TRUE")
})

test_that("the store follows its closed form, and a release delivers it", {
  ## Between two census rows the output is taken as constant, and the store
  ## follows d s / dt = (1 - d) r - s / L exactly: from s0 over dt, with
  ## produced seed P = r dt, s = s0 e^(-dt/L) + (1 - d) P L (1 - e^(-dt/L)) / dt.
  p <- landscape_parameters(20)
  sc <- scenario(p)
  d <- 0.25
  L <- 7
  decaying <- plant:::landscape_patch_runner(sc, dispersal = offspring_dispersal(
    dispersed = d, store_lifetime = L, arrivals = "prescribed"))
  plant:::start_trajectory(decaying, 0)
  plant:::patch_advance(decaying, decaying$cpp$horizon)
  census <- plant:::patch_census(decaying)
  dt <- diff(census$age)
  produced <- diff(census$offspring_1)
  s <- census$store_1[[1]]
  for (k in seq_along(dt)) {
    s <- s * exp(-dt[[k]] / L) +
      (1 - d) * produced[[k]] * (-expm1(-dt[[k]] / L)) / (dt[[k]] / L)
    expect_equal(census$store_1[[k + 1L]], s, tolerance = 1e-12)
  }
  expect_gt(max(census$store_1), 0)

  ## A store that never decays holds the share kept of all that was produced.
  dispersal <- offspring_dispersal(dispersed = d, arrivals = "prescribed")
  lpr <- plant:::landscape_patch_runner(sc, dispersal = dispersal, stops = c(15, 16))
  plant:::start_trajectory(lpr, 0)
  plant:::patch_advance(lpr, 15)
  census <- plant:::patch_census(lpr)
  expect_equal(census$store_1, (1 - d) * census$offspring_1, tolerance = 1e-12)
  kept <- census$store_1[[nrow(census)]]
  expect_gt(kept, 0)

  ## A transition that does not release carries the store.
  carried <- plant:::start_point_after_transition(lpr, harvest(fraction = 0.5), "keep")
  expect_identical(carried$store, kept)
  expect_identical(carried$release, 0)

  ## A releasing reset empties it into the next trajectory, which receives it
  ## over the release period beside the dispersed rain.
  account <- plant:::patch_seed_account(lpr)
  start <- plant:::start_point_after_transition(lpr, patch_reset(), "release")
  expect_identical(start$release, kept)
  expect_identical(start$store, 0)
  plant:::start_trajectory(lpr, 15, start)
  expect_identical(plant:::patch_census(lpr)$store_1[[1]], 0)
  plant:::patch_advance(lpr, 16)
  arrived <- plant:::patch_seed_account(lpr)$arrived - account$arrived
  expect_equal(arrived, 20 * 1 + kept, tolerance = 1e-12)

  ## Under closed coupling the seed rain is the landscape's, given by the solver.
  closed <- plant:::landscape_patch_runner(sc, dispersal = offspring_dispersal(dispersed = d))
  expect_error(plant:::start_trajectory(closed, 0), "give `birth_rate`")
  plant:::start_trajectory(closed, 0, birth_rate = 5)
  expect_identical(closed$birth_rate, 5)
  expect_identical(closed$cpp$parameters$strategies[[1]]$birth_rate_y, 5)
})

test_that("seed a reset brings in arrives as a release of the store does", {
  ## A reset bringing `a` into a patch with no store starts the trajectory
  ## that a start point releasing `a` starts.
  p <- landscape_parameters(10)
  a <- 3
  arrival <- transition("arrival", 1, patch_reset(offspring = a))
  lpr <- plant:::landscape_patch_runner(scenario(p, events = events(arrival)), stops = 5)
  plant:::start_trajectory(lpr, 0, draw = FALSE)
  plant:::patch_advance(lpr, 5)
  start <- plant:::start_point_after_transition(lpr, arrival$outcome, arrival$store)
  expect_identical(start$brought, a)
  plant:::start_trajectory(lpr, 5, start, draw = FALSE)
  account <- plant:::patch_seed_account(lpr)
  plant:::patch_advance(lpr, lpr$cpp$horizon)

  released <- plant:::landscape_patch_runner(scenario(p))
  plant:::start_trajectory(released, 5, plant:::start_point(5, store = 0,
                                                            release = a))
  plant:::patch_advance(released, released$cpp$horizon)
  expect_identical(plant:::patch_census(lpr), plant:::patch_census(released))
  ## What arrives over the trajectory is the rain and the seed brought in,
  ## and the birth rate it ran under carries both.
  arrived <- plant:::patch_seed_account(lpr)$arrived - account$arrived
  expect_equal(arrived, 20 * 10 + a, tolerance = 1e-12)
  rate <- lpr$cpp$parameters$strategies[[1]]
  expect_equal(trapezium(rate$birth_rate_x, rate$birth_rate_y), 20 * 10 + a,
               tolerance = 1e-10)
})

test_that("a store a reset keeps reappears at the next release; a lost one does not", {
  p <- landscape_parameters(20)
  dispersal <- offspring_dispersal(dispersed = 0.25, arrivals = "prescribed")
  ## The store held at 15, and the release at 16 after a reset at 15 that
  ## does `store` to it, or (NULL) after a start on bare ground with none.
  next_release <- function(store) {
    lpr <- plant:::landscape_patch_runner(scenario(p), dispersal = dispersal, stops = c(15, 16))
    plant:::start_trajectory(lpr, 0)
    plant:::patch_advance(lpr, 15)
    held <- plant:::patch_seed_account(lpr)$store
    plant:::start_trajectory(lpr, 15, if (!is.null(store)) {
      plant:::start_point_after_transition(lpr, patch_reset(), store)
    })
    plant:::patch_advance(lpr, 16)
    c(held = held, release = plant:::start_point_after_transition(
      lpr, patch_reset(), "release")$release)
  }
  kept <- next_release("keep")
  expect_gt(kept[["held"]], 0)
  expect_equal(kept[["release"]], kept[["held"]], tolerance = 1e-12)
  ## A lost store leaves only what the young stand has made since.
  expect_identical(next_release("lose")[["release"]],
                   next_release(NULL)[["release"]])
})

test_that("a patch's strategy reads the runner's birth-rate curve as straight lines", {
  ## The release ramps down over ramp_width. A monotone cubic through the same
  ## knots is flat at both ends of the ramp and departs from the line between
  ## them, so reading inside the ramp tells the two apart.
  for (model in c("FF16", "TF24")) {
    lpr <- plant:::landscape_patch_runner(
      scenario(landscape_parameters(30, model = model)))
    plant:::start_trajectory(lpr, 0, plant:::start_point(0, store = 0, release = 5),
                             draw = FALSE)
    s <- lpr$cpp$patch$parameters$strategies[[1]]
    expect_identical(s$birth_rate_interpolation, "linear")
    x <- s$birth_rate_x
    y <- s$birth_rate_y
    u <- c(x[[2]] + (x[[3]] - x[[2]]) * c(0.25, 0.5, 0.75), 5, 29.9)
    read <- lpr$cpp$patch$species[[1]]$extrinsic_drivers$evaluate_range(
      "birth_rate", u)
    expect_equal(read, approx(x, y, u)$y, tolerance = 1e-12)
  }
})

test_that("a trajectory resumes from a state within a ramp's width of its start", {
  ## The resumed curve takes what came before t0 - ramp_width: here nothing but
  ## the history's value there, one point.
  p <- landscape_parameters(30)
  for (dt in c(5e-7, 1e-6)) {
    kept <- plant:::landscape_patch_runner(scenario(p), keep_states = TRUE,
                                           stops = dt)
    plant:::start_trajectory(kept, 0, draw = FALSE)
    plant:::patch_advance(kept, kept$cpp$entries[[3]])
    census <- plant:::patch_census(kept)
    start <- plant:::start_point_after_transition(kept, harvest(fraction = 0.5), "keep",
                                                  step = which(census$time == dt)[[1]])
    child <- plant:::landscape_patch_runner(scenario(p))
    expect_no_error(plant:::start_trajectory(child, start$time, start, draw = FALSE))
    expect_no_error(plant:::patch_advance(child, child$cpp$entries[[2]]))
  }
})
