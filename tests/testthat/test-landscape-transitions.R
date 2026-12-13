# Transitions, seed coupling and the patch engine both landscape solvers share.

test_that("transition() and the hazards check what they are given", {
  tr <- stand_replacing(0.1)
  expect_s3_class(tr, "plant_transition")
  expect_identical(tr$hazard$kind, "constant")
  expect_identical(tr$hazard$rate, 0.1)
  expect_identical(tr$outcome$type, "reset")
  expect_identical(tr$store, "release")

  surface <- plant:::transition("partial", plant:::hazard_weibull(20),
                                harvest(fraction = 0.999, size_max = 2))
  expect_identical(surface$store, "keep")
  expect_identical(surface$outcome$params,
                   list(fraction = 0.999, size_min = 0, size_max = 2))
  expect_identical(plant:::transition("f", 1, harvest(fraction = 0.5),
                                      store = "lose")$store, "lose")

  expect_error(plant:::transition("", 1), "one string")
  expect_error(plant:::transition("f", "often"), "hazard")
  expect_error(plant:::transition("f", -1), "zero or more")
  expect_error(plant:::transition("f", 1, outcome = "reset"), "reset()")
  expect_error(plant:::transition("f", 1, harvest(fraction = 1)), "below 1")
  expect_error(plant:::transition("f", 1, store = TRUE), "\"lose\"")
  expect_error(plant:::transition("f", 1, store = "spill"), "\"lose\"")
  expect_identical(plant:::reset(seed = c(2, 0))$seed, c(2, 0))
  expect_error(plant:::reset(seed = -1), "zero or more")
  expect_error(plant:::reset(seed = NA), "zero or more")
  ## A reset brings one amount of seed per species the patch holds.
  two <- plant:::transition("arrival", 1, plant:::reset(seed = c(1, 2)))
  expect_error(plant:::patch_engine(scenario(landscape_parameters(5),
                                             events = events(two))),
               "\"arrival\" brings 2 amount\\(s\\).*holds 1 species: give 1")
  ## The graph refuses it by the same check, before any patch starts.
  expect_error(run(landscape(scenario(landscape_parameters(5),
                                      events = events(two))), as = "graph"),
               "\"arrival\" brings 2 amount\\(s\\).*holds 1 species: give 1")
  ## Only a reset brings seed in: a `seed` on any other outcome is refused.
  thinning <- harvest(fraction = 0.5)
  thinning$seed <- 2
  thin <- plant:::transition("thinning", 1, thinning)
  expect_error(plant:::patch_engine(scenario(landscape_parameters(5),
                                             events = events(thin))),
               "\"thinning\": only reset\\(\\) brings seed in")

  expect_error(plant:::hazard_weibull(-30), "mean_interval")
  expect_error(plant:::hazard_weibull(30, shape = 0), "shape")
  expect_error(plant:::hazard_age("f"), "function of age")
  expect_error(plant:::hazard_age(function(a) -a), "finite rates")
  expect_error(plant:::hazard_age(function(a) 1), "finite rates")
  expect_error(plant:::hazard_state(function(state) 1), "max")
  expect_error(plant:::hazard_state(function(state) 1, max = Inf), "max")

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

  seed <- plant:::seed_coupling(dispersed = 0.2, store_lifetime = 10)
  coupled <- landscape(sc, n = 2, seed = seed)
  expect_identical(coupled$seed, seed)
  expect_named(coupled, c("patches", "flows", "area", "seed"))

  expect_error(landscape(list(a = sc), n = 2), "one scenario")
  expect_error(landscape(sc, n = 2, layout = cells), "not both")
  expect_error(landscape(sc, n = 0), "1 or more")
  expect_error(landscape(sc, n = 1.5), "whole number")
  expect_error(landscape(sc, layout = matrix(1:4, 2)), "character matrix")
  expect_error(landscape(sc, layout = matrix("a", 1, 2)), "its own")
  expect_error(landscape(sc, seed = "even"), "seed_coupling")
  expect_error(landscape(sc, seed = plant:::seed_coupling(dispersed = c(0.1, 0.2))),
               "1 species")
})

test_that("seed_coupling(), finite_patches() and trajectory_graph() check settings", {
  seed <- plant:::seed_coupling()
  expect_identical(unclass(seed), list(dispersed = 1, store_lifetime = Inf,
                                       bank_lifetime = 0, release_period = 0.1,
                                       closed = TRUE))
  expect_identical(plant:::seed_per_species(
    plant:::seed_coupling(dispersed = c(0.1, 0.3)), 2)$dispersed, c(0.1, 0.3))
  expect_identical(plant:::seed_per_species(seed, 3)$store_lifetime, rep(Inf, 3))
  expect_error(plant:::seed_coupling(dispersed = 1.5), "between 0 and 1")
  expect_error(plant:::seed_coupling(store_lifetime = 0), "positive")
  expect_error(plant:::seed_coupling(bank_lifetime = -1), "zero or more")
  expect_error(plant:::seed_coupling(release_period = 0), "positive")
  expect_error(plant:::seed_coupling(closed = NA), "TRUE or FALSE")

  fp <- plant:::finite_patches(interval = 1, window = c(100, 200))
  expect_s3_class(fp, "plant_finite_patches")
  expect_identical(fp$patch_threads, 1L)
  expect_error(plant:::finite_patches(interval = 0), "interval")
  expect_error(plant:::finite_patches(window = c(5, 1)), "window")
  expect_error(plant:::finite_patches(patch_threads = 0), "patch_threads")

  tg <- plant:::trajectory_graph(merge_on = "leaf_area")
  expect_s3_class(tg, "plant_graph_settings")
  expect_identical(tg$firing_ages, 16L)
  expect_error(plant:::trajectory_graph(firing_ages = 0), "firing_ages")
  expect_error(plant:::trajectory_graph(prune = 1), "prune")
  expect_error(plant:::trajectory_graph(merge_tolerance = -1), "merge_tolerance")
  expect_error(plant:::trajectory_graph(max_depth = -1), "max_depth")
  expect_error(plant:::trajectory_graph(merge_on = 1), "merge_on")

  expect_s3_class(plant:::landscape_solver("patches"), "plant_finite_patches")
  expect_s3_class(plant:::landscape_solver("graph"), "plant_graph_settings")
  expect_error(plant:::landscape_solver("lattice"), "`as`")
})

test_that("run(landscape) is unchanged without transitions or seed coupling", {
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
  settings <- plant:::finite_patches(interval = 1)
  land <- landscape(scenario(landscape_parameters(5)), n = 2,
                    seed = prescribed_seed())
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
  res <- run(landscape(scenario(weighted), n = 2, seed = prescribed_seed()),
             as = settings, until = 5)
  expect_identical(res$settings, settings)
  expect_identical(res$landscape$patches[[1]]$p$fitness_weighting, "none")
  expect_true(all(res$history$transitions$transition == "stand-replacing"))
  expect_error(run(landscape(scenario(fitness_window(weighted, 1, 4)),
                             seed = prescribed_seed()),
                   as = settings, until = 5), "must be \"none\"")
})

test_that("run(landscape) runs finite patches and refuses the rest by name", {
  p <- landscape_parameters(5)
  disturbed <- scenario(p, events = events(stand_replacing(0.1)))
  set.seed(1)
  open <- landscape(disturbed, n = 2, seed = prescribed_seed())
  expect_s3_class(run(open), "plant_landscape_run")
  ## A closed seed rain couples the patches, which finite patches refuse.
  expect_error(run(landscape(disturbed, n = 2)),
               "independent.*landscape-910-parked-coupled")
  expect_error(run(landscape(scenario(p), n = 2,
                             seed = plant:::seed_coupling(dispersed = 0.5)),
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
  pe <- plant:::patch_engine(sc)
  plant:::patch_start(pe, 0)
  plant:::patch_advance(pe, pe$engine$horizon)
  census <- plant:::patch_census(pe)
  expect_identical(nrow(census), length(pe$engine$entries))
  expect_identical(census$offspring_1[[nrow(census)]], ref$offspring_production)
  expect_identical(pe$engine$patch$ode_state, ref$solver$patch$ode_state)

  ## From 50, on calendar time, to the solver's tolerance.
  late <- plant:::patch_engine(sc)
  plant:::patch_start(late, 50)
  plant:::patch_advance(late, late$engine$horizon)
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

  late <- plant:::patch_engine(scenario(p, env = calendar))
  plant:::patch_start(late, 50)
  plant:::patch_advance(late, late$engine$horizon)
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
  pe <- plant:::patch_engine(scenario(p, env = env), stops = 2)
  plant:::patch_start(pe, 0, draw = FALSE)
  plant:::patch_advance(pe, 2)
  expect_false(isTRUE(all.equal(
    pe$engine$patch$environment$get_soil_water_state(), initial)))
  plant:::patch_start(pe, 2, draw = FALSE)
  expect_identical(pe$engine$patch$environment$get_soil_water_state(), initial)
})

test_that("the census has its generic columns, and a model's metrics where declared", {
  p <- landscape_parameters(5)
  p2 <- add_strategies(p, trait_matrix(0.15, "lma"), birth_rate = 5)
  pe <- plant:::patch_engine(scenario(p2))
  plant:::patch_start(pe, 0)
  plant:::patch_advance(pe, pe$engine$horizon)
  census <- plant:::patch_census(pe)
  expect_named(census, c("time", "age", "height_max", "leaf_area",
                         "mass_above_ground", "area_stem",
                         "height_max_1", "density_1", "offspring_1", "store_1",
                         "leaf_area_1", "mass_above_ground_1", "area_stem_1",
                         "height_max_2", "density_2", "offspring_2", "store_2",
                         "leaf_area_2", "mass_above_ground_2", "area_stem_2"))
  last <- census[nrow(census), ]
  expect_equal(unlist(last[c("leaf_area", "mass_above_ground", "area_stem")]),
               stand_census(pe$engine$runner(FALSE))[c("leaf_area", "mass_above_ground",
                                                       "area_stem")])
  species <- pe$engine$patch$species
  expect_identical(c(last$height_max_1, last$height_max_2),
                   vapply(species, function(s) s$height_max, numeric(1)))
  expect_identical(c(last$offspring_1, last$offspring_2),
                   pe$engine$patch$offspring_production)
  expect_true(all(diff(census$offspring_1) >= 0))

  ## The density against the tidied run's integral over size, on the same steps.
  one <- scenario(p)
  pe1 <- plant:::patch_engine(one)
  plant:::patch_start(pe1, 0)
  plant:::patch_advance(pe1, pe1$engine$horizon)
  totals <- integrate_over_size_distribution(tidy(run(one, record = "steps"))$species)
  expect_equal(plant:::patch_census(pe1)$density_1[-1], totals$density,
               tolerance = 1e-12)

  ## K93 declares no census metrics, so it has the generic columns alone.
  k93 <- plant:::patch_engine(scenario(landscape_parameters(5, "K93")))
  plant:::patch_start(k93, 0)
  plant:::patch_advance(k93, k93$engine$horizon)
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
  pe <- plant:::patch_engine(sc)
  plant:::patch_start(pe, 0)
  plant:::patch_advance(pe, pe$engine$horizon)
  list(scenario = sc, census = plant:::patch_census(pe),
       metrics = pe$engine$metrics)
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
  gated <- plant:::transition("disturbance", plant:::hazard_state(
    function(s) 0.2 * (s$mass_above_ground_1 > 0.5 * s$mass_above_ground), 0.2))
  land <- landscape(scenario(p, events = events(gated)),
                    seed = prescribed_seed())
  g <- run(land, as = plant:::trajectory_graph(firing_ages = 2, max_depth = 1))
  expect_gt(nrow(g$transitions), 0)
  census <- tidy(g)$census
  expect_setequal(census$species[census$metric == "mass_above_ground"],
                  c(NA, "1", "2"))
  set.seed(2)
  fp <- run(landscape(scenario(p, events = events(gated)), n = 2,
                      seed = prescribed_seed()),
            as = plant:::finite_patches(interval = 1), until = 30)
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
  rate <- function(a) plant:::weibull_hazard(weibull$hazard, "rate", a)
  by_age <- plant:::transition("disturbance", plant:::hazard_age(rate))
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
  thinned <- plant:::transition(
    "disturbance", plant:::hazard_state(function(state) 0.1 * (state$age > 10), max = 0.25))
  n <- 2000
  first <- numeric(n)
  accepted <- 0
  late <- 0
  kinds <- character(0)
  for (i in seq_len(n)) {
    draws <- plant:::draw_transitions(list(thinned), 0, 200)
    kinds <- union(kinds, draws$kind)
    occurs <- plant:::draws_occur(draws, thinned,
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
  h <- plant:::hazard_weibull(regime$mean_interval(), 2)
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
  expect_equal(vapply(e, function(x) plant:::hazard_inverse(h, x, Inf),
                      numeric(1)),
               vapply(exp(-e), regime$icdf, numeric(1)), tolerance = 1e-13)

  ## Other shapes, against R's Weibull distribution of the same mean.
  for (k in c(0.7, 1, 1.5, 3)) {
    h <- plant:::hazard_weibull(20, k)
    s <- 20 / gamma(1 + 1 / k)
    a <- c(0.1, 1, 10, 40)
    expect_equal(plant:::hazard_cumulative(h, a),
                 -pweibull(a, k, s, lower.tail = FALSE, log.p = TRUE),
                 tolerance = 1e-12)
    expect_equal(plant:::hazard_rate(h, data.frame(age = a)),
                 dweibull(a, k, s) / pweibull(a, k, s, lower.tail = FALSE),
                 tolerance = 1e-12)
    expect_equal(vapply(e, function(x) plant:::hazard_inverse(h, x, Inf),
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
  pe <- plant:::patch_engine(sc, stops = 30)
  plant:::patch_start(pe, 0)
  drawn <- pe$draws$time
  out <- plant:::patch_advance(pe, 30)
  log <- plant:::patch_transitions(pe)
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
  expect_identical(pe$engine$time, 30)
  expect_error(plant:::patch_advance(pe, 31), "cannot stop")
  expect_error(plant:::patch_advance(pe, 20), "past `to`")

  ## A state hazard above its max stops the run, naming it.
  hot <- scenario(p, events = events(plant:::transition(
    "partial", plant:::hazard_state(function(state) rep(5, nrow(state)),
                                         max = 2),
    harvest(fraction = 0.5))))
  pe <- plant:::patch_engine(hot)
  plant:::patch_start(pe, 0)
  expect_error(plant:::patch_advance(pe, pe$engine$horizon),
               "\"partial\": its hazard is 5 .* above its max of 2")
})

test_that("a harvest outcome removes what it should", {
  p <- landscape_parameters(30)
  pe <- plant:::patch_engine(scenario(p), stops = 20)
  plant:::patch_start(pe, 0)
  plant:::patch_advance(pe, 20)
  before <- pe$engine$patch$species[[1]]
  arrival <- plant:::patch_census(pe)[pe$engine$rows, ]
  start <- plant:::patch_start_point(pe, harvest(fraction = 0.999, size_max = 2),
                                     store = "keep",
                                     transition = "partial")
  expect_identical(start$time, 20)
  expect_identical(start$outcome$type, "harvest")

  plant:::patch_start(pe, 20, start)
  ## The first row is the patch on arrival, before the harvest at its instant.
  first <- plant:::patch_census(pe)
  expect_identical(nrow(first), 1L)
  ## The state the new trajectory resumed is the one the patch had on arrival.
  same <- c("time", "height_max", "leaf_area", "height_max_1", "density_1")
  expect_identical(unlist(first[1, same]), unlist(arrival[1, same]))
  expect_identical(pe$engine$patch$species[[1]]$size, before$size)
  plant:::patch_advance(pe, pe$engine$entries[[2]])
  census <- plant:::patch_census(pe)
  expect_lt(census$density_1[[2]], census$density_1[[1]])

  log <- pe$engine$event_log
  expect_identical(log$type, "harvest")
  expect_identical(log$time, 20)
  after <- pe$engine$patch$species[[1]]
  old <- seq_len(before$size)
  change <- after$log_densities[old] - before$log_densities
  small <- before$heights < 1.9
  tall <- before$heights > 2.1
  expect_gt(sum(small), 0)
  expect_gt(sum(tall), 0)
  expect_equal(change[small], rep(log(0.001), sum(small)), tolerance = 1e-3)
  expect_equal(change[tall], rep(0, sum(tall)), tolerance = 1e-3)

  ## A patch that keeps its states makes a start point at any census row, as
  ## the graph does at a firing age, from the state recorded there.
  kept <- plant:::patch_engine(scenario(p), collect = TRUE)
  plant:::patch_start(kept, 0, draw = FALSE)
  plant:::patch_advance(kept, kept$engine$horizon)
  census <- plant:::patch_census(kept)
  k <- which(census$time >= 20)[[1]]
  start <- plant:::patch_start_point(kept, harvest(fraction = 0.5), "keep",
                                     step = k)
  expect_identical(start$time, census$time[[k]])
  expect_identical(start$from$row, k)
  child <- plant:::patch_engine(scenario(p))
  plant:::patch_start(child, start$time, start, draw = FALSE)
  resumed <- plant:::patch_census(child)
  expect_identical(unlist(resumed[1, same]), unlist(census[k, same]))
  plant:::patch_advance(child, child$engine$entries[[2]])
  expect_identical(child$engine$event_log$type, "harvest")
  expect_error(plant:::patch_start_point(pe, plant:::reset(), "release",
                                         step = 1),
               "collect = TRUE")
})

test_that("the store follows its closed form, and a release delivers it", {
  ## Between two census rows the output is taken as constant, and the store
  ## follows d s / dt = (1 - d) r - s / L exactly: from s0 over dt, with
  ## produced seed P = r dt, s = s0 e^(-dt/L) + (1 - d) P L (1 - e^(-dt/L)) / dt.
  p <- landscape_parameters(20)
  sc <- scenario(p)
  d <- 0.25
  L <- 7
  decaying <- plant:::patch_engine(sc, seed = plant:::seed_coupling(
    dispersed = d, store_lifetime = L, closed = FALSE))
  plant:::patch_start(decaying, 0)
  plant:::patch_advance(decaying, decaying$engine$horizon)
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
  seed <- plant:::seed_coupling(dispersed = d, closed = FALSE)
  pe <- plant:::patch_engine(sc, seed = seed, stops = c(15, 16))
  plant:::patch_start(pe, 0)
  plant:::patch_advance(pe, 15)
  census <- plant:::patch_census(pe)
  expect_equal(census$store_1, (1 - d) * census$offspring_1, tolerance = 1e-12)
  kept <- census$store_1[[nrow(census)]]
  expect_gt(kept, 0)

  ## A transition that does not release carries the store.
  carried <- plant:::patch_start_point(pe, harvest(fraction = 0.5), "keep")
  expect_identical(carried$store, kept)
  expect_identical(carried$release, 0)

  ## A releasing reset empties it into the next trajectory, which receives it
  ## over the release period beside the dispersed rain.
  account <- plant:::patch_seed_account(pe)
  start <- plant:::patch_start_point(pe, plant:::reset(), "release")
  expect_identical(start$release, kept)
  expect_identical(start$store, 0)
  plant:::patch_start(pe, 15, start)
  expect_identical(plant:::patch_census(pe)$store_1[[1]], 0)
  plant:::patch_advance(pe, 16)
  arrived <- plant:::patch_seed_account(pe)$arrived - account$arrived
  expect_equal(arrived, 20 * 1 + kept, tolerance = 1e-12)

  ## Under closed coupling the seed rain is the landscape's, given by the solver.
  closed <- plant:::patch_engine(sc, seed = plant:::seed_coupling(dispersed = d))
  expect_error(plant:::patch_start(closed, 0), "give `seed_rain`")
  plant:::patch_start(closed, 0, seed_rain = 5)
  expect_identical(closed$rain, 5)
  expect_identical(closed$engine$parameters$strategies[[1]]$birth_rate_y, 5)
})

test_that("seed a reset brings in arrives as a release of the store does", {
  ## A reset bringing `a` into a patch with no store starts the trajectory
  ## that a start point releasing `a` starts.
  p <- landscape_parameters(10)
  a <- 3
  arrival <- plant:::transition("arrival", 1, plant:::reset(seed = a))
  pe <- plant:::patch_engine(scenario(p, events = events(arrival)), stops = 5)
  plant:::patch_start(pe, 0, draw = FALSE)
  plant:::patch_advance(pe, 5)
  start <- plant:::patch_start_point(pe, arrival$outcome, arrival$store)
  expect_identical(start$brought, a)
  plant:::patch_start(pe, 5, start, draw = FALSE)
  account <- plant:::patch_seed_account(pe)
  plant:::patch_advance(pe, pe$engine$horizon)

  released <- plant:::patch_engine(scenario(p))
  plant:::patch_start(released, 5, plant:::start_point(5, store = 0,
                                                       release = a))
  plant:::patch_advance(released, released$engine$horizon)
  expect_identical(plant:::patch_census(pe), plant:::patch_census(released))
  ## What arrives over the trajectory is the rain and the seed brought in,
  ## and the birth rate it ran under carries both.
  arrived <- plant:::patch_seed_account(pe)$arrived - account$arrived
  expect_equal(arrived, 20 * 10 + a, tolerance = 1e-12)
  rate <- pe$engine$parameters$strategies[[1]]
  expect_equal(trapezium(rate$birth_rate_x, rate$birth_rate_y), 20 * 10 + a,
               tolerance = 1e-10)
})

test_that("a store a reset keeps reappears at the next release; a lost one does not", {
  p <- landscape_parameters(20)
  seed <- plant:::seed_coupling(dispersed = 0.25, closed = FALSE)
  ## The store held at 15, and the release at 16 after a reset at 15 that
  ## does `store` to it, or (NULL) after a start on bare ground with none.
  next_release <- function(store) {
    pe <- plant:::patch_engine(scenario(p), seed = seed, stops = c(15, 16))
    plant:::patch_start(pe, 0)
    plant:::patch_advance(pe, 15)
    held <- plant:::patch_seed_account(pe)$store
    plant:::patch_start(pe, 15, if (!is.null(store)) {
      plant:::patch_start_point(pe, plant:::reset(), store)
    })
    plant:::patch_advance(pe, 16)
    c(held = held, release = plant:::patch_start_point(
      pe, plant:::reset(), "release")$release)
  }
  kept <- next_release("keep")
  expect_gt(kept[["held"]], 0)
  expect_equal(kept[["release"]], kept[["held"]], tolerance = 1e-12)
  ## A lost store leaves only what the young stand has made since.
  expect_identical(next_release("lose")[["release"]],
                   next_release(NULL)[["release"]])
})

test_that("seed output split by its arrival adds up to the census", {
  ## With seed kept in the patch the graph has the engine split each census
  ## row's seed output by the arrival it came from. With no lineage that is the
  ## dispersed rain and the release into this trajectory, which add up to the
  ## seed the patch produced.
  p <- landscape_parameters(20)
  seed <- plant:::seed_coupling(dispersed = 0.5, store_lifetime = 5,
                                closed = FALSE)
  pe <- plant:::patch_engine(scenario(p), seed = seed)
  pe$engine$attribute(numeric(0))
  plant:::patch_start(pe, 0, plant:::start_point(0, store = 0, release = 3),
                      draw = FALSE)
  plant:::patch_advance(pe, pe$engine$horizon)
  census <- plant:::patch_census(pe)
  split <- pe$engine$attribution[[1]]
  expect_identical(dim(split), c(nrow(census), 2L))
  gained <- sweep(split, 2L, split[1L, ])
  expect_true(all(gained[nrow(gained), ] > 0))
  expect_equal(rowSums(gained), census$offspring_1,
               tolerance = 1e-8)
  ## Without attribute() no split is kept.
  plain <- plant:::patch_engine(scenario(p), seed = seed)
  plant:::patch_start(plain, 0)
  expect_null(plain$engine$attribution[[1]])
})
