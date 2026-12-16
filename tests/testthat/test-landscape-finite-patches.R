# Finite patches, uncoupled: each patch on the landscape patch runner through
# its own history of transitions, under a prescribed seed rain.

finite_columns <- list(
  census    = c("patch", "time", "age", "metric", "species", "value"),
  events    = c("patch", "time", "age", "transition", "outcome",
                "trajectory"),
  offspring = c("time", "patch", "species", "arriving", "produced", "store"),
  landscape = c("time", "species", "birth_rate", "offspring_production"),
  patches   = c("patch", "area", "row", "col"),
  cost      = c("solver", "elapsed", "patch_years", "restarts"))

test_that("uncoupled finite patches give a landscape run with its history", {
  set.seed(427)
  settings <- finite_patches(census_interval = 1)
  land <- landscape(disturbed_scenario(), n = 3, dispersal = prescribed_arrivals())
  res <- run(land, as = settings, until = 10)
  expect_s3_class(res, "plant_landscape_run")
  expect_named(res, c("landscape", "patches", "transfers",
                      "offspring_production", "net_reproduction_ratios",
                      "method", "time", "complete", "birth_rate",
                      "history", "settings", "cost"))
  expect_identical(res$landscape, land)
  expect_identical(res$settings, settings)
  expect_identical(res$time, 10)
  expect_identical(nrow(res$transfers), 0L)
  expect_output(print(res), "3 patch\\(es\\) as finite patches, at t = 10")

  ## Each patch's current trajectory, as a plant_run of a copy of its runner.
  state <- attr(res, "finite_patches")
  for (patch in names(land$patches)) {
    expect_s3_class(res$patches[[patch]], "plant_run")
    expect_identical(res$patches[[patch]]$time, 10)
    expect_identical(res$patches[[patch]]$solver$time,
                     state$patch_runners[[patch]]$cpp$time)
    expect_identical(res$patches[[patch]]$solver$patch$ode_state,
                     state$patch_runners[[patch]]$cpp$patch$ode_state)
  }

  ## The history: the census at every census time, every transition, and
  ## the seed of every interval.
  history <- res$history
  expect_named(history, c("census", "transitions", "offspring"))
  ## FF16's census: height_max and three metrics, then seven per species.
  expect_identical(nrow(history$census), 3L * 11L * 11L)
  expect_setequal(unique(history$census$time), 0:10)
  log <- do.call(rbind, lapply(names(land$patches), function(patch) {
    plant:::patch_transitions(state$patch_runners[[patch]])
  }))
  expect_identical(history$transitions$time, log$time)
  expect_identical(history$transitions$transition, log$transition)
  expect_identical(history$transitions$patch,
                   rep(names(land$patches), vapply(state$patch_runners, function(lpr) {
                     nrow(plant:::patch_transitions(lpr))
                   }, integer(1))))
  expect_gt(nrow(log), 0)
  offspring <- history$offspring
  expect_identical(nrow(offspring), 3L * 10L)
  expect_equal(offspring$arriving, rep(20, nrow(offspring)), tolerance = 1e-12)
  expect_identical(offspring$store, rep(0, nrow(offspring)))

  ## The landscape's values over the window, the second half of the run.
  in_window <- offspring$time > 5
  expect_equal(res$offspring_production,
               mean(offspring$produced[in_window]), tolerance = 1e-12)
  expect_identical(res$birth_rate, 20)
  expect_equal(res$net_reproduction_ratios, res$offspring_production / 20,
               tolerance = 1e-12)
  expect_identical(res$cost$patch_years, 30)
  expect_identical(res$cost$restarts, nrow(log))
  expect_gte(res$cost$elapsed, 0)
})

test_that("a finite patch with no transitions produces the seed a plain run does", {
  ## A patch that is never disturbed runs one trajectory over its lifetime, so
  ## the seed it produces is the plain run's offspring production, counted by
  ## SCM rather than by the patch runner's seed account.
  lifetime <- 30
  sc <- scenario(landscape_parameters(lifetime))
  ref <- run(sc)$offspring_production
  expect_gt(ref, 100)
  land <- landscape(sc, dispersal = prescribed_arrivals())
  seed <- function(census_interval) {
    res <- run(land, as = finite_patches(census_interval = census_interval),
               until = lifetime)
    expect_identical(nrow(res$history$transitions), 0L)
    sum(res$history$offspring$produced) * census_interval
  }
  ## One interval the patch's lifetime long adds no introduction.
  expect_equal(seed(lifetime), ref, tolerance = 1e-12)
  ## Shorter intervals add their census times to the schedule, which moves
  ## the seed produced by 2e-5 at yearly intervals.
  expect_equal(seed(1), ref, tolerance = 5e-5)
})

test_that("invaders in a finite patch with no transitions agree with run_mutant()", {
  ## The invaders' analogue of the test above: a patch that is never
  ## disturbed runs one trajectory, so each invader's ratio over the whole
  ## run, times its length, is run_mutant()'s on the plain run.
  lifetime <- 30
  sc <- scenario(landscape_parameters(lifetime))
  pm <- add_mutant(sc$p, trait_matrix(c(0.0825, 0.12), "lma"),
                   birth_rate = c(2, 2))
  ref <- run_mutant(run(sc), pm)$net_reproduction_ratios
  land <- landscape(sc, dispersal = prescribed_arrivals())
  ratio_errors <- function(census_interval) {
    res <- run(land, as = finite_patches(census_interval = census_interval,
                                         window = c(0, lifetime)),
               until = lifetime)
    run_mutant(res, pm)$net_reproduction_ratios * lifetime / ref - 1
  }
  ## The ratios differ by five orders of magnitude, so each is compared on
  ## its own scale. One interval the patch's lifetime long adds no
  ## introduction, so the two routes run the same schedule.
  expect_lt(max(abs(ratio_errors(lifetime))), 1e-12)
  ## Yearly census times enter the schedule, which moves the resident's ratio
  ## by 2e-5 and the invader's by 7e-4; both are held to the contract's 1%
  ## for invasion fitness.
  expect_lt(max(abs(ratio_errors(1))), 1e-2)
})

test_that("tidy() of finite patches gives its tables", {
  set.seed(910)
  cells <- matrix(c("a", "b", "c", "d"), 2, 2)
  res <- run(landscape(disturbed_scenario(), layout = cells,
                       dispersal = prescribed_arrivals()),
             as = finite_patches(census_interval = 2, window = c(4, 10)),
             until = 10)
  td <- tidy(res)
  expect_named(td, names(finite_columns))
  for (table in names(finite_columns)) {
    expect_named(td[[table]], finite_columns[[table]])
  }
  expect_identical(td$patches$patch, as.vector(cells))
  expect_identical(td$patches$row, c(1L, 2L, 1L, 2L))
  expect_identical(td$patches$col, c(1L, 1L, 2L, 2L))
  expect_equal(td$patches$area, rep(0.25, 4))

  ## A per-species metric is named without its species.
  census <- td$census
  expect_setequal(unique(census$metric[is.na(census$species)]),
                  c("height_max", "leaf_area", "mass_above_ground", "area_stem"))
  expect_setequal(unique(census$metric[!is.na(census$species)]),
                  c("height_max", "density", "offspring", "store", "leaf_area",
                    "mass_above_ground", "area_stem"))
  expect_identical(unique(census$species[!is.na(census$species)]), "1")
  ## Pivoted wide, a patch's rows are the patch runner's census at those times.
  a <- census[census$patch == "a" & census$time == 10, ]
  lpr <- attr(res, "finite_patches")$patch_runners$a
  last <- plant:::patch_census(lpr)
  last <- last[last$time == 10, ][1, ]
  expect_equal(a$value[a$metric == "leaf_area" & is.na(a$species)],
               last$leaf_area)
  expect_equal(a$value[a$metric == "leaf_area" & a$species %in% "1"],
               last$leaf_area_1)
  expect_equal(a$value[a$metric == "store" & a$species == "1"], last$store_1)

  ## The landscape table: per interval, the patches' rates by area share.
  per <- tapply(td$offspring$produced, td$offspring$time, mean)
  expect_equal(td$landscape$offspring_production, unname(as.vector(per)),
               tolerance = 1e-12)
  expect_equal(td$landscape$birth_rate, rep(20, 5))
  ## The window (4, 10] holds the intervals ending at 6, 8 and 10.
  expect_equal(res$offspring_production, mean(per[c("6", "8", "10")]),
               tolerance = 1e-12)
  expect_identical(td$events$trajectory,
                   res$history$transitions$trajectory)
})

test_that("a continued run is the run made in one call", {
  land <- landscape(disturbed_scenario(), n = 2, dispersal = prescribed_arrivals())
  settings <- finite_patches(census_interval = 1)
  set.seed(3)
  whole <- run(land, as = settings, until = 8)
  set.seed(3)
  half <- run(land, as = settings, until = 4)
  expect_output(print(half), "at t = 4")
  continued <- run(half, until = 8)
  expect_gt(nrow(whole$history$transitions), 0)
  expect_identical(continued$history, whole$history)
  expect_identical(continued$offspring_production, whole$offspring_production)
  expect_identical(continued$time, 8)
  ## The half-way result has moved on with its patches.
  expect_error(run(half, until = 10), "moved on")
  expect_error(run(continued, until = 9.5), "census time")
  expect_error(run(continued, until = 6), "at or past")
  expect_error(run(continued), "give `until`")
  expect_error(run(continued, until = 10, record = "steps"), "`until` alone")
})

test_that("a patch's store fills and is released into it at a reset", {
  set.seed(5)
  dispersal <- offspring_dispersal(dispersed = 0.5, arrivals = "prescribed")
  res <- run(landscape(disturbed_scenario(rate = 0.3), n = 2, dispersal = dispersal),
             as = finite_patches(census_interval = 1), until = 10)
  offspring_table <- res$history$offspring
  expect_gt(max(offspring_table$store), 0)
  ## Each patch's account closes: what arrived over the run is the dispersed
  ## rain plus every release, and a release is the store a reset emptied.
  resets <- res$history$transitions
  expect_gt(nrow(resets), 0)
  for (patch in c("1", "2")) {
    rows <- offspring_table[offspring_table$patch == patch, ]
    released <- sum(rows$arriving - 20)
    lpr <- attr(res, "finite_patches")$patch_runners[[patch]]
    expect_equal(released + 20 * 10,
                 plant:::patch_seed_account(lpr)$arrived, tolerance = 1e-12)
    expect_gte(released, 0)
  }
  expect_identical(res$birth_rate, 20)
})

test_that("a seeder holding seed has no ratio, one dispersing all of it has", {
  ## With seed held in the patch the ratio is not built: NA, in both
  ## solvers. With every seed dispersed the ratio is the output over the seed
  ## arriving from outside, which a seeder with no seed rain has where seed
  ## is brought in.
  graph <- function(dispersed, arrival) {
    run(arrival_landscape(dispersed, arrival), as = trajectory_graph(
      n_fork_ages = 2, max_depth = 2, prune = 0))$net_reproduction_ratios
  }
  patches <- function(dispersed, arrival) {
    set.seed(3)
    run(arrival_landscape(dispersed, arrival, n = 2),
        as = finite_patches(census_interval = 1),
        until = 40)$net_reproduction_ratios
  }
  expect_identical(graph(0.5, 0.2), NA_real_)
  expect_identical(patches(0.5, 0.2), NA_real_)
  expect_identical(patches(0, 0.2), NA_real_)
  expect_true(is.finite(graph(1, 0.2)))
  expect_true(is.finite(patches(1, 0.2)))
  ## Where nothing arrives at all there is no ratio.
  expect_identical(graph(1, 0), NA_real_)
  expect_identical(patches(1, 0), NA_real_)
})

test_that("a kind of arrival is left out of the ratio only where no seed comes", {
  ## Two patches each receiving half of every patch's dispersed seed, the
  ## first receiving nothing over the window: seed comes into it, so its
  ## ratio per seed, and the landscape's, is missing.
  lands <- matrix(0.5, 2, 2)
  expect_identical(net_reproduction_ratio_from_arrivals(lands %*% diag(c(0, 4)), NULL, c(0, 1)),
                   NA_real_)
  ## A kind by which nothing arrived and into which no seed comes is left out.
  expect_equal(net_reproduction_ratio_from_arrivals(matrix(0, 1, 2), matrix(c(0, 3), 1, 2), c(0, 2)),
               1.5)
})

test_that("finite patches run K93, whose census is the generic one", {
  set.seed(93)
  res <- run(landscape(disturbed_scenario(model = "K93"), n = 2,
                       dispersal = prescribed_arrivals()),
             as = finite_patches(census_interval = 2), until = 6)
  expect_setequal(unique(res$history$census$metric),
                  c("height_max", "density", "offspring", "store"))
  expect_identical(unique(res$history$census$metric[is.na(res$history$census$species)]),
                   "height_max")
})

test_that("finite patches refuse what they do not take, by name", {
  sc <- disturbed_scenario()
  ## A closed seed rain, which a landscape given no dispersal has, couples the
  ## patches, which are refused.
  expect_error(run(landscape(sc, n = 2), until = 1),
               "independent.*arrivals = .prescribed.*not built")
  expect_error(run(landscape(sc, n = 2, dispersal = offspring_dispersal(dispersed = 0.5)),
                   until = 1), "independent")
  cells <- matrix(c("a", "b"), 1, 2)
  expect_error(run(landscape(sc, layout = cells,
                             lattice_flows(cells, "resource",
                                           elevation = matrix(c(1, 0), 1, 2)),
                             dispersal = prescribed_arrivals())),
               "no resource flows")
  land <- landscape(sc, n = 2, dispersal = prescribed_arrivals())
  expect_error(run(land, refine_schedule = TRUE, until = 2), "refine")
  expect_error(run(land, record = "states", until = 2), "states")
  expect_error(run(land, until = 1.3), "census time")
  expect_error(run(land, method = "stochastic"), "deterministic")
  set.seed(1)
  res <- run(land, until = 2)

  ## record = "steps" keeps every step of each patch's current trajectory.
  set.seed(1)
  kept <- run(land, until = 2, record = "steps")
  expect_identical(kept$patches[[1]]$record, "steps")
  expect_gt(nrow(tidy(kept$patches[[1]])$species), 0)
  expect_identical(kept$history, res$history)
})

test_that("a patch weighted by patch age runs its regime as a transition", {
  p <- testing_parameters("FF16")
  p$max_patch_lifetime <- 10
  p$node_schedule_times <- list()
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 20)
  dispersal <- offspring_dispersal(arrivals = "prescribed")
  set.seed(1)
  res <- run(landscape(scenario(p), n = 2, dispersal = dispersal), until = 10)
  expect_identical(res$landscape$patches[[1]]$p$fitness_weighting, "none")
  expect_gt(nrow(res$history$transitions), 0L)
  expect_true(all(res$history$transitions$transition == "stand-replacing"))

  ## The transition a user would write for that regime.
  hand <- p
  hand$fitness_weighting <- "none"
  weibull <- hazard_weibull(
    Weibull_Disturbance_Regime(p$max_patch_lifetime)$mean_interval(), 2)
  hand <- scenario(hand, events = events(
    transition("stand-replacing", weibull)))
  set.seed(1)
  by_hand <- run(landscape(hand, n = 2, dispersal = dispersal), until = 10)
  expect_identical(res$history, by_hand$history)
  expect_identical(res$offspring_production, by_hand$offspring_production)

  ## Without dispersal or transitions each patch runs whole, under
  ## plant's own weighting.
  whole <- run(landscape(scenario(p), n = 2))
  expect_identical(whole$patches[[1]]$offspring_production,
                   run(scenario(p))$offspring_production)
  expect_error(run(landscape(scenario(fitness_window(p, 1, 4)), n = 2,
                             dispersal = dispersal), until = 10),
               "must be \"none\"")
})

test_that("census = \"entries\" keeps every entry and leaves the run as it was", {
  land <- landscape(disturbed_scenario(), n = 2, dispersal = prescribed_arrivals())
  set.seed(11)
  at_census_times <- run(land, as = finite_patches(census_interval = 5), until = 10)
  set.seed(11)
  at_entries <- run(land, as = finite_patches(census_interval = 5,
                                                      census = "entries"),
                    until = 10)
  a <- tidy(at_census_times)
  b <- tidy(at_entries)
  expect_identical(a$offspring, b$offspring)
  expect_identical(a$events, b$events)
  expect_gt(nrow(b$census), nrow(a$census))
  ## Every census-time row is among the entries, with the same values.
  key <- function(x) paste(x$patch, x$time, x$age, x$metric, x$species, x$value)
  expect_true(all(key(a$census) %in% key(b$census)))
  expect_error(finite_patches(census = "steps"), "should be one of")
})

test_that("state classes are read off the paths the patches took", {
  sc <- disturbed_scenario(rate = 0.3)
  sc$control$node_density_coordinate <- "birth_date"
  set.seed(24)
  res <- run(landscape(sc, n = 3, dispersal = prescribed_arrivals()),
             as = finite_patches(census_interval = 5, census = "entries"),
             until = 20)
  expect_gt(nrow(res$history$transitions), 0)
  by_leaf <- function(census) {
    cut(census$leaf_area, c(-Inf, 0.5, 2, Inf),
        labels = c("open", "building", "closed"))
  }

  ## By hand: each row's class holds to the patch's next row, over (10, 20].
  td <- tidy(res)$census
  cw <- reshape(td[is.na(td$species), c("patch", "time", "age", "metric", "value")],
                idvar = c("patch", "time", "age"), timevar = "metric",
                direction = "wide")
  names(cw) <- sub("^value\\.", "", names(cw))
  cw <- cw[order(cw$patch, cw$time, -cw$age), ]
  cw$dt <- ave(cw$time, cw$patch, FUN = function(t) c(diff(t), 0))
  cw$class <- as.character(by_leaf(cw))
  win <- cw$time >= 10 & cw$time < 20
  by_hand <- tapply(cw$dt[win], cw$class[win], sum) / sum(cw$dt[win])
  by_hand <- by_hand[by_hand > 0]

  shares <- landscape_class_shares(res, by_leaf)
  expect_named(shares, c("class", "share"))
  expect_equal(shares$share, as.numeric(by_hand[shares$class]),
               tolerance = 1e-12)
  ## The two intervals of the window, which average to it.
  by_time <- landscape_class_shares(res, by_leaf, by_time = TRUE)
  expect_named(by_time, c("time", "class", "share"))
  expect_setequal(by_time$time, c(15, 20))
  expect_equal(as.numeric(tapply(by_time$share, by_time$time, sum)), c(1, 1))
  expect_equal(as.numeric(tapply(by_time$share, by_time$class, mean)[shares$class]),
               shares$share, tolerance = 1e-12)

  ## Spells: runs of a class along a trajectory, completed, begun in the window.
  cw$new <- ave(cw$age, cw$patch, FUN = function(a) c(TRUE, diff(a) < 0))
  spell <- cumsum(cw$new == 1 | c(TRUE, cw$class[-1] != cw$class[-nrow(cw)]))
  sp <- data.frame(patch = tapply(cw$patch, spell, `[`, 1),
                   class = tapply(cw$class, spell, `[`, 1),
                   start = tapply(cw$time, spell, min),
                   duration = tapply(cw$dt, spell, sum))
  sp <- sp[duplicated(sp$patch, fromLast = TRUE) & sp$start >= 5 &
             sp$duration > 0, ]
  spells <- landscape_class_residence_times(res, by_leaf, window = c(5, 20))
  expect_named(spells, c("class", "duration", "weight"))
  ## Each spell weighs a third of the landscape over the window's 15 years.
  counted <- rep(spells$duration, round(spells$weight * 15 * 3))
  expect_equal(sort(counted), sort(as.numeric(sp$duration)))
  expect_equal(spells$weight, round(spells$weight * 45) / 45, tolerance = 1e-12)

  ## The chain the paths estimate: a generator, its rates by kind.
  for (k in c(1, 2)) {
    chain <- landscape_class_chain(res, by_leaf, stages = k)
    expect_s3_class(chain, "plant_landscape_class_chain")
    expect_equal(unname(rowSums(chain$rates)), rep(0, length(chain$classes)),
                 tolerance = 1e-12)
    expect_equal(sum(chain$shares$share), 1, tolerance = 1e-12)
    expect_true(all(tidy(chain)$kind %in% c("development", "transition")))
    expect_true(all(tidy(chain)$rate > 0))
  }
  expect_true(any(grepl(":2$", landscape_class_chain(res, by_leaf, stages = 2)$classes)))

  ## At census times only, each row's class holds over the interval after it.
  set.seed(24)
  coarse <- run(landscape(sc, n = 3, dispersal = prescribed_arrivals()),
                as = finite_patches(census_interval = 1), until = 20)
  expect_equal(sum(landscape_class_shares(coarse, by_leaf)$share), 1)

  expect_error(landscape_class_shares(res, by_leaf, window = c(10, 30)),
               "within the run")
  expect_error(landscape_class_residence_times(res, by_leaf, window = 10), "two times")
  expect_error(landscape_class_shares(run(landscape(scenario(sc$p))), by_leaf),
               "declared_graph\\(\\) or finite_patches\\(\\)")
})

test_that("a trajectory run again from its recipe is the residents' run", {
  sc <- landscape_scenario(landscape_parameters(20), stand_replacing(0.1),
                           partial(0.3, fraction = 0.9),
                           coordinate = "birth_date")
  set.seed(5)
  res <- run(landscape(sc, n = 2, dispersal = prescribed_arrivals()),
             as = finite_patches(census_interval = 6, census = "entries"),
             until = 12)
  census <- plant:::census_wide(res$history$census)
  for (patch in names(res$patches)) {
    lpr <- attr(res, "finite_patches")$patch_runners[[patch]]
    ## A trajectory starts at 0 or where the transition before it occurred,
    ## and ends where the next one does, or at the run's end.
    log <- plant:::patch_transitions(lpr)
    t0s <- c(0, log$time)
    ends <- c(log$time, res$time)
    metrics <- lpr$cpp$metrics
    expect_gt(length(t0s), 1)
    for (k in seq_along(t0s)) {
      t0 <- t0s[[k]]
      end <- ends[[k]]
      if (!(end > t0)) next
      runner <- lpr$cpp$replay(k, end)
      row <- census[census$patch == patch & census$time == end &
                      census$age == end - t0, ]
      expect_identical(unname(c(runner$patch$height_max,
                                stand_census(runner)[metrics])),
                       unname(unlist(row[1, c("height_max", metrics)])))
    }
  }
})

test_that("invaders follow the residents' run and leave it as it was", {
  sc <- disturbed_scenario(lifetime = 20, rate = 0.1)
  sc$control$node_density_coordinate <- "birth_date"
  land <- landscape(sc, n = 2, dispersal = prescribed_arrivals())
  settings <- finite_patches(census_interval = 4)
  set.seed(7)
  res <- run(land, as = settings, until = 20)
  expect_gt(nrow(res$history$transitions), 0)
  kept <- serialize(res[setdiff(names(res), "patches")], NULL)
  p <- add_mutant(sc$p, trait_matrix(c(0.0825, 0.12), "lma"),
                  birth_rate = c(2, 2))
  inv <- run_mutant(res, p)
  expect_identical(serialize(res[setdiff(names(res), "patches")], NULL), kept)

  expect_s3_class(inv, "plant_landscape_run")
  expect_identical(inv$mutants$strategies, p$strategies)
  expect_output(print(inv), "invaded")
  ## The residents' environment, the invaders' seed.
  expect_identical(inv$history$census, res$history$census)
  expect_identical(inv$history$transitions, res$history$transitions)
  expect_named(inv$history$offspring, names(res$history$offspring))
  expect_identical(nrow(inv$history$offspring),
                   2L * nrow(res$history$offspring))
  expect_equal(inv$history$offspring$arriving,
               rep(2, nrow(inv$history$offspring)))
  expect_equal(inv$birth_rate, c(2, 2))
  expect_named(tidy(inv), names(finite_columns))
  expect_equal(unique(tidy(inv)$landscape$birth_rate), 2)
  ## An invader with the residents' traits has their ratio of seed produced to
  ## seed arriving, read in the field they made.
  ratio <- inv$net_reproduction_ratios / res$net_reproduction_ratios
  expect_lt(abs(ratio[[1]] - 1), 1e-12)
  expect_gt(abs(ratio[[2]] - 1), 1e-3)
  expect_s3_class(inv$patches[[1]], "plant_run")
  expect_identical(inv$patches[[1]]$time, 20)
  ## An invader's ratio does not depend on the seed rain it is run at.
  denser <- run_mutant(res, add_mutant(sc$p, trait_matrix(c(0.0825, 0.12),
                                                          "lma"),
                                       birth_rate = c(6, 6)))
  expect_equal(denser$net_reproduction_ratios, inv$net_reproduction_ratios,
               tolerance = 1e-12)

  ## The residents' run continues, and invaders run in the continued run,
  ## whose reset at t = 20 falls on a census time; the invaders' result does
  ## not continue.
  expect_error(run(inv, until = 24), "invaders' result")
  longer <- run(res, until = 24)
  expect_identical(longer$time, 24)
  inv <- run_mutant(longer, p)
  ratio <- inv$net_reproduction_ratios / longer$net_reproduction_ratios
  expect_lt(abs(ratio[[1]] - 1), 1e-12)

  expect_error(run_mutant(res, p, constant = TRUE), "`constant`")
  expect_error(run_mutant(inv, p), "residents' run")
  expect_error(run_mutant(res, testing_parameters("K93")), "residents' model")
  expect_error(run_mutant(res, add_mutant(sc$p, trait_matrix(0.0825, "lma"),
                                          birth_rate = list(list(
                                            x = c(0, 20), y = c(1, 2))))),
               "seed rain is its birth rate")
  read_back <- unserialize(serialize(longer, NULL))
  expect_error(run_mutant(read_back, p), "runners are gone")
  per_species <- offspring_dispersal(dispersed = c(1, 1),
                                     arrivals = "prescribed")
  two <- sc
  two$p <- add_strategies(sc$p, trait_matrix(0.1, "lma"), birth_rate = 20)
  set.seed(7)
  expect_error(run_mutant(run(landscape(two, n = 2, dispersal = per_species),
                              as = settings, until = 4), p),
               "values per species")
})

test_that("invaders cross a disturbance that does not reset with the residents", {
  sc <- landscape_scenario(landscape_parameters(20), stand_replacing(0.05),
                           partial(0.4, fraction = 0.9),
                           coordinate = "birth_date")
  set.seed(31)
  res <- run(landscape(sc, n = 2, dispersal = prescribed_arrivals()),
             as = finite_patches(census_interval = 4), until = 16)
  expect_true("harvest" %in% res$history$transitions$outcome)
  inv <- run_mutant(res, add_mutant(sc$p, trait_matrix(c(0.0825, 0.07), "lma"),
                                    birth_rate = c(1, 1)))
  ratio <- inv$net_reproduction_ratios / res$net_reproduction_ratios
  expect_lt(abs(ratio[[1]] - 1), 1e-12)
  expect_gt(abs(ratio[[2]] - 1), 1e-3)
})

test_that("invaders take no offspring a reset brings in, in both solvers", {
  ## A reset brings the second resident's offspring in and none of the
  ## first's, so an invader with the first's traits, given none either, has
  ## its ratio. An invader with the second's traits runs beside it, so that
  ## an invader handed a resident's reset offspring would move the first's.
  p <- landscape_parameters(20, birth_rate = 1, every = 0.25)
  p <- add_strategies(p, trait_matrix(0.1, "lma"), birth_rate = 1)
  sc <- scenario(p, control = control(node_density_coordinate = "birth_date"),
                 events = events(
                   transition("arrival", 0.2, patch_reset(offspring = c(0, 2))),
                   stand_replacing(0.1)))
  land <- landscape(sc, dispersal = prescribed_arrivals())
  first <- add_mutant(p, trait_matrix(c(0.0825, 0.1), "lma"),
                      birth_rate = c(1, 1))
  graph <- run(land, as = trajectory_graph(n_fork_ages = 2, max_depth = 2,
                                           prune = 0))
  invaded <- run_mutant(graph, first)
  expect_true(all(is.finite(invaded$net_reproduction_ratios)))
  expect_lt(abs(invaded$net_reproduction_ratios[[1]] /
                  graph$net_reproduction_ratios[[1]] - 1), 1e-4)
  set.seed(8)
  patches <- run(landscape(sc, n = 2, dispersal = land$dispersal),
                 as = finite_patches(census_interval = 1), until = 40)
  expect_true("arrival" %in% patches$history$transitions$transition)
  invaded <- run_mutant(patches, first)
  expect_true(all(is.finite(invaded$net_reproduction_ratios)))
  expect_lt(abs(invaded$net_reproduction_ratios[[1]] /
                  patches$net_reproduction_ratios[[1]] - 1), 1e-12)
})

test_that("invaders are refused where offspring are held in the patch", {
  sc <- disturbed_scenario(lifetime = 20, rate = 0.15)
  held <- offspring_dispersal(dispersed = 0.4, store_lifetime = 8,
                              arrivals = "prescribed")
  set.seed(12)
  res <- run(landscape(sc, n = 2, dispersal = held),
             as = finite_patches(census_interval = 4), until = 8)
  p <- add_mutant(sc$p, trait_matrix(0.0825, "lma"), birth_rate = 2)
  expect_error(run_mutant(res, p), "held in the patch.*not built")
})
