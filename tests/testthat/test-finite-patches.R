# Finite patches, uncoupled: each patch on the patch engine through its own
# history of transitions, under a prescribed seed rain.

finite_columns <- list(
  census    = c("patch", "time", "age", "metric", "species", "value"),
  events    = c("patch", "time", "age", "transition", "outcome", "trajectory",
                "source"),
  seed      = c("time", "patch", "species", "arriving", "produced", "store"),
  landscape = c("time", "species", "seed_rain", "offspring_production"),
  patches   = c("patch", "area", "row", "col"),
  cost      = c("solver", "elapsed", "patch_years", "restarts"))

test_that("uncoupled finite patches give a landscape run with its history", {
  set.seed(427)
  settings <- plant:::finite_patches(interval = 1)
  land <- landscape(disturbed_scenario(), n = 3, seed = prescribed_seed())
  res <- run(land, as = settings, until = 10)
  expect_s3_class(res, "plant_landscape_run")
  expect_named(res, c("landscape", "patches", "transfers",
                      "offspring_production", "net_reproduction_ratios",
                      "mutants", "method", "time", "complete", "seed_rain",
                      "history", "settings", "cost"))
  expect_identical(res$landscape, land)
  expect_identical(res$settings, settings)
  expect_identical(res$time, 10)
  expect_null(res$mutants)
  expect_identical(nrow(res$transfers), 0L)
  expect_output(print(res), "3 patch\\(es\\) as finite patches, at t = 10")

  ## Each patch's current trajectory, as a plant_run of a copy of its runner.
  state <- attr(res, "finite_patches")
  for (patch in names(land$patches)) {
    expect_s3_class(res$patches[[patch]], "plant_run")
    expect_identical(res$patches[[patch]]$time, 10)
    expect_identical(res$patches[[patch]]$solver$time,
                     state$engines[[patch]]$engine$time)
    expect_identical(res$patches[[patch]]$solver$patch$ode_state,
                     state$engines[[patch]]$engine$patch$ode_state)
  }

  ## The history: the census at every exchange time, every transition, and
  ## the seed of every interval.
  history <- res$history
  expect_named(history, c("census", "transitions", "seed"))
  ## FF16's census: height_max and three metrics, then seven per species.
  expect_identical(nrow(history$census), 3L * 11L * 11L)
  expect_setequal(unique(history$census$time), 0:10)
  log <- do.call(rbind, lapply(names(land$patches), function(patch) {
    plant:::patch_transitions(state$engines[[patch]])
  }))
  expect_identical(history$transitions$time, log$time)
  expect_identical(history$transitions$transition, log$transition)
  expect_identical(history$transitions$patch,
                   rep(names(land$patches), vapply(state$engines, function(pe) {
                     nrow(plant:::patch_transitions(pe))
                   }, integer(1))))
  expect_gt(nrow(log), 0)
  seed <- history$seed
  expect_identical(nrow(seed), 3L * 10L)
  expect_equal(seed$arriving, rep(20, nrow(seed)), tolerance = 1e-12)
  expect_identical(seed$store, rep(0, nrow(seed)))

  ## The landscape's values over the window, the second half of the run.
  in_window <- seed$time > 5
  expect_equal(res$offspring_production,
               mean(seed$produced[in_window]), tolerance = 1e-12)
  expect_identical(res$seed_rain, 20)
  expect_equal(res$net_reproduction_ratios, res$offspring_production / 20,
               tolerance = 1e-12)
  expect_identical(res$cost$patch_years, 30)
  expect_identical(res$cost$restarts, nrow(log))
  expect_gte(res$cost$elapsed, 0)
})

test_that("tidy() of finite patches gives its tables", {
  set.seed(910)
  cells <- matrix(c("a", "b", "c", "d"), 2, 2)
  res <- run(landscape(disturbed_scenario(), layout = cells,
                       seed = prescribed_seed()),
             as = plant:::finite_patches(interval = 2, window = c(4, 10)),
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
  ## Pivoted wide, a patch's rows are the engine's census at those times.
  a <- census[census$patch == "a" & census$time == 10, ]
  engine <- attr(res, "finite_patches")$engines$a
  last <- plant:::patch_census(engine)
  last <- last[last$time == 10, ][1, ]
  expect_equal(a$value[a$metric == "leaf_area" & is.na(a$species)],
               last$leaf_area)
  expect_equal(a$value[a$metric == "leaf_area" & a$species %in% "1"],
               last$leaf_area_1)
  expect_equal(a$value[a$metric == "store" & a$species == "1"], last$store_1)

  ## The landscape table: per interval, the patches' rates by area share.
  per <- tapply(td$seed$produced, td$seed$time, mean)
  expect_equal(td$landscape$offspring_production, unname(as.vector(per)),
               tolerance = 1e-12)
  expect_equal(td$landscape$seed_rain, rep(20, 5))
  ## The window (4, 10] holds the intervals ending at 6, 8 and 10.
  expect_equal(res$offspring_production, mean(per[c("6", "8", "10")]),
               tolerance = 1e-12)
  expect_identical(td$events$trajectory,
                   res$history$transitions$trajectory)
})

test_that("a continued run is the run made in one call", {
  land <- landscape(disturbed_scenario(), n = 2, seed = prescribed_seed())
  settings <- plant:::finite_patches(interval = 1)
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
  expect_error(run(continued, until = 9.5), "exchange time")
  expect_error(run(continued, until = 6), "at or past")
  expect_error(run(continued), "give `until`")
  expect_error(run(continued, until = 10, record = "steps"), "`until` alone")
})

test_that("a patch's store fills and is released into it at a reset", {
  set.seed(5)
  seed <- plant:::seed_coupling(dispersed = 0.5, closed = FALSE)
  res <- run(landscape(disturbed_scenario(rate = 0.3), n = 2, seed = seed),
             as = plant:::finite_patches(interval = 1), until = 10)
  seed_table <- res$history$seed
  expect_gt(max(seed_table$store), 0)
  ## Each patch's account closes: what arrived over the run is the dispersed
  ## rain plus every release, and a release is the store a reset emptied.
  resets <- res$history$transitions
  expect_gt(nrow(resets), 0)
  for (patch in c("1", "2")) {
    rows <- seed_table[seed_table$patch == patch, ]
    released <- sum(rows$arriving - 20)
    engine <- attr(res, "finite_patches")$engines[[patch]]
    expect_equal(released + 20 * 10,
                 plant:::patch_seed_account(engine)$arrived, tolerance = 1e-12)
    expect_gte(released, 0)
  }
  expect_identical(res$seed_rain, 20)
})

test_that("a seeder with no seed rain has a ratio where seed is brought in", {
  ## A kind of arrival by which nothing arrived is left out of the ratio,
  ## which is missing only where nothing arrived at all: in both solvers.
  graph <- function(arrival) {
    run(arrival_landscape(0.5, arrival), as = plant:::trajectory_graph(
      firing_ages = 2, max_depth = 2, prune = 0))$net_reproduction_ratios
  }
  patches <- function(arrival, dispersed = 0.5) {
    set.seed(3)
    run(arrival_landscape(dispersed, arrival, n = 2),
        as = plant:::finite_patches(interval = 1),
        until = 40)$net_reproduction_ratios
  }
  expect_true(is.finite(graph(0.2)))
  expect_identical(graph(0), NA_real_)
  expect_true(is.finite(patches(0.2)))
  expect_identical(patches(0), NA_real_)
  ## The ledger counts the seed brought in, and what it gave, with the rain:
  ## holding a vanishing share, the ratio meets the one with every seed
  ## dispersed, which the patches' seed accounts give.
  expect_lt(abs(patches(0.2, 1 - 1e-6) / patches(0.2, 1) - 1), 1e-4)
})

test_that("a kind of arrival is left out of the ratio only where no seed comes", {
  ## Two patches each receiving half of every patch's dispersed seed, the
  ## first receiving nothing over the window: seed comes into it, so its
  ## ratio per seed, and the landscape's, is missing.
  lands <- matrix(0.5, 2, 2)
  expect_identical(arrival_ratio(lands %*% diag(c(0, 4)), NULL, c(0, 1)),
                   NA_real_)
  ## A seeder dispersing none of its seed: no seed comes into the rain, by
  ## which none arrived, so the ratio is the releases' alone, and is found
  ## for the seeder brought in.
  expect_equal(arrival_ratio(matrix(0, 1, 2), matrix(c(0, 3), 1, 2), c(0, 2)),
               1.5)
  set.seed(3)
  res <- run(arrival_landscape(0, n = 2), as = plant:::finite_patches(
    interval = 1), until = 40)
  expect_true(is.finite(res$net_reproduction_ratios))
})

test_that("seed brought in arrives only while its trajectory runs", {
  ## The next transition starts a trajectory with its own release alone, so
  ## the rest of a release still arriving never arrives. With a release
  ## period long beside the time to the next disturbance, the ledger's ratio,
  ## holding a vanishing share, meets the one the patches' seed accounts
  ## give with every seed dispersed.
  patches <- function(dispersed) {
    set.seed(3)
    run(arrival_landscape(dispersed, n = 2, release_period = 2),
        as = plant:::finite_patches(interval = 1),
        until = 40)$net_reproduction_ratios
  }
  expect_lt(abs(patches(1 - 1e-6) / patches(1) - 1), 1e-4)
})

test_that("a reset releasing a store and bringing seed in splits the release", {
  ## An arrival on a stand holding a store releases the store and brings seed
  ## in, each part of the release. The ledger's parts are the reset's seed
  ## and the store the patch held, as the ledger's split of it by arrival
  ## reads it; over the part of its release period each trajectory ran, the
  ## two are what the patch's seed account received beyond the rain.
  p <- landscape_parameters(40, birth_rate = 1, every = 0.25)
  arrival <- plant:::transition("arrival", plant:::hazard_state(
    function(s) 1 * (s$store_1 > 0.01), 1), plant:::reset(seed = 0.05))
  set.seed(4)
  res <- run(landscape(scenario(p, events = events(arrival)), n = 2,
                       seed = plant:::seed_coupling(dispersed = 0.5,
                                                    store_lifetime = 10,
                                                    closed = FALSE)),
             as = plant:::finite_patches(interval = 1), until = 80)
  expect_true(is.finite(res$net_reproduction_ratios))
  shares <- numeric(0)
  for (pe in attr(res, "finite_patches")$engines) {
    sp <- plant:::ledger_now(pe)$species[[1]]
    r <- pe$engine$recipes
    stored <- brought <- numeric(length(r$t0))
    for (e in sp$events) {
      expect_equal(sum(e$owed), e$amount, tolerance = 1e-8)
      stored[[as.integer(e$id)]] <- e$amount
    }
    for (b in sp$brought) {
      k <- as.integer(b$id)
      expect_identical(b$amount, 0.05)
      expect_equal(b$share, 0.05 / (0.05 + stored[[k]]))
      brought[[k]] <- b$amount
      shares <- c(shares, b$share)
    }
    end <- ifelse(is.na(r$end), 80, pmin(r$end, 80))
    expect_equal(80 + sum((stored + brought) *
                            plant:::release_arrived(end, r$t0, 0.1)),
                 plant:::patch_seed_account(pe)$arrived, tolerance = 1e-8)
  }
  expect_true(any(shares > 0 & shares < 1))
})

test_that("invaders take no seed a reset brings in, in both solvers", {
  ## A reset brings the second resident's seed in and none of the first's, so
  ## an invader with the first's traits, given none either, has its ratio.
  p <- landscape_parameters(20, birth_rate = 1, every = 0.25)
  p <- add_strategies(p, trait_matrix(0.1, "lma"), birth_rate = 1)
  sc <- scenario(p, control = control(node_density_coordinate = "birth_date"),
                 events = events(plant:::transition(
                   "arrival", 0.2, plant:::reset(seed = c(0, 2))),
                   stand_replacing(0.1)))
  land <- landscape(sc, seed = plant:::seed_coupling(
    dispersed = 0.5, store_lifetime = 10, closed = FALSE))
  first <- add_mutant(p, trait_matrix(0.0825, "lma"), birth_rate = 1)
  graph <- run(land, as = plant:::trajectory_graph(firing_ages = 2,
                                                   max_depth = 2, prune = 0))
  invaded <- run_mutant(graph, first)
  expect_true(is.finite(invaded$net_reproduction_ratios))
  expect_lt(abs(invaded$net_reproduction_ratios /
                  graph$net_reproduction_ratios[[1]] - 1), 1e-4)
  set.seed(8)
  patches <- run(landscape(sc, n = 2, seed = land$seed),
                 as = plant:::finite_patches(interval = 1), until = 40)
  expect_true("arrival" %in% patches$history$transitions$transition)
  invaded <- run_mutant(patches, first)
  expect_true(is.finite(invaded$net_reproduction_ratios))
  expect_lt(abs(invaded$net_reproduction_ratios /
                  patches$net_reproduction_ratios[[1]] - 1), 1e-9)
})

test_that("finite patches run K93, whose census is the generic one", {
  set.seed(93)
  res <- run(landscape(disturbed_scenario(model = "K93"), n = 2,
                       seed = prescribed_seed()),
             as = plant:::finite_patches(interval = 2), until = 6)
  expect_setequal(unique(res$history$census$metric),
                  c("height_max", "density", "offspring", "store"))
  expect_identical(unique(res$history$census$metric[is.na(res$history$census$species)]),
                   "height_max")
})

test_that("finite patches refuse what they do not take, by name", {
  sc <- disturbed_scenario()
  ## A closed seed rain, which a landscape given no seed coupling has, couples
  ## the patches; they are refused, and the lockstep run is on the branch
  ## landscape-910-parked-coupled.
  expect_error(run(landscape(sc, n = 2), until = 1),
               "independent.*closed = FALSE.*landscape-910-parked-coupled")
  expect_error(run(landscape(sc, n = 2, seed = plant:::seed_coupling(dispersed = 0.5)),
                   until = 1), "independent")
  cells <- matrix(c("a", "b"), 1, 2)
  expect_error(run(landscape(sc, layout = cells,
                             lattice_flows(cells, "resource",
                                           elevation = matrix(c(1, 0), 1, 2)),
                             seed = prescribed_seed())),
               "no resource flows")
  land <- landscape(sc, n = 2, seed = prescribed_seed())
  expect_error(run(land, as = plant:::finite_patches(patch_threads = 2),
                   until = 2), "patch_threads")
  expect_error(run(land, refine_schedule = TRUE, until = 2), "refine")
  expect_error(run(land, record = "states", until = 2), "states")
  expect_error(run(land, until = 1.3), "exchange time")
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
  seed <- plant:::seed_coupling(closed = FALSE)
  set.seed(1)
  res <- run(landscape(scenario(p), n = 2, seed = seed), until = 10)
  expect_identical(res$landscape$patches[[1]]$p$fitness_weighting, "none")
  expect_gt(nrow(res$history$transitions), 0L)
  expect_true(all(res$history$transitions$transition == "stand-replacing"))

  ## The transition a user would write for that regime.
  hand <- p
  hand$fitness_weighting <- "none"
  weibull <- plant:::hazard_weibull(
    Weibull_Disturbance_Regime(p$max_patch_lifetime)$mean_interval(), 2)
  hand <- scenario(hand, events = events(
    plant:::transition("stand-replacing", weibull)))
  set.seed(1)
  by_hand <- run(landscape(hand, n = 2, seed = seed), until = 10)
  expect_identical(res$history, by_hand$history)
  expect_identical(res$offspring_production, by_hand$offspring_production)

  ## Without seed coupling or transitions each patch runs whole, under
  ## plant's own weighting.
  whole <- run(landscape(scenario(p), n = 2))
  expect_identical(whole$patches[[1]]$offspring_production,
                   run(scenario(p))$offspring_production)
  expect_error(run(landscape(scenario(fitness_window(p, 1, 4)), n = 2,
                             seed = seed), until = 10),
               "must be \"none\"")
})

test_that("census = \"entries\" keeps every entry and leaves the run as it was", {
  land <- landscape(disturbed_scenario(), n = 2, seed = prescribed_seed())
  set.seed(11)
  at_exchanges <- run(land, as = plant:::finite_patches(interval = 5), until = 10)
  set.seed(11)
  at_entries <- run(land, as = plant:::finite_patches(interval = 5,
                                                      census = "entries"),
                    until = 10)
  a <- tidy(at_exchanges)
  b <- tidy(at_entries)
  expect_identical(a$seed, b$seed)
  expect_identical(a$events, b$events)
  expect_gt(nrow(b$census), nrow(a$census))
  ## Every exchange-time row is among the entries, with the same values.
  key <- function(x) paste(x$patch, x$time, x$age, x$metric, x$species, x$value)
  expect_true(all(key(a$census) %in% key(b$census)))
  expect_error(plant:::finite_patches(census = "steps"), "should be one of")
})

test_that("state classes are read off the paths the patches took", {
  sc <- disturbed_scenario(rate = 0.3)
  sc$control$node_density_coordinate <- "birth_date"
  set.seed(24)
  res <- run(landscape(sc, n = 3, seed = prescribed_seed()),
             as = plant:::finite_patches(interval = 5, census = "entries"),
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

  shares <- plant:::class_shares(res, by_leaf)
  expect_named(shares, c("class", "share"))
  expect_equal(shares$share, as.numeric(by_hand[shares$class]),
               tolerance = 1e-12)
  ## The two intervals of the window, which average to it.
  by_time <- plant:::class_shares(res, by_leaf, by_time = TRUE)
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
  spells <- plant:::residence_times(res, by_leaf, window = c(5, 20))
  expect_named(spells, c("class", "duration", "weight"))
  ## Each spell weighs a third of the landscape over the window's 15 years.
  counted <- rep(spells$duration, round(spells$weight * 15 * 3))
  expect_equal(sort(counted), sort(as.numeric(sp$duration)))
  expect_equal(spells$weight, round(spells$weight * 45) / 45, tolerance = 1e-12)

  ## The chain the paths estimate: a generator, its rates by kind.
  for (k in c(1, 2)) {
    chain <- plant:::lump(res, by_leaf, stages = k)
    expect_s3_class(chain, "plant_lumped_chain")
    expect_equal(unname(rowSums(chain$rates)), rep(0, length(chain$classes)),
                 tolerance = 1e-12)
    expect_equal(sum(chain$shares$share), 1, tolerance = 1e-12)
    expect_true(all(tidy(chain)$kind %in% c("development", "transition")))
    expect_true(all(tidy(chain)$rate > 0))
  }
  expect_true(any(grepl(":2$", plant:::lump(res, by_leaf, stages = 2)$classes)))

  ## At exchange times only, each row's class holds over the interval after it.
  set.seed(24)
  coarse <- run(landscape(sc, n = 3, seed = prescribed_seed()),
                as = plant:::finite_patches(interval = 1), until = 20)
  expect_equal(sum(plant:::class_shares(coarse, by_leaf)$share), 1)

  expect_error(plant:::class_shares(res, by_leaf, window = c(10, 30)),
               "within the run")
  expect_error(plant:::residence_times(res, by_leaf, window = 10), "two times")
  expect_error(plant:::class_shares(run(landscape(scenario(sc$p))), by_leaf),
               "finite-patches result")
})

test_that("invaders ride the residents' run and leave it as it was", {
  sc <- disturbed_scenario(lifetime = 20, rate = 0.1)
  sc$control$node_density_coordinate <- "birth_date"
  land <- landscape(sc, n = 2, seed = prescribed_seed())
  settings <- plant:::finite_patches(interval = 4)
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
  expect_named(inv$history$seed, names(res$history$seed))
  expect_identical(nrow(inv$history$seed), 2L * nrow(res$history$seed))
  expect_equal(inv$history$seed$arriving, rep(2, nrow(inv$history$seed)))
  expect_equal(inv$seed_rain, c(2, 2))
  expect_named(tidy(inv), names(finite_columns))
  ## An invader with the residents' traits has their ratio of seed produced to
  ## seed arriving, read in the field they made.
  ratio <- inv$net_reproduction_ratios / res$net_reproduction_ratios
  expect_lt(abs(ratio[[1]] - 1), 1e-9)
  expect_gt(abs(ratio[[2]] - 1), 1e-3)
  expect_s3_class(inv$patches[[1]], "plant_run")
  expect_identical(inv$patches[[1]]$time, 20)

  ## Each trajectory is run again from what it started from, which a result
  ## read back from disk keeps.
  saved <- tempfile(fileext = ".rds")
  saveRDS(res, saved)
  expect_identical(run_mutant(readRDS(saved), p)$net_reproduction_ratios,
                   inv$net_reproduction_ratios)
  unlink(saved)

  ## The residents' run continues; the invaders' result does not.
  expect_error(run(inv, until = 24), "invaders' result")
  expect_identical(run(res, until = 24)$time, 24)

  expect_error(run_mutant(res, p, constant = TRUE), "`constant`")
  expect_error(run_mutant(inv, p), "residents' run")
  expect_error(run_mutant(res, testing_parameters("K93")), "residents' model")
  per_species <- plant:::seed_coupling(dispersed = c(0.5, 0.5), closed = FALSE)
  two <- sc
  two$p <- add_strategies(sc$p, trait_matrix(0.1, "lma"), birth_rate = 20)
  set.seed(7)
  expect_error(run_mutant(run(landscape(two, n = 2, seed = per_species),
                              as = settings, until = 4), p),
               "values per species")
})

test_that("invaders cross a disturbance that does not reset with the residents", {
  sc <- landscape_scenario(landscape_parameters(20), stand_replacing(0.05),
                           partial(0.4, fraction = 0.9),
                           coordinate = "birth_date")
  set.seed(31)
  res <- run(landscape(sc, n = 2, seed = prescribed_seed()),
             as = plant:::finite_patches(interval = 4), until = 16)
  expect_true("harvest" %in% res$history$transitions$outcome)
  inv <- run_mutant(res, add_mutant(sc$p, trait_matrix(c(0.0825, 0.07), "lma"),
                                    birth_rate = c(1, 1)))
  ratio <- inv$net_reproduction_ratios / res$net_reproduction_ratios
  expect_lt(abs(ratio[[1]] - 1), 1e-9)
  expect_gt(abs(ratio[[2]] - 1), 1e-3)
})

test_that("invaders keep seed in the patch as the residents do", {
  sc <- disturbed_scenario(lifetime = 20, rate = 0.15)
  sc$control$node_density_coordinate <- "birth_date"
  seed <- plant:::seed_coupling(dispersed = 0.4, store_lifetime = 8,
                                closed = FALSE)
  set.seed(12)
  res <- run(landscape(sc, n = 2, seed = seed),
             as = plant:::finite_patches(interval = 4), until = 24)
  expect_gt(max(res$history$seed$store), 0)
  traits <- trait_matrix(c(0.0825, 0.07), "lma")
  inv <- run_mutant(res, add_mutant(sc$p, traits, birth_rate = c(2, 2)))
  own <- inv$history$seed[inv$history$seed$species == "1", ]
  ## At a tenth of the residents' seed rain, the residents' own traits keep a
  ## tenth of their store, released at the same resets.
  expect_equal(own$store, res$history$seed$store / 10, tolerance = 1e-9)
  expect_equal(own$arriving, res$history$seed$arriving / 10, tolerance = 1e-9)
  ratio <- inv$net_reproduction_ratios / res$net_reproduction_ratios
  expect_lt(abs(ratio[[1]] - 1), 1e-9)
  expect_gt(abs(ratio[[2]] - 1), 1e-3)
  ## An invader's ratio does not depend on the seed rain it is run at.
  denser <- run_mutant(res, add_mutant(sc$p, traits, birth_rate = c(6, 6)))
  expect_equal(denser$net_reproduction_ratios, inv$net_reproduction_ratios,
               tolerance = 1e-9)
})

test_that("a trajectory run again from its recipe is the residents' run", {
  sc <- landscape_scenario(landscape_parameters(20), stand_replacing(0.1),
                           partial(0.3, fraction = 0.9),
                           coordinate = "birth_date")
  set.seed(5)
  res <- run(landscape(sc, n = 2, seed = prescribed_seed()),
             as = plant:::finite_patches(interval = 6, census = "entries"),
             until = 12)
  census <- plant:::census_wide(res$history$census)
  for (patch in names(res$patches)) {
    pe <- attr(res, "finite_patches")$engines[[patch]]
    recipes <- pe$engine$recipes
    metrics <- pe$engine$metrics
    expect_gt(length(recipes$t0), 1)
    for (k in seq_along(recipes$t0)) {
      t0 <- recipes$t0[[k]]
      end <- if (is.na(recipes$end[[k]])) res$time else recipes$end[[k]]
      if (!(end > t0)) next
      runner <- pe$engine$replay(k, end)
      row <- census[census$patch == patch & census$time == end &
                      census$age == end - t0, ]
      expect_identical(unname(c(runner$patch$height_max,
                                stand_census(runner)[metrics])),
                       unname(unlist(row[1, c("height_max", metrics)])))
    }
  }
})
