# Finite patches, coupled: the lockstep loop, with seed exchanged between the
# patches every interval and transitions that spread by flows.

# The patches carry their cohorts' density on the birth-date coordinate.
coupled_scenario <- function(...) {
  disturbed_scenario(..., coordinate = "birth_date")
}

coupled_history <- function(res) {
  list(census = res$history$census, transitions = res$history$transitions,
       seed = res$history$seed,
       states = lapply(res$patches, function(r) r$solver$patch$ode_state))
}

test_that("a transition flow names the transition that spreads", {
  f <- flow("a", "b", "transition", weight = 0.3, transition = "stand-replacing")
  expect_identical(f$type, "transition")
  expect_identical(f$transition, "stand-replacing")
  expect_identical(f$weight, 0.3)
  expect_error(flow("a", "b", "transition", weight = 0.3), "give `transition`")
  expect_error(flow("a", "a", "transition", transition = "x"), "itself")
  expect_error(flow("a", "b", "transition", weight = 1.5, transition = "x"),
               "probability")
  expect_error(flow("a", "b", "transition", out_of = 2, transition = "x"),
               "out_of")
  expect_error(flow("a", "b", "offspring", transition = "x"),
               "takes no further values")

  sc <- coupled_scenario()
  expect_error(landscape(list(a = sc, b = sc),
                         flow("a", "b", "transition", transition = "partial")),
               "no transition of that name")
  land <- landscape(list(a = sc, b = sc),
                    flow("a", "b", "transition", weight = 0.5,
                         transition = "stand-replacing"))
  expect_identical(nrow(land$flows), 1L)
  expect_error(run(land, as = "graph"), "transition flows")
})

test_that("lattice_flows() writes a transition flow to each neighbour", {
  cells <- matrix(c("a", "b", "c", "d", "e", "f"), 2, 3)
  f <- lattice_flows(cells, "transition", neighbours = 4, weight = 0.3,
                     transition = "stand-replacing")
  ## Each of the 7 pairs of neighbours, both ways.
  expect_identical(nrow(f), 14L)
  expect_true(all(f$weight == 0.3))
  expect_true(all(f$transition == "stand-replacing"))
  expect_error(lattice_flows(cells, "transition", weight = 0.3),
               "needs `transition`")
  expect_error(lattice_flows(cells, "transition", transition = "x"),
               "needs `weight`")
  expect_error(lattice_flows(cells, "transition", weight = 0.3,
                             transition = "x", stay = 0.5), "takes no `stay`")
  expect_error(lattice_flows(cells, "offspring", transition = "x"),
               "takes no `transition`")
  ## On a periodic lattice two cells wide a patch meets its neighbour two
  ## ways: the transition spreads unless it spreads by neither.
  narrow <- matrix(c("a", "b"), 1, 2)
  g <- lattice_flows(narrow, "transition", neighbours = 4,
                     boundary = "periodic", weight = 0.5, transition = "x")
  expect_identical(nrow(g), 2L)
  expect_equal(g$weight, c(0.75, 0.75))
})

test_that("a running patch takes a new seed rain from where it stands", {
  sc <- coupled_scenario(rate = 0, lifetime = 30)
  seed <- plant:::seed_coupling(closed = FALSE, store_lifetime = 3,
                                dispersed = 0.5)
  pe <- plant:::patch_engine(sc, seed = seed, stops = c(1, 2, 20, 21))
  plant:::patch_start(pe, 0)
  plant:::patch_advance(pe, 1)
  before <- plant:::patch_seed_account(pe)
  pe$engine$extend(2, 5, numeric(0))
  plant:::patch_advance(pe, 2)
  edge <- plant:::engine_rain_edge
  appended <- pe$engine$birth_rate_appended[[1]]
  expect_identical(appended$from, 1)
  expect_identical(appended$to, c(1 + edge, 2))
  expect_identical(appended$birth_rate, c(5, 5))
  after <- plant:::patch_seed_account(pe)
  expect_equal(after$arrived - before$arrived, 5, tolerance = 1e-12)
  ## After the last segment's end its rate holds.
  plant:::patch_advance(pe, 20)
  expect_equal(plant:::patch_seed_account(pe)$arrived - before$arrived, 5 * 19,
               tolerance = 1e-12)

  ## A releasing reset at 20, extended at once to 21 under a rain of 4: the
  ## first cohort carries p's rate, and the extension the rain and the
  ## release over its period, so the seed arriving is the rain and the store,
  ## exactly.
  start <- plant:::patch_start_point(pe, plant:::reset(), "release")
  released <- start$release
  expect_gt(released, 1e-3)
  plant:::patch_start(pe, 20, start, seed_rain = 5)
  account <- plant:::patch_seed_account(pe)
  pe$engine$extend(21, 4, 20.05)
  plant:::patch_advance(pe, 21)
  arrived <- plant:::patch_seed_account(pe)$arrived - account$arrived
  expect_equal(arrived, 4 + released, tolerance = 1e-12)
  expect_identical(pe$engine$parameters$strategies[[1]]$birth_rate_y[[1]],
                   5 + released / 0.1)
  rates <- pe$engine$birth_rate_appended[[1]]
  ## The engine's copy of the segments is the runner's.
  segments <- pe$engine$segments
  expect_identical(segments$from, rates$from)
  expect_identical(segments$to, rates$to)
  expect_identical(segments$rate[, 1], rates$birth_rate)
  expect_identical(rates$to, c(20 + edge, 20.05, 20 + 0.1, 21))
  expect_identical(rates$birth_rate, c(rep(4 + released / 0.1, 3), 4))
})

test_that("two coupled patches exchange the seed a hand computation gives", {
  ## Unequal areas and offspring flows that are not symmetric, with half of
  ## each stand's seed dispersed, a store and a pool in the soil; no
  ## transition occurs, so the seed arriving is the rain.
  sc <- coupled_scenario(rate = 0)
  seed <- plant:::seed_coupling(dispersed = 0.5, store_lifetime = 4,
                                bank_lifetime = 2)
  land <- landscape(list(a = sc, b = sc), area = c(1, 3), seed = seed,
                    flow("a", "a", "offspring", weight = 0.25),
                    flow("a", "b", "offspring", weight = 0.75),
                    flow("b", "a", "offspring", weight = 1))
  dt <- 1
  res <- run(land, as = plant:::finite_patches(interval = dt), until = 6)
  expect_s3_class(res, "plant_landscape_run")
  s <- res$history$seed
  a <- s[s$patch == "a", ]
  b <- s[s$patch == "b", ]

  ## The pool in the soil: landing at a constant rate L over an interval from
  ## a pool B, the seed that arrives is L dt + B - B'.
  tau <- 2
  pool <- c(a = 0, b = 0)
  landing <- c(a = 20, b = 20)     # the birth rate, over the first interval
  for (k in seq_len(nrow(a))) {
    after <- landing * tau + (pool - landing * tau) * exp(-dt / tau)
    rain <- (landing * dt + pool - after) / dt
    expect_equal(c(a$arriving[[k]], b$arriving[[k]]), unname(rain),
                 tolerance = 1e-12)
    pool <- after
    ## What lands next: half of each patch's output, by the flows, per unit
    ## of the receiving patch's area.
    out <- 0.5 * c(a = a$produced[[k]] * 1, b = b$produced[[k]] * 3)
    landing <- c(a = 0.25 * out[["a"]] + 1 * out[["b"]],
                 b = 0.75 * out[["a"]] / 3)
  }
  ## The store keeps the other half, losing it at rate 1 / 4: exact for an
  ## output constant over each interval.
  store <- 0
  for (k in seq_len(nrow(a))) {
    store <- store * exp(-dt / 4) +
      0.5 * a$produced[[k]] * dt * (-expm1(-dt / 4)) / (dt / 4)
    expect_equal(a$store[[k]], store, tolerance = 1e-12)
  }
  expect_true(all(a$produced[3:6] > 0))
  ## The landscape's seed rain is the patches' dispersed rain weighted by
  ## area.
  window <- s$time > 3
  expect_equal(res$seed_rain,
               mean(0.25 * a$arriving[a$time > 3] + 0.75 * b$arriving[b$time > 3]))
})

test_that("closed patches in lockstep score 1 at their own seed rain", {
  ## The residents' net reproduction ratio over the window, with every seed
  ## dispersed and with seed held in the patch, where it is over the ways a
  ## seed arrives, in the rain or in a release, and seed kept is not offspring.
  sc <- coupled_scenario(rate = 1 / 15, lifetime = 30)
  for (seed in list(plant:::seed_coupling(),
                    plant:::seed_coupling(dispersed = 0.5, store_lifetime = 5))) {
    set.seed(3)
    res <- run(landscape(sc, n = 4, seed = seed),
               as = plant:::finite_patches(interval = 2), until = 60)
    expect_gt(nrow(res$history$transitions), 4L)
    expect_equal(res$net_reproduction_ratios, 1, tolerance = 1e-3)
  }
  expect_gt(max(res$history$seed$store), 0)
})

test_that("patches given no seed coupling are closed, in lockstep", {
  sc <- coupled_scenario()
  settings <- plant:::finite_patches(interval = 1)
  set.seed(19)
  default <- run(landscape(sc, n = 2), as = settings, until = 4)
  set.seed(19)
  closed <- run(landscape(sc, n = 2, seed = plant:::seed_coupling()),
                as = settings, until = 4)
  expect_false(is.null(attr(default, "finite_patches")$coupled))
  expect_identical(default$landscape, closed$landscape)
  expect_identical(coupled_history(default), coupled_history(closed))
  expect_identical(default$offspring_production, closed$offspring_production)
  ## The birth rate is the seed landing over the first interval only.
  seed <- default$history$seed
  expect_equal(seed$arriving[seed$time == 1], c(20, 20))
  expect_true(all(seed$arriving[seed$time > 1] != 20))
})

test_that("a transition spreads along its flows at the next exchange", {
  ## A chain a -> b -> c that always spreads; only a has a hazard.
  quiet <- coupled_scenario(rate = 0)
  land <- landscape(list(a = coupled_scenario(rate = 0.5), b = quiet, c = quiet),
                    seed = plant:::seed_coupling(),
                    flow(c("a", "b"), c("b", "c"), "transition", weight = 1,
                         transition = "stand-replacing"))
  set.seed(3)
  res <- run(land, as = plant:::finite_patches(interval = 1), until = 6)
  ev <- res$history$transitions
  own <- ev[ev$patch == "a", ]
  expect_gt(nrow(own), 0L)
  for (time in own$time) {
    exchange <- ceiling(time)
    if (exchange >= 6) next
    for (patch in c("b", "c")) {
      expect_true(any(ev$patch == patch & ev$time == exchange))
    }
  }
  spread <- attr(res, "finite_patches")$coupled$spread
  expect_setequal(unique(paste(spread$from, spread$to)), c("a b", "b c"))
  ## b and c undergo nothing but what spreads to them, and each is marked so.
  expect_true(all(ev$time[ev$patch != "a"] %in% spread$time))
  expect_true(all(ev$source[ev$patch == "a"] == "own"))
  expect_true(all(ev$source[ev$patch != "a"] == "spread"))
  expect_identical(tidy(res)$events$source, ev$source)
})

test_that("the loop gives the same numbers on any number of patch threads", {
  sc <- coupled_scenario(rate = 0.3)
  cells <- matrix(c("a", "b", "c", "d"), 2, 2)
  land <- landscape(sc, layout = cells,
                    seed = plant:::seed_coupling(dispersed = 0.6,
                                                 store_lifetime = 5),
                    lattice_flows(cells, "offspring", neighbours = 4, stay = 0.4),
                    lattice_flows(cells, "transition", neighbours = 4,
                                  weight = 0.4, transition = "stand-replacing"))
  runs <- lapply(c(1L, 2L), function(threads) {
    set.seed(11)
    run(land, as = plant:::finite_patches(interval = 0.5,
                                          patch_threads = threads), until = 6)
  })
  expect_gt(nrow(runs[[1]]$history$transitions), 0L)
  expect_identical(coupled_history(runs[[2]]), coupled_history(runs[[1]]))
  expect_identical(runs[[2]]$offspring_production, runs[[1]]$offspring_production)
})

test_that("a continued coupled run is the run made in one call", {
  sc <- coupled_scenario(rate = 0.3)
  land <- landscape(sc, n = 3,
                    seed = plant:::seed_coupling(dispersed = 0.5,
                                                 store_lifetime = 5,
                                                 bank_lifetime = 1),
                    flow(c("1", "2", "3"), c("2", "3", "1"), "transition",
                         weight = 0.5, transition = "stand-replacing"))
  settings <- plant:::finite_patches(interval = 0.5)
  set.seed(5)
  whole <- run(land, as = settings, until = 6)
  set.seed(5)
  part <- run(land, as = settings, until = 3)
  part <- run(part, until = 6)
  expect_identical(coupled_history(part), coupled_history(whole))
  expect_identical(attr(part, "finite_patches")$coupled$spread,
                   attr(whole, "finite_patches")$coupled$spread)
})

test_that("coupled finite patches refuse what they do not take, by name", {
  sc <- coupled_scenario()
  land <- landscape(sc, n = 2, seed = plant:::seed_coupling())
  expect_error(run(land, as = plant:::finite_patches(census = "entries"),
                   until = 2), "census")
  expect_error(run(land, as = plant:::finite_patches(patch_threads = 2),
                   record = "steps", until = 2), "patch_threads = 1")
  expect_error(run(land, refine_schedule = TRUE, until = 2), "refine")
  p <- testing_parameters("FF16")
  p$fitness_weighting <- "none"
  p$max_patch_lifetime <- 10
  p <- add_strategies(p, trait_matrix(c(0.07, 0.0825), "lma"),
                      birth_rate = c(1, 1))
  two <- scenario(p, events = events(stand_replacing(0.2)))
  expect_error(run(landscape(list(a = sc, b = two),
                             seed = plant:::seed_coupling()), until = 2),
               "same number of species")
  ## Seed of a species would grow under the traits of each patch it reached.
  other <- sc
  other$p$strategies[[1]]$pars$lma <- 0.1
  expect_error(run(landscape(list(a = sc, b = other),
                             seed = plant:::seed_coupling()), until = 2),
               "same strategies, in the same order.*b differs from a in species 1")
  ## Birth rates may differ: they are how much seed arrives. So may a
  ## strategy's control, which the patch's replaces.
  sparse <- sc
  sparse$p$strategies[[1]]$birth_rate_y <- 5
  sparse$p$strategies[[1]]$control$ode_tol_abs <- 1e-3
  expect_s3_class(run(landscape(list(a = sc, b = sparse),
                                seed = plant:::seed_coupling()), until = 2),
                  "plant_landscape_run")
  ## Patches that pass no seed, under a prescribed rain and joined only by a
  ## transition flow, may hold different species.
  joined <- landscape(list(a = sc, b = other),
                      flow("a", "b", "transition", weight = 0.5,
                           transition = "stand-replacing"),
                      seed = prescribed_seed())
  expect_s3_class(run(joined, until = 2), "plant_landscape_run")
})

test_that("a state hazard is drawn by thinning", {
  p <- coupled_scenario()$p
  partial <- plant:::transition(
    "partial", plant:::hazard_state(function(state) 0.5 * (state$height_max > 1),
                                    max = 0.5),
    harvest(fraction = 0.9, size_max = 2))
  sc <- scenario(p, control = coupled_scenario()$control, events = events(partial))
  land <- landscape(sc, n = 2, seed = plant:::seed_coupling())
  set.seed(2)
  res <- plant:::run_coupled_patches(
    land, plant:::finite_patches(interval = 1), until = 8,
    record = character(0), threads = 1L)
  ev <- res$history$transitions
  expect_gt(nrow(ev), 0L)
  expect_true(all(ev$transition == "partial"))
  ## The hazard is zero until the stand is a metre tall.
  census <- res$history$census
  tall <- census$time[census$metric == "height_max" &
                        is.na(census$species) & census$value > 1]
  expect_gte(min(ev$time), min(tall) - 1)
})

test_that("patches of K93, which declares no census, run in lockstep", {
  set.seed(93)
  land <- landscape(coupled_scenario(model = "K93"), n = 2,
                    seed = plant:::seed_coupling(dispersed = 0.5))
  res <- run(land, as = plant:::finite_patches(interval = 1), until = 4)
  expect_setequal(unique(res$history$census$metric),
                  c("height_max", "density", "offspring", "store"))
  expect_true(all(res$history$seed$produced >= 0))
})

test_that("a trajectory that reaches its lifetime inside an interval is reset there", {
  ## No hazard: each patch is reset only at max_patch_lifetime, 2.3 years,
  ## which falls inside an interval, so the reset runner takes the rest of
  ## the interval's rain from its start.
  land <- landscape(coupled_scenario(rate = 0, lifetime = 2.3), n = 2,
                    seed = plant:::seed_coupling())
  res <- run(land, as = plant:::finite_patches(interval = 0.5), until = 7)
  ev <- res$history$transitions
  expect_true(all(ev$transition == "max_patch_lifetime"))
  expect_equal(sort(unique(ev$time)), c(2.3, 4.6, 6.9), tolerance = 1e-12)
  ## Every seed dispersed and none released: what arrives is the rain, which
  ## is the landscape's output over the interval before.
  s <- res$history$seed
  rain <- as.vector(tapply(s$produced, s$time, mean))
  for (patch in c("1", "2")) {
    arriving <- s$arriving[s$patch == patch]
    expect_equal(arriving[-1], rain[-length(rain)], tolerance = 1e-10)
  }
})
