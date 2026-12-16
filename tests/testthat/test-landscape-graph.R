# The trajectory graph: a landscape solved on start points and trajectories.

# A graph whose outcomes do not reset makes a start point at many of its
# trajectory's entries, so a coarse schedule (landscape_parameters(every = ))
# keeps it small.

# A small graph with a transition that does not reset; `disturbed()` is the
# one the tests that read it share, run once.
disturbed_graph <- function(...) {
  p <- landscape_parameters(20)
  land <- landscape(scenario(p, events = events(stand_replacing(0.1),
                                                partial(0.15))),
                    dispersal = prescribed_arrivals())
  run(land, as = trajectory_graph(...))
}
disturbed <- once(function() disturbed_graph(n_fork_ages = 2, max_depth = 1))

# A graph whose stores are carried across a transition that does not reset,
# with seed held in the patch at a prescribed rain; `carried()` is its run,
# made once.
carried_landscape <- function() {
  p <- landscape_parameters(20, birth_rate = 1, every = 0.5)
  landscape(scenario(p, events = events(stand_replacing(0.15), partial(0.1))),
            dispersal = offspring_dispersal(dispersed = 0.5, store_lifetime = 10,
                                         arrivals = "prescribed"))
}
carried <- once(function() {
  run(carried_landscape(),
      as = trajectory_graph(n_fork_ages = 3, max_depth = 1))
})

# The seed store per unit of landscape per year, from a graph's start points
# and trajectories: what enters the stores, what decays in them by each
# trajectory's own recurrence, what leaves with the patches, by each
# transition (named as it is) and at the end of life (max_patch_lifetime),
# what of that the transitions that lose the store destroy, and what the
# start points take in as releases (the stores' and the seed brought in) and
# as carried stores; and the seed the transitions bring in, from their fluxes.
store_balance <- function(res, dispersed) {
  transitions <- plant:::scenario_transitions(res$landscape$patches[[1]])
  names <- vapply(transitions, `[[`, "", "name")
  lose <- names[vapply(transitions, `[[`, "", "store") == "lose"]
  parts <- vapply(res$trajectories, function(tr) {
    census <- tr$census
    S <- tr$hazards$S
    store <- census$store_1
    input <- (1 - dispersed) * diff(census$offspring_1)
    by <- drop(crossprod(tr$hazards$pi, plant:::midpoints(store)))
    c(intake = sum(plant:::midpoints(S) * input),
      decay = sum(plant:::midpoints(S) * (utils::head(store, -1) + input -
                              utils::tail(store, -1))),
      left = sum(-diff(S) * plant:::midpoints(store)) + utils::tail(S * store, 1),
      stats::setNames(by, names),
      max_patch_lifetime = utils::tail(S * store, 1),
      released = tr$start$release, carried = tr$start$store)
  }, numeric(6 + length(names)))
  seed <- vapply(transitions, function(t) {
    plant:::check_outcome_offspring(t$outcome, 1L, t$name)
  }, numeric(1))
  flux <- res$transitions$flux
  out <- colSums(res$start_points$inflow * t(parts))
  c(out, lost = sum(out[lose]),
    brought = sum(flux * c(seed, 0)[match(res$transitions$transition, names,
                                          nomatch = length(names) + 1L)]))
}

## The seed brought in that arrives, over the landscape, for one species: on
## each start point's trajectory, the seed brought in arrives evenly over the
## release period `period`, into the patches still on it, read off the
## trajectory's survival with the hazard constant between its entries.
brought_arriving <- function(res, period) {
  sum(vapply(seq_along(res$trajectories), function(j) {
    tr <- res$trajectories[[j]]
    if (!(tr$start$brought[[1L]] > 0)) {
      return(0)
    }
    log_S <- stats::approxfun(tr$hazards$age, log(tr$hazards$S))
    mean_S <- stats::integrate(function(a) exp(log_S(a)), 0, period)$value /
      period
    res$start_points$inflow[[j]] * tr$start$brought[[1L]] * mean_S
  }, numeric(1)))
}

# The seeder holding half its seed, as a graph; the start point made at the
# seeder's end of life runs, so that the release it carries does not join
# bare ground, where it would stand for a seeder present. The stores settle
# to a share of each start point's release, which the seed brought in
# dominates, so they are settled tightly enough to read the stores' part.
arrivals <- once(function() {
  run(arrival_landscape(0.5),
      as = trajectory_graph(n_fork_ages = 2, max_depth = 2, prune = 0,
                                    tolerance = 1e-9))
})

by_height <- function(census) {
  cut(census$height_max, c(-Inf, 1, 4, Inf),
      labels = c("regenerating", "immature", "mature"))
}

test_that("plant's patch-age weighting is one stand-replacing transition", {
  ## The graph takes a scenario weighted by patch age as that regime's stand-replacing transition. The
  ## two differ by the survival beyond max_patch_lifetime, over which plant
  ## normalises and the graph does not (+1.1e-5), and by the trapezium in
  ## survival over the graph's recorded entries, which falls fourfold per
  ## halving of the longest gap between introductions: in all +1.9e-3 on the
  ## default schedule and +4.3e-5 with introductions 0.25 years apart.
  p <- testing_parameters("FF16")
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 20)
  regime <- Weibull_Disturbance_Regime(p$max_patch_lifetime)
  both <- function(p) {
    sc <- scenario(p, control = control(node_density_coordinate = "birth_date"))
    list(ref = run(sc), res = run(landscape(sc, dispersal = prescribed_arrivals()),
                                  as = "graph"))
  }
  coarse <- both(p)
  expect_equal(coarse$res$offspring_production,
               coarse$ref$offspring_production, tolerance = 2.5e-3)
  ages <- p$node_schedule_times[[1]]
  p$node_schedule_times <- list(sort(unique(c(
    ages, seq(0, p$max_patch_lifetime - 1e-9, by = 0.25)))))
  fine <- both(p)
  ref <- fine$ref
  res <- fine$res
  expect_s3_class(res, "plant_trajectory_graph")
  expect_identical(nrow(res$start_points), 1L)
  expect_equal(res$offspring_production, ref$offspring_production,
               tolerance = 6e-5)
  expect_equal(res$net_reproduction_ratios, ref$net_reproduction_ratios,
               tolerance = 6e-5)
  expect_gt(res$offspring_production, ref$offspring_production)

  carried <- res$landscape$patches[[1]]
  expect_identical(carried$p$fitness_weighting, "none")
  weibull <- plant:::scenario_transitions(carried)
  expect_length(weibull, 1L)
  expect_identical(weibull[[1]]$name, "stand-replacing")
  expect_identical(weibull[[1]]$outcome$type, "reset")
  weibull <- weibull[[1]]$hazard
  expect_identical(weibull$mean_interval, regime$mean_interval())
  expect_identical(weibull$shape, 2)

  ## What survives to max_patch_lifetime is reset there, and the
  ## result reports the share that does: S(T) for a single trajectory.
  lifetime <- res$transitions[res$transitions$transition ==
                                "max_patch_lifetime", ]
  expect_identical(nrow(lifetime), 1L)
  expect_identical(lifetime$to, 1L)
  survival <- regime$pr_survival(p$max_patch_lifetime)
  expect_equal(lifetime$probability, survival, tolerance = 1e-12)
  expect_equal(res$max_patch_lifetime_share, survival, tolerance = 1e-12)

  ## The same hazard written as a rate in age, cumulated numerically.
  by_age <- stand_replacing(hazard_age(function(a) {
    plant:::weibull_at(weibull, "rate", a)
  }))
  again <- run(landscape(scenario(carried$p, control = carried$control,
                                  events = events(by_age)),
                       dispersal = prescribed_arrivals()), as = "graph")
  expect_equal(again$offspring_production, res$offspring_production,
               tolerance = 1e-10)
})

test_that("tidy() gives the tables of the specification", {
  res <- disturbed()
  tables <- tidy(res)
  expect_named(tables, c("census", "density", "hazards", "start_points",
                         "transitions", "landscape", "fixed_point", "cost"))
  expect_named(tables$census, c("start_point", "time", "age", "metric",
                                "species", "value"))
  expect_named(tables$density, c("start_point", "age", "survival", "hazard",
                                 "density"))
  expect_named(tables$hazards, c("start_point", "age", "transition", "hazard"))
  expect_named(tables$start_points, c("start_point", "parent", "transition",
                                      "fork_age", "depth", "inflow", "share",
                                      "residence", "trajectory", "entry_age",
                                      "store_1"))
  expect_named(tables$transitions, c("from", "to", "transition", "fork_age",
                                     "probability", "flux"))
  expect_named(tables$landscape, c("time", "species", "birth_rate",
                                   "offspring_production"))
  expect_named(tables$fixed_point, c("iteration", "species", "birth_rate",
                                     "offspring_production", "change"))
  expect_named(tables$cost, c("solver", "elapsed", "trajectories", "restarts"))

  ## A per-species metric is named without its species; time is not the
  ## graph's.
  census <- tables$census
  expect_true(all(is.na(census$time)))
  expect_setequal(unique(census$metric[!is.na(census$species)]),
                  c("height_max", "density", "offspring", "store", "leaf_area",
                    "mass_above_ground", "area_stem"))
  expect_setequal(census$species[census$metric == "leaf_area"], c(NA, "1"))

  ## The density integrates to one over all trajectories, and so do the
  ## shares; every row of P sums to one.
  total <- sum(vapply(split(tables$density, tables$density$start_point),
                      function(d) {
                        sum(plant:::interval_trapezia(d$age, d$density))
                      }, numeric(1)))
  expect_equal(total, 1, tolerance = 1e-12)
  expect_equal(sum(tables$start_points$share), 1, tolerance = 1e-12)
  expect_equal(unname(rowSums(res$P)), rep(1, nrow(res$P)), tolerance = 1e-12)
  ## The inflows are stationary.
  expect_equal(as.numeric(t(res$P) %*% res$start_points$inflow),
               res$start_points$inflow, tolerance = 1e-12)
  tr <- tables$transitions
  expect_equal(tr$flux, res$start_points$inflow[tr$from] * tr$probability)
  ## A reset to bare ground is pooled over every age.
  expect_true(all(is.na(tr$fork_age[tr$transition == "stand-replacing"])))
  expect_true(all(tr$to[tr$transition == "stand-replacing"] == 1L))
  expect_output(print(res), "plant_trajectory_graph")
})

test_that("a transition that does not reset occurs at weighted ages, and merges", {
  res <- disturbed()
  tr <- res$transitions
  surface <- tr[tr$from == 1L & tr$transition == "partial", ]
  ## Two stretches, each occurring at the two recorded entries bounding it.
  expect_lte(length(unique(surface$fork_age)), 3L)
  expect_gte(nrow(surface), 2L)
  expect_true(all(!is.na(surface$fork_age)))
  ## The fork ages carry the transition's whole probability on the root.
  hz <- res$trajectories[[1]]$hazards
  expect_equal(sum(surface$probability), sum(hz$pi[, "partial"]),
               tolerance = 1e-14)
  ## Each start point it makes resumes the stand where it occurred, and shows the
  ## occur from the entry after.
  made <- res$start_points[res$start_points$depth == 1L &
                              res$start_points$trajectory ==
                                res$start_points$start_point, ]
  expect_gt(nrow(made), 0)
  root <- res$trajectories[[1]]$census
  for (j in made$start_point) {
    census <- res$trajectories[[j]]$census
    at <- which(abs(root$age - res$start_points$fork_age[[j]]) < 1e-9)
    expect_equal(census$density_1[[1]], root$density_1[[at]], tolerance = 1e-12)
    expect_lt(census$density_1[[2]], census$density_1[[1]])
  }
  ## Beyond max_depth a start point joins the nearest; so it does where the
  ## tolerance takes everything in, and where every branch is pruned. Then
  ## only the root's trajectory is run, and every other start point lies on
  ## it.
  ones <- lapply(list(depth = list(max_depth = 0),
                      tolerance = list(merge_tolerance = 1e6),
                      prune = list(prune = 0.999)), function(settings) {
    do.call(disturbed_graph, c(list(n_fork_ages = 2), settings))
  })
  for (one in ones) {
    expect_identical(one$cost$trajectories, 1L)
    expect_true(all(one$start_points$trajectory == 1L))
    expect_equal(unname(rowSums(one$P)), rep(1, nrow(one$P)),
                 tolerance = 1e-12)
  }
  expect_gt(ones$depth$forced_merge_share, 0)
  expect_identical(ones$tolerance$forced_merge_share, 0)
  ## The merging columns are checked.
  expect_error(disturbed_graph(merge_on = "canopy"), "\"canopy\"")
})

test_that("a partial disturbance that removes nothing changes nothing", {
  ## With constant hazards, a disturbance whose outcome removes nothing leaves
  ## the landscape as it is. Its start points lie on the trajectory they left,
  ## where they left it, so the graph runs that trajectory alone; what is left
  ## is the fork ages' quadrature, which falls as they are refined.
  p <- landscape_parameters(20, every = 0.5)
  reset_only <- run(landscape(scenario(p, events = events(stand_replacing(0.05))),
                              dispersal = prescribed_arrivals()),
                    as = trajectory_graph(n_fork_ages = 4))
  noop <- transition("partial", 0.1,
                             harvest(fraction = 0, size_max = 2))
  forked <- landscape(scenario(p, events = events(stand_replacing(0.05), noop)),
                      dispersal = prescribed_arrivals())
  error <- vapply(c(4, 16), function(k) {
    res <- run(forked, as = trajectory_graph(n_fork_ages = k))
    expect_identical(res$cost$trajectories, 1L)
    expect_identical(res$forced_merge_share, 0)
    expect_true(all(res$start_points$trajectory == 1L))
    res$offspring_production / reset_only$offspring_production - 1
  }, numeric(1))
  expect_lt(abs(error[[2]]), abs(error[[1]]) / 4)
  expect_lt(abs(error[[2]]), 0.1)
})

test_that("the class chain's stationary shares are the class shares", {
  res <- disturbed()
  shares <- landscape_class_shares(res, by_height)
  expect_named(shares, c("class", "share"))
  expect_equal(sum(shares$share), 1, tolerance = 1e-12)
  for (k in c(1, 3)) {
    chain <- landscape_class_chain(res, by_height, stages = k)
    expect_s3_class(chain, "plant_landscape_class_chain")
    expect_equal(unname(rowSums(chain$rates)), rep(0, length(chain$classes)),
                 tolerance = 1e-12)
    by_class <- tapply(chain$shares$share,
                       sub(":[0-9]+$", "", chain$shares$class), sum)
    expect_equal(as.numeric(by_class[shares$class]), shares$share,
                 tolerance = 1e-10)
    flows <- tidy(chain)
    expect_named(flows, c("from", "to", "kind", "rate", "from_class",
                          "to_class"))
    expect_setequal(unique(flows$kind), c("development", "transition"))
    if (k > 1) {
      expect_true(all(grepl(":[1-3]$", chain$classes)))
      expect_gt(length(chain$classes), nrow(shares))
    }
  }
  ## Spells: within a class, the weights times the durations are its share.
  spells <- landscape_class_residence_times(res, by_height)
  expect_named(spells, c("class", "duration", "weight"))
  held <- tapply(spells$weight * spells$duration, spells$class, sum)
  expect_equal(as.numeric(held[shares$class]), shares$share, tolerance = 1e-10)
  expect_error(landscape_class_shares(res, function(census) "one"), "one label")
  expect_error(landscape_class_shares(res, by_height, window = c(0, 5)),
               "takes no `window`")
  expect_error(landscape_class_chain(res, by_height, window = c(0, 5)),
               "takes no `window`")
})

test_that("the store a stand holds when it resets enters its start point", {
  ## A rain light enough that a store's release stands apart from it.
  p <- landscape_parameters(20, birth_rate = 1)
  dispersal <- offspring_dispersal(dispersed = 0.5, arrivals = "prescribed")
  land <- landscape(scenario(p, events = events(stand_replacing(0.15))),
                    dispersal = dispersal)
  res <- run(land, as = trajectory_graph(n_fork_ages = 3,
                                                 max_depth = 1))
  expect_true(is.finite(res$offspring_production))
  ## With a store held, a reset is occurred at weighted ages, each releasing the
  ## store the stand held there.
  tr <- res$transitions
  expect_true(all(!is.na(tr$fork_age[tr$transition == "stand-replacing"])))
  made <- which(res$start_points$depth == 1L)
  expect_gt(length(made), 0)
  root <- res$trajectories[[1]]$census
  for (j in made) {
    start <- res$trajectories[[j]]$start
    expect_identical(start$store, 0)
    expect_gt(start$release, 0)
    ## The child receives it, beside the dispersed rain, over its run.
    ## Its birth rate runs from its start to the end of its run.
    rate <- res$trajectories[[j]]$run$solver$parameters$strategies[[1]]
    expect_identical(range(rate$birth_rate_x),
                     c(start$time, start$time + p$max_patch_lifetime))
    arrived <- trapezium(rate$birth_rate_x, rate$birth_rate_y)
    expect_equal(arrived, p$max_patch_lifetime + start$release,
                 tolerance = 1e-10)
  }
  ## Two stands that differ only in their store start differently.
  releases <- vapply(res$trajectories, function(t) t$start$release, numeric(1))
  produced <- vapply(res$trajectories, function(t) {
    t$census$offspring_1[[nrow(t$census)]]
  }, numeric(1))
  expect_gt(length(unique(releases)), 1)
  expect_false(isTRUE(all.equal(produced[[1]], produced[[made[[1]]]])))
  ## The store a stand holds is its kept share of what it produced.
  expect_equal(root$store_1, 0.5 * root$offspring_1, tolerance = 1e-12)
  ## Each start point is released what the patches entering it bring, so
  ## the seed entering stores is what decays in them or is released.
  balance <- store_balance(res, 0.5)
  expect_lt(abs(balance[["intake"]] - balance[["decay"]] -
                  balance[["released"]]), 1e-4 * balance[["intake"]])
  expect_identical(balance[["carried"]], 0)
})

test_that("a store carried across a transition that does not reset is conserved", {
  res <- carried()
  balance <- store_balance(res, 0.5)
  expect_gt(balance[["carried"]], 0)
  expect_lt(abs(balance[["left"]] - balance[["released"]] -
                  balance[["carried"]]), 1e-4 * balance[["intake"]])
  expect_lt(abs(balance[["intake"]] - balance[["decay"]] -
                  balance[["released"]]), 1e-4 * balance[["intake"]])
  ## A start point lying on another's trajectory carries its own store.
  joined <- which(res$start_points$trajectory != res$start_points$start_point)
  expect_gt(length(joined), 0)
  for (j in joined) {
    tr <- res$trajectories[[j]]
    expect_equal(tr$census$store_1[[1]], tr$start$store, tolerance = 1e-12)
  }
})

test_that("stores that do not settle are an error that keeps the last run", {
  ## A heavy rain beside stores that grow with each run.
  p <- landscape_parameters(20, every = 0.5)
  sc <- scenario(p, events = events(stand_replacing(0.15), partial(0.1)))
  dispersal <- offspring_dispersal(dispersed = 0.5, store_lifetime = 10,
                                arrivals = "prescribed")
  settings <- trajectory_graph(n_fork_ages = 3, max_depth = 1)
  solve <- function(structure, starts) {
    plant:::graph_solve(sc, dispersal, settings, 20, structure, 1L, starts)
  }
  err <- tryCatch(plant:::iterate_stores_to_fixed_point(solve, solve(NULL, NULL),
                                                        settings$tolerance,
                                                        max_iterations = 2L),
                  plant_graph_unsettled = function(e) e)
  expect_s3_class(err, "plant_graph_unsettled")
  expect_match(conditionMessage(err), "did not settle in 2 runs")
  expect_gte(err$graph$store_change, settings$tolerance)
})

test_that("a seed rain that does not converge is an error, for both graphs", {
  ## Both landscapes converge in a few iterations, but not in one, so each
  ## graph stops with its iterates rather than return a result at them.
  closed <- offspring_dispersal()
  err <- tryCatch(plant:::solve_seed_rain_fixed_point(
    disturbed_scenario(coordinate = "birth_date"), closed, trajectory_graph(),
    20, 1L, max_iterations = 1L),
    plant_seed_rain_unconverged = function(e) e)
  expect_s3_class(err, "plant_seed_rain_unconverged")
  expect_match(conditionMessage(err), "graph's seed rain did not converge in 1")
  expect_equal(nrow(err$table), 1L)
  declared <- landscape(landscape_scenario(
    landscape_parameters(), stand_replacing(to = "bare"),
    coordinate = "birth_date"), dispersal = closed)
  settings <- declared_graph(start_points = list(bare = 0))
  err <- tryCatch(plant:::run_declared_graph(declared, settings,
                                             max_iterations = 1L),
                  plant_seed_rain_unconverged = function(e) e)
  expect_s3_class(err, "plant_seed_rain_unconverged")
  expect_match(conditionMessage(err), "did not converge in 1 iteration:")
  expect_equal(nrow(err$table), 1L)
  expect_true(plant:::run_declared_graph(declared, settings)$fixed_point$converged)
})

test_that("a species dying out is said not to persist, by both graphs", {
  ## At a rain of 20 this species brings back about 2e-7 seeds a seed, so
  ## its rain falls tenfold a step; without the stop, each graph would end
  ## reporting an unconverged rain.
  sc <- landscape_scenario(landscape_parameters(10),
                           stand_replacing(0.2, to = "bare"),
                           coordinate = "birth_date")
  land <- landscape(sc, dispersal = offspring_dispersal())
  expect_error(plant:::solve_seed_rain_fixed_point(
    sc, plant:::dispersal_per_species(offspring_dispersal(), 1L),
    trajectory_graph(), 20, 1L),
    "Species 1 does not persist in this landscape: .* brings back [0-9.e-]+ dispersed")
  expect_error(plant:::run_declared_graph(
    land, declared_graph(start_points = list(bare = 0))),
    "Species 1 does not persist in this landscape: .* brings back [0-9.e-]+ dispersed")
})

test_that("a species holding seed has no ratio, and the stores still settle", {
  p <- landscape_parameters(20)
  sc <- scenario(p, events = events(stand_replacing(0.1)),
                 control = control(node_density_coordinate = "birth_date"))
  closed <- landscape(sc, dispersal = offspring_dispersal(dispersed = 0.5,
                                                       store_lifetime = 10))
  res <- run(closed, as = trajectory_graph(n_fork_ages = 3,
                                                   max_depth = 1))
  releases <- vapply(res$trajectories, function(t) t$start$release, numeric(1))
  expect_gt(sum(releases > 0), 0)
  expect_true(res$fixed_point$converged)
  ## The ratio with a store is not built: the graph reports none.
  expect_identical(res$net_reproduction_ratios, NA_real_)
  open <- landscape(sc, dispersal = offspring_dispersal(
    dispersed = 1 - 1e-6, store_lifetime = 10, arrivals = "prescribed"))
  expect_identical(run(open, as = trajectory_graph(
    n_fork_ages = 3, max_depth = 1))$net_reproduction_ratios, NA_real_)

  ## With every seed dispersed the ratio is seed output over seed rain.
  everything <- run(landscape(sc, dispersal = offspring_dispersal(arrivals = "prescribed")),
                    as = trajectory_graph(n_fork_ages = 3))
  expect_identical(everything$net_reproduction_ratios,
                   everything$offspring_production / everything$birth_rate)
})

test_that("the graph refuses drivers that vary in time, and takes constant ones", {
  p <- landscape_parameters(5, model = "TF24")
  env <- TF24_Environment()
  land <- function() {
    landscape(scenario(p, env = env, events = events(stand_replacing(0.1))))
  }
  accepted <- function(x) {
    plant:::check_graph_landscape(x, trajectory_graph(), NULL, NULL,
                                  character(0), FALSE, "deterministic")
  }
  env$extrinsic_drivers_set_variable("rainfall", c(0, 50, 100), c(1, 2, 1))
  expect_error(run(land(), as = "graph"),
               "\"rainfall\" runs from 1 to 2 over t = 0 to 100")
  env$extrinsic_drivers_set_variable("rainfall", c(0, 50, 100), rep(1.5, 3))
  expect_true(accepted(land()))
  env$extrinsic_drivers_set_constant("rainfall", 2)
  expect_true(accepted(land()))
})

test_that("a transition occurs only at entries bounding intervals where it can", {
  ## A hazard that starts late and stops early: the stretches holding its
  ## first and last probability take in the empty intervals before and after,
  ## but must not occur at an entry there, where a stand is at an age the
  ## transition never reaches.
  age <- seq(0, 50, by = 0.5)
  pik <- ifelse(utils::head(age, -1L) >= 20 & utils::head(age, -1L) < 30, 0.01, 0)
  first <- which(pik > 0)[[1L]]
  last <- which(pik > 0)[[sum(pik > 0)]]
  mid_age <- plant:::midpoints(age)
  for (K in c(1, 2, 3, 7)) {
    groups <- plant:::fork_groups(pik, K, age)
    steps <- unlist(lapply(groups, `[[`, "steps"))
    expect_true(all(steps >= first & steps <= last + 1L))
    for (g in groups) {
      expect_equal(sum(g$shares), 1)
      kept <- sum(g$shares * age[g$steps])
      expect_equal(kept, sum(pik[g$rows] * mid_age[g$rows]) / g$mass)
    }
    expect_equal(sum(vapply(groups, `[[`, numeric(1), "mass")), sum(pik))
  }
})

test_that("invaders at a resident's own strategy have fitness 1 at the fixed point", {
  p <- landscape_parameters(20)
  land <- landscape(scenario(p, events = events(stand_replacing(0.1))),
                    dispersal = offspring_dispersal())
  res <- run(land, as = trajectory_graph(n_fork_ages = 4))
  expect_true(res$fixed_point$converged)
  expect_identical(res$fixed_point$arrivals, "closed")
  tolerance <- res$settings$tolerance
  expect_lt(abs(res$net_reproduction_ratios - 1), tolerance)
  table <- res$fixed_point$table
  expect_lt(table$change[[nrow(table)]], tolerance)
  expect_equal(res$birth_rate, table$birth_rate[[nrow(table)]])

  invaded <- run_mutant(res, add_mutant(p, trait_matrix(0.0825, "lma")))
  expect_s3_class(invaded, "plant_trajectory_graph")
  expect_false(is.null(invaded$mutants))
  expect_lt(abs(invaded$net_reproduction_ratios - 1), tolerance)
  ## Halving the invaders' rain changes nothing that matters.
  expect_lt(abs(invaded$mutants$halved), tolerance)
  expect_identical(invaded$residents$birth_rate, res$birth_rate)
  expect_output(print(invaded), "with invaders")
  ## A different strategy has a different fitness.
  other <- run_mutant(res, add_mutant(p, trait_matrix(0.1, "lma")))
  expect_gt(abs(other$net_reproduction_ratios - 1), 1e-3)
  expect_error(run_mutant(invaded, add_mutant(p, trait_matrix(0.1, "lma"))),
               "residents' graph")
  expect_error(run_mutant(res, add_mutant(p, trait_matrix(0.1, "lma")),
                          constant = TRUE), "`constant`")

  ## With offspring held in the patch, invader fitness is not built.
  held <- landscape(land$patches[[1]],
                    dispersal = offspring_dispersal(dispersed = 0.5))
  res <- run(held, as = trajectory_graph(n_fork_ages = 4))
  expect_error(run_mutant(res, add_mutant(p, trait_matrix(0.0825, "lma"))),
               "held in the patch.*not built")
})

test_that("a graph's invaders cross a partial disturbance, and its hazards read the residents' height", {
  p <- landscape_parameters(20)
  sc <- landscape_scenario(p, stand_replacing(0.05),
                           partial(0.4, fraction = 0.9))
  res <- run(landscape(sc, dispersal = prescribed_arrivals()),
             as = trajectory_graph(n_fork_ages = 4))
  expect_true("partial" %in% res$start_points$transition)
  inv <- run_mutant(res, add_mutant(p, trait_matrix(0.0825, "lma")))
  ## An invader with the residents' traits has the ratio of the residents it
  ## was run beside. The extra species moves those from the residents' own
  ## graph only through the solver's steps (1.4e-5 here).
  expect_equal(inv$net_reproduction_ratios,
               inv$residents$offspring_production / res$birth_rate,
               tolerance = 1e-6)
  expect_lt(abs(inv$residents$offspring_production /
                  res$offspring_production - 1), 1e-4)

  ## Slow residents, a reset gated on the tallest plant, and a fast invader
  ## that outgrows them. The gate reads the residents' height, so the invader
  ## moves the residents only through the light field spanning its height
  ## (0.2% here); reading the invader's height moved them by 30%.
  slow <- landscape_parameters(20, scale = 0.25 / 0.0825)
  sc <- landscape_scenario(slow, stand_replacing(0.05), transition(
    "crown", hazard_gated(0.5, "height_max", 4, "above")))
  res <- run(landscape(sc, dispersal = prescribed_arrivals()),
             as = trajectory_graph(n_fork_ages = 4))
  inv <- run_mutant(res, add_mutant(slow, trait_matrix(0.0825, "lma")))
  census <- inv$trajectories[[1]]$census
  expect_gt(max(census$height_max_2), max(census$height_max_1))
  expect_identical(census$height_max, census$height_max_1)
  expect_lt(abs(inv$residents$offspring_production /
                  res$offspring_production - 1), 0.01)
})

test_that("the graph refuses by name what it does not take", {
  p <- landscape_parameters(5)
  sc <- scenario(p, events = events(stand_replacing(0.1)))
  land <- landscape(sc, n = 2)
  expect_error(run(land, as = "graph", until = 2), "`until`")
  expect_error(run(land, as = "graph", from = list()), "continuation")
  expect_error(run(land, as = "graph", method = "stochastic"),
               "deterministic")
  expect_error(run(land, as = "graph", refine_schedule = TRUE),
               "refine_schedule")
  expect_error(run(land, as = "graph", record = "states"), "`record`")
  cells <- matrix(c("a", "b"), 1, 2)
  expect_error(run(landscape(sc, layout = cells,
                             lattice_flows(cells, "offspring", stay = 0.5)),
                   as = "graph"), "offspring flows")
  other <- scenario(landscape_parameters(5, birth_rate = 3),
                    events = events(stand_replacing(0.1)))
  expect_error(run(landscape(list(a = sc, b = other)), as = "graph"),
               "same scenario")
  ## Patch-age weighting beside transitions of its own would count
  ## disturbance twice.
  weighted <- p
  weighted$fitness_weighting <- "patch_age"
  expect_error(run(landscape(scenario(weighted,
                                      events = events(stand_replacing(0.1)))),
                   as = "graph"), "must be \"none\"")
  expect_error(run(landscape(scenario(fitness_window(p, 1, 4))), as = "graph"),
               "must be \"none\"")
  timed <- scenario(p, events = events(harvest(time = 2, fraction = 0.5),
                                       stand_replacing(0.1)))
  expect_error(run(landscape(timed), as = "graph"), "fixed times")
  res <- run(landscape(sc, dispersal = prescribed_arrivals()),
             as = trajectory_graph(n_fork_ages = 4))
  expect_error(run(res), "no time to continue")
})

test_that("a scenario with no transitions is one trajectory, reset at its end", {
  p <- landscape_parameters(5)
  res <- run(landscape(scenario(p), dispersal = prescribed_arrivals()),
             as = trajectory_graph(n_fork_ages = 4))
  expect_identical(res$transitions$transition, "max_patch_lifetime")
  expect_identical(res$transitions$probability, 1)
  expect_identical(res$max_patch_lifetime_share, 1)
  expect_equal(res$start_points$residence, 5, tolerance = 1e-12)
  ## The landscape's output is the stand's over its lifetime, per year.
  census <- res$trajectories[[1]]$census
  expect_equal(res$offspring_production,
               census$offspring_1[[nrow(census)]] / 5, tolerance = 1e-12)
})

test_that("a landscape given no dispersal is closed, from its birth rate", {
  sc <- landscape_scenario(landscape_parameters(), stand_replacing(),
                           coordinate = "birth_date")
  default <- run(landscape(sc), as = "graph")
  closed <- run(landscape(sc, dispersal = offspring_dispersal()), as = "graph")
  expect_identical(default$landscape, closed$landscape)
  values <- function(g) {
    tables <- tidy(g)
    c(g[c("birth_rate", "offspring_production", "net_reproduction_ratios")],
      tables[setdiff(names(tables), "cost")])
  }
  expect_identical(values(default), values(closed))
  ## The fixed point starts at the birth rate and settles where the
  ## landscape's own seed is its rain.
  expect_true(default$fixed_point$converged)
  expect_identical(default$fixed_point$table$birth_rate[[1]], 20)
  expect_gt(abs(default$birth_rate - 20), 1)
  expect_equal(default$offspring_production, default$birth_rate,
               tolerance = 1e-4)
})

test_that("the graph runs a model that declares no census metrics", {
  p <- landscape_parameters(10, model = "K93", every = 0.5)
  res <- run(landscape(scenario(p, events = events(stand_replacing(0.2),
                                                   partial(0.2))),
                       dispersal = prescribed_arrivals()),
             as = trajectory_graph(n_fork_ages = 2, max_depth = 1))
  expect_named(res$trajectories[[1]]$census,
               c("time", "age", "height_max", "height_max_1", "density_1",
                 "offspring_1", "store_1"))
  expect_identical(res$structure$merge$columns,
                   c("height_max", "height_max_1", "density_1", "store_1"))
  expect_gt(res$offspring_production, 0)
  expect_equal(sum(res$start_points$share), 1, tolerance = 1e-12)
})

test_that("seed brought in by a reset starts the seeder, and a lost store does not", {
  res <- arrivals()
  tr <- res$transitions
  ## A disturbance that loses the store leads to bare ground from every
  ## trajectory, the seeder's holding a store included, as one arrow.
  for (i in res$start_points$start_point) {
    expect_identical(tr$to[tr$from == i & tr$transition == "disturbance"], 1L)
  }
  ## The arrival brings seed in, so it leads to a start point of the seeder's.
  seeder <- setdiff(res$start_points$start_point, 1L)
  expect_true(all(tr$to[tr$transition == "arrival"] %in% seeder))
  expect_false(any(tr$to[tr$from %in% seeder & tr$transition ==
                         "max_patch_lifetime"] == 1L))
  ## Bare ground and the seeder alternate at constant rates, each cut at the
  ## lifetime L, the seeder's end of life leading to the seeder again: the
  ## renewal process gives the share on the seeder's start points, to the
  ## trapezium the graph integrates survival by.
  a <- 0.2
  d <- 0.3
  L <- 20
  leave <- 1 - exp(-(a + d) * L)
  ends <- exp(-d * L)
  inflow <- a / (a + d) * leave / (1 - ends)
  residence <- c(leave / (a + d), inflow * (1 - ends) / d)
  expect_equal(sum(res$start_points$share[seeder]),
               residence[[2]] / sum(residence), tolerance = 2e-3)

  ## The stores close: what enters them decays or leaves with the patches,
  ## and what leaves is released, carried or lost; a release adds the seed
  ## brought in.
  balance <- store_balance(res, 0.5)
  expect_gt(balance[["lost"]], 0)
  expect_gt(balance[["brought"]], 0)
  expect_lt(abs(balance[["intake"]] - balance[["decay"]] - balance[["left"]]),
            1e-4 * balance[["intake"]])
  expect_lt(abs(balance[["left"]] - balance[["lost"]] - balance[["carried"]] -
                  balance[["released"]] + balance[["brought"]]),
            1e-4 * balance[["intake"]])

  ## With all its seed dispersed the seeder's ratio is its output over the
  ## seed arriving from outside: its rain, here none, and the seed brought in
  ## that arrives. Holding any share it has none, which is not built.
  dispersing <- function(dispersed) {
    run(arrival_landscape(dispersed), as = trajectory_graph(
      n_fork_ages = 2, max_depth = 2, prune = 0))
  }
  open <- dispersing(1)
  expect_equal(open$net_reproduction_ratios,
               open$offspring_production / (0 + brought_arriving(open, 0.1)),
               tolerance = 1e-3)
  expect_identical(dispersing(1 - 1e-9)$net_reproduction_ratios, NA_real_)
})

test_that("seed brought in arrives only into patches still on its trajectory", {
  ## A patch that leaves its trajectory before the release has arrived
  ## receives none of the rest. With a disturbance at 0.5 per year over a
  ## release period of a year, a fifth of the seed brought in never arrives,
  ## and the ratio is the output over what does, read off the trajectories'
  ## survival, to the trapezium the graph weights by survival with.
  res <- run(arrival_landscape(1, disturbance = 0.5, release_period = 1),
             as = trajectory_graph(n_fork_ages = 2, max_depth = 2,
                                           prune = 0))
  arriving <- brought_arriving(res, 1)
  expect_lt(arriving, 0.8 * store_balance(res, 1)[["brought"]])
  expect_equal(res$net_reproduction_ratios,
               res$offspring_production / arriving, tolerance = 3e-3)
})

test_that("seed brought in to a species dispersing all its seed gives the plain ratio", {
  ## With every seed dispersed the ratio is the output over what arrives from
  ## outside, with the absorbing top layer, which pools cohorts' output.
  p <- landscape_parameters(20, birth_rate = 1, every = 0.25)
  sc <- scenario(p, control = control(node_density_coordinate = "birth_date",
                                      absorb_epsilon = 1e-3),
                 events = events(transition("arrival", 0.2,
                                                    patch_reset(offspring = 2))))
  res <- run(landscape(sc, dispersal = prescribed_arrivals()),
             as = trajectory_graph(n_fork_ages = 2, max_depth = 2,
                                           prune = 0))
  expect_true(res$releasing)
  expect_false(res$kept)
  expect_equal(res$net_reproduction_ratios, res$offspring_production /
                 (1 + brought_arriving(res, 0.1)), tolerance = 1e-4)
})

test_that("a store's release small beside the seed brought in with it settles", {
  ## A release is settled by its store's part, on the stores' scale: a store's
  ## release a millionth of the seed brought in with it, half what its inflow
  ## brings, is far from settled.
  rule <- list(store = matrix(1e-6), release = matrix(2 + 2e-6),
               brought = matrix(2))
  used <- list(store = matrix(1e-6), release = matrix(2 + 1e-6),
               brought = matrix(2))
  expect_equal(store_relative_gap(used, rule), 0.5)

  ## An arrival that occurs whether or not the seeder stands releases its
  ## store and brings seed in at once. The seeder keeps a ten-thousandth of
  ## its seed, so the store's part of the release is a small share of it;
  ## that part is what the stores, read from the trajectories, release.
  p <- landscape_parameters(20, birth_rate = 0, every = 0.25)
  land <- landscape(
    scenario(p, events = events(transition(
      "arrival", 0.2, patch_reset(offspring = 2)))),
    dispersal = offspring_dispersal(dispersed = 0.9999, store_lifetime = 10,
                                 arrivals = "prescribed"))
  res <- run(land, as = trajectory_graph(n_fork_ages = 2,
                                                  max_depth = 2, prune = 0))
  starts <- res$structure$starts
  share <- starts$brought / starts$release
  expect_true(any(share > 0 & share < 1))
  expect_identical(lapply(res$trajectories, function(tr) tr$start$brought),
                   lapply(seq_len(nrow(starts$brought)),
                          function(j) starts$brought[j, ]))
  balance <- store_balance(res, 0.9999)
  expect_lt(abs(balance[["left"]] - balance[["carried"]] -
                  balance[["released"]] + balance[["brought"]]),
            1e-4 * balance[["intake"]])
})

test_that("a reset can keep the store, and a harvest can lose it", {
  ## Each transition does to the store what its `store` says. The arrival, a
  ## reset that keeps the store, carries into the start points it makes all
  ## the store that leaves by it; the thinning, a harvest that loses the
  ## store, carries none in; and the start points release, beyond the seed
  ## brought in, the store leaving by the disturbance and at the end of life.
  p <- landscape_parameters(20, birth_rate = 1, every = 0.25)
  sc <- scenario(p, events = events(
    transition("arrival", 0.1, patch_reset(offspring = 0.05),
                       store = "keep"),
    transition("thinning", 0.1, harvest(fraction = 0.5),
                       store = "lose"),
    stand_replacing(0.05)))
  res <- run(landscape(sc, dispersal = offspring_dispersal(
    dispersed = 0.5, store_lifetime = 10, arrivals = "prescribed")),
    as = trajectory_graph(n_fork_ages = 1, max_depth = 2, prune = 0))
  balance <- store_balance(res, 0.5)
  expect_gt(balance[["thinning"]], 0)
  expect_equal(balance[["carried"]], balance[["arrival"]], tolerance = 1e-4)
  expect_equal(balance[["released"]] - balance[["brought"]],
               balance[["stand-replacing"]] + balance[["max_patch_lifetime"]],
               tolerance = 1e-4)
})
