# The node census: the terms a census sums, cohort by cohort, and the two ways
# their trait gradient is taken -- the whole table by forward tangents (FF16),
# and any weighted sum of it by one seeded reverse sweep (every census model).
# The two routes referee each other, and a pinned-step central difference of a
# size-class count referees both, including the term through the class edge
# that a cohort-by-cohort test of the edge would miss.
#
# The stands are helper-ff16.R's and helper-tf24.R's.

# The trapezium weights of each row of a node census over its species' birth
# dates; the top layer's weight is one, its density being a count.
node_weights <- function(census) {
  w <- numeric(nrow(census))
  for (i in unique(census$species)) {
    k <- which(census$species == i & census$kind != "top")
    x <- census$birth_date[k]
    w[k] <- c(diff(x) / 2, 0) + c(0, diff(x) / 2)
  }
  w[census$kind == "top"] <- 1
  w
}

# The seed whose weighted sum of the node census is census metric `metric`.
census_seed <- function(census, metric) {
  w <- node_weights(census)
  seed <- cbind(w * census[[metric]], w * census$density)
  colnames(seed) <- c("density", metric)
  seed
}

census_metric_names_ff16 <- c("leaf_area", "mass_above_ground", "area_stem")

# A stand whose cohorts reach the absorbing top layer within its ten years:
# hmat lowered, introduced every half year.
node_layer_stand <- function() {
  p <- add_strategies(testing_parameters("FF16"),
                      trait_matrix(c(0.0825, 3), c("lma", "hmat")), birth_rate = 2)
  p$fitness_weighting <- "none"
  p$max_patch_lifetime <- 10
  p$node_schedule_times <- list(node_schedule_times_periodic(0, 10, 0.5))
  p
}

test_that("the node census sums to the census", {
  # A resident stand, and one under the absorbing top layer, whose layer is a
  # row of its own.
  layer <- run(node_layer_stand(), NULL,
               ff16_referee_control(absorb_epsilon = 0.05),
               record = "states")$solver
  tf24 <- tf24_fitness_stand_run(tf24_fitness_stand_parameters())
  for (solver in list(ff16_stand_run(), layer, tf24)) {
    census <- node_census(solver)
    expect_identical(names(census),
                     c("time", "species", "kind", "birth_date", "density",
                       census_metric_names_ff16, "height", "diameter_stem"))
    expect_identical(sum(census$kind == "boundary"),
                     length(solver$parameters$strategies))
    w <- node_weights(census)
    rebuilt <- vapply(census_metric_names_ff16, function(m) {
      sum(w * census$density * census[[m]])
    }, numeric(1))
    expect_equal(rebuilt, stand_census(solver), tolerance = 1e-13)
    expect_equal(census$diameter_stem, sqrt(4 * census$area_stem / pi),
                 tolerance = 1e-15)
  }
  expect_true(any(node_census(layer)$kind == "top"))
})

test_that("the node Jacobian contracts to the census gradient", {
  solver <- ff16_stand_run()
  traits <- c("1.lma", "1.hmat", "1.omega")
  # Partials, and totals through the FF16 trade-off, which the Jacobian takes
  # through the same chain stand_gradient does.
  for (hyperpar in list(NULL, param_hyperpar(solver$parameters))) {
    g <- node_census_gradient(solver, traits = traits, hyperpar = hyperpar)
    expect_null(g$refusal)
    expect_identical(dimnames(g$gradient),
                     list(NULL, node_census_quantities(g$value), traits))
    s <- stand_gradient(solver, traits = traits, hyperpar = hyperpar,
                        mode = "reverse")
    for (m in census_metric_names_ff16) {
      expect_equal(node_census_chain_rule(g, census_seed(g$value, m)),
                   s$gradient[m, ], tolerance = 1e-12)
    }
  }
})

test_that("a seeded sweep is the Jacobian contracted with its seed", {
  solver <- ff16_stand_run()
  traits <- c("1.lma", "1.hmat", "1.a_f1", "1.S_D")
  g <- node_census_gradient(solver, traits = traits, hyperpar = NULL)
  quantities <- node_census_quantities(g$value)
  set.seed(1)
  seed <- matrix(stats::rnorm(nrow(g$value) * length(quantities)),
                 ncol = length(quantities), dimnames = list(NULL, quantities))
  swept <- node_census_seeded_gradient(solver, seed, traits = traits,
                                       hyperpar = NULL)
  expect_null(swept$refusal)
  expect_identical(names(swept$gradient), traits)
  expect_equal(swept$gradient, node_census_chain_rule(g, seed),
               tolerance = 1e-12)
  # A seed naming some quantities counts the rest as zero.
  part <- seed[, c("density", "diameter_stem")]
  expect_equal(node_census_seeded_gradient(solver, part, traits = traits,
                                           hyperpar = NULL)$gradient,
               node_census_chain_rule(g, part), tolerance = 1e-12)
})

test_that("size classes count every stem once", {
  solver <- ff16_stand_run()
  census <- node_census(solver)
  sc <- size_class_counts(census, c(0, 0.004, 0.008, Inf))
  expect_identical(names(sc$value), c("[0, 0.004)", "[0.004, 0.008)",
                                      "[0.008, Inf)"))
  expect_equal(sum(sc$value), sum(node_weights(census) * census$density),
               tolerance = 1e-14)
  expect_true(all(sc$value > 0))
  # Each seed differentiates its count: moving one row's size or density moves
  # the count by the seed's entry.
  edge_rows <- which(rowSums(abs(sc$seed[[2]][, "diameter_stem", drop = FALSE])) > 0)
  expect_gt(length(edge_rows), 0)
  for (k in edge_rows[1:2]) {
    for (column in c("density", "diameter_stem")) {
      h <- 1e-7 * abs(census[[column]][k])
      at <- function(v) {
        moved <- census
        moved[[column]][k] <- v
        size_class_counts(moved, c(0, 0.004, 0.008, Inf))$value[[2]]
      }
      x <- census[[column]][k]
      expect_equal(unname(sc$seed[[2]][k, column]),
                   (at(x + h) - at(x - h)) / (2 * h),
                   tolerance = 1e-6)
    }
  }
})

test_that("a size-class count's gradient is the run's, edge term included", {
  # A pinned-step central difference of the count referees both routes. lma
  # and hmat move the diameters across the class edges; a_f1 moves the
  # density through reproduction. The edge term is most of the answer: with the
  # sizes' column of the seed set to zero, which is what a test of each cohort
  # against the edge would give, d(count)/d(lma) has the wrong sign.
  solver <- ff16_stand_run()
  breaks <- c(0, 0.005, 0.01, Inf)
  sc <- size_class_counts(node_census(solver), breaks)
  traits <- c("1.lma", "1.hmat", "1.a_f1")
  g <- node_census_gradient(solver, traits = traits, hyperpar = NULL)
  exact <- sapply(sc$seed, function(s) node_census_chain_rule(g, s))
  p <- pin_steps(solver)
  measure <- function(q) {
    size_class_counts(node_census(run(q, NULL, ff16_referee_control())$solver),
                      breaks)$value
  }
  fd <- t(sapply(c("lma", "hmat", "a_f1"), function(name) {
    central_difference(p, 1, name, NULL, measure, rel = 1e-5)
  }))
  scale <- apply(abs(exact), 2, max)
  expect_lt(max(abs(fd - exact) / rep(scale, each = nrow(fd))), 1e-7)
  hard <- sapply(sc$seed, function(s) {
    s[, "diameter_stem"] <- 0
    node_census_chain_rule(g, s)
  })
  expect_true(all(sign(hard["1.lma", 1:2]) != sign(exact["1.lma", 1:2])))
})

test_that("TF24 differentiates a size-class count by its seed", {
  # TF24 has no forward route, so the seed is how it differentiates a summary
  # of the node census; refereed by a pinned-step central difference.
  solver <- tf24_fitness_stand_run(tf24_fitness_stand_parameters())
  census <- node_census(solver)
  # An edge between two cohorts' diameters, where the count is smooth; an edge
  # on a cohort's own diameter is a kink, which a central difference straddles.
  d <- sort(census$diameter_stem[census$kind == "node"])
  mid <- length(d) %/% 2
  breaks <- c(0, (d[mid] + d[mid + 1]) / 2, Inf)
  sc <- size_class_counts(census, breaks)
  traits <- c("1.lma", "1.hmat", "1.vcmax_25")
  swept <- node_census_seeded_gradient(solver, sc$seed[[1]], traits = traits,
                                       hyperpar = NULL)
  expect_null(swept$refusal)
  p <- pin_steps(solver)
  measure <- function(q) {
    size_class_counts(node_census(tf24_fitness_stand_run(q, record = FALSE)),
                      breaks)$value[[1]]
  }
  # Extrapolated over h and 2h: hmat's truncation at a relative step of 1e-5
  # is 9.7e-5, falling as the step's square (9.7e-7 at 1e-6).
  fd <- vapply(c("lma", "hmat", "vcmax_25"), function(name) {
    central_difference(p, 1, name, NULL, measure, rel = 1e-5, richardson = TRUE)
  }, numeric(1))
  expect_lt(max(abs(fd - swept$gradient) / abs(swept$gradient)), 1e-5)
  expect_error(node_census_gradient(solver, traits = "1.lma"),
               "node_census_seeded_gradient")
})

# The reproducing stand with censuses at three and five and a half years, which
# fall between its introductions.
census_ages <- c(3, 5.5)
aged_stand <- function(p = ff16_stand_parameters()) {
  run(p, NULL, ff16_referee_control(), events = events(census(census_ages)),
      record = "states")$solver
}

test_that("a census at a stand age is the stand the run reached there", {
  solver <- aged_stand()
  ages <- c(census_ages, solver$time)
  census <- node_census(solver, ages)
  expect_identical(unique(census$time), ages)
  expect_identical(as.vector(table(census$time[census$kind == "boundary"])),
                   rep(1L, 3))
  # Each age is the state a run stopped there holds, to the bit; the last is
  # the census of the run's end.
  for (age in census_ages) {
    stopped <- run(solver$parameters, NULL, ff16_referee_control(),
                   events = events(census(census_ages)), until = age)$solver
    expect_identical(node_census(stopped), census[census$time == age, ],
                     ignore_attr = TRUE)
  }
  expect_identical(node_census(solver), census[census$time == solver$time, ],
                   ignore_attr = TRUE)
  # An age the run did not land on has no state to read.
  expect_error(node_census(solver, 4.25), "census\\(4.25\\)")
  expect_error(node_census(solver, rev(census_ages)), "increase strictly")
})

test_that("a census event changes nothing but where the run stops", {
  p <- ff16_stand_parameters(lifetime = 3)
  plain <- run(p, NULL, ff16_referee_control())
  # At an introduction the run stops already, so a census there moves nothing.
  at <- p$node_schedule_times[[1]][5]
  same <- run(p, NULL, ff16_referee_control(), events = events(census(at)))
  expect_identical(same$solver$ode_times, plain$solver$ode_times)
  expect_identical(stand_census(same), stand_census(plain))
  expect_identical(same$offspring_production, plain$offspring_production)
  # The stochastic runner lands there and does nothing either.
  q <- ff16_stand_parameters(lifetime = 0.5)
  expect_no_error(run(q, NULL, control(stochastic_patch_area = 1),
                      events = events(census(0.25)), method = "stochastic"))
})

test_that("a census leaves the absorbing layer alone, and one at the end is dropped", {
  # Censuses between introductions are stops the layer must not absorb at.
  # The stops move the adaptive steps, so the stand differs at solver
  # tolerance, not by what extra absorptions would move.
  ctrl <- ff16_referee_control(absorb_epsilon = 0.05)
  plain <- run(node_layer_stand(), NULL, ctrl)$solver
  counted <- run(node_layer_stand(), NULL, ctrl,
                 events = events(census(seq(0.25, 9.75, 0.5))))$solver
  expect_equal(counted$patch$species[[1]]$top_layer$density,
               plain$patch$species[[1]]$top_layer$density, tolerance = 1e-5)
  expect_identical(sum(counted$patch$species[[1]]$retired),
                   sum(plain$patch$species[[1]]$retired))
  # A census at the run's end is the stop the run makes anyway.
  p <- ff16_stand_parameters(lifetime = 3)
  at_end <- run(p, NULL, ff16_referee_control(), events = events(census(3)),
                record = "states")$solver
  expect_identical(at_end$ode_times,
                   run(p, NULL, ff16_referee_control())$solver$ode_times)
  expect_false(any(stand_gradient_refused(
    stand_gradient(at_end, traits = "1.lma", hyperpar = NULL,
                   mode = "reverse"))))
  expect_error(node_census(at_end, 4), "outside the run")
})

test_that("size classes count nothing where nothing grows, and edges are [a, b)", {
  # A second species introduced from year one has no cohorts at half a year,
  # and nothing grows at age zero.
  p <- ff16_stand_parameters(lma = c(0.0825, 0.1), lifetime = 3)
  p$node_schedule_times[[2]] <- p$node_schedule_times[[2]][
    p$node_schedule_times[[2]] >= 1]
  solver <- run(p, NULL, ff16_referee_control(), record = "states")$solver
  ages <- c(0, 0.5, solver$time)
  ages[2] <- p$node_schedule_times[[1]][which.min(abs(
    p$node_schedule_times[[1]] - 0.5))]
  census <- node_census(solver, ages)
  breaks <- c(0, 0.005, Inf)
  expect_identical(unname(size_class_counts(census, breaks, time = 0)$value),
                   c(0, 0))
  young <- size_class_counts(census, breaks, species = 2, time = ages[2])
  expect_identical(unname(young$value), c(0, 0))
  expect_true(all(young$seed[[1]] == 0))
  # A plant exactly on an edge counts in the class the edge opens.
  one <- data.frame(time = 1, species = 1, kind = c("node", "boundary", "top"),
                    birth_date = c(0, 1, NA), density = c(1, 1, 2),
                    diameter_stem = c(0.004, 0.002, 0.005))
  expect_identical(unname(size_class_counts(one, breaks)$value), c(1, 2))
})

test_that("one walk and one sweep serve every stand age", {
  solver <- aged_stand()
  ages <- c(census_ages, solver$time)
  traits <- c("1.lma", "1.hmat", "1.a_f1")
  g <- node_census_gradient(solver, ages, traits = traits, hyperpar = NULL)
  # One walk reading every age is a walk to each.
  for (age in ages) {
    alone <- node_census_gradient(solver, age, traits = traits, hyperpar = NULL)
    expect_identical(alone$gradient,
                     g$gradient[g$value$time == age, , , drop = FALSE])
  }
  quantities <- node_census_quantities(g$value)
  set.seed(2)
  seed <- matrix(stats::rnorm(nrow(g$value) * length(quantities)),
                 ncol = length(quantities), dimnames = list(NULL, quantities))
  swept <- node_census_seeded_gradient(solver, seed, ages, traits = traits,
                                       hyperpar = NULL)
  expect_equal(swept$gradient, node_census_chain_rule(g, seed),
               tolerance = 1e-12)
  # A seed that is zero but at one age is that age's sweep alone.
  first <- g$value$time == census_ages[1]
  expect_equal(node_census_seeded_gradient(solver, seed[first, ], census_ages[1],
                                           traits = traits,
                                           hyperpar = NULL)$gradient,
               node_census_chain_rule(g, seed * first), tolerance = 1e-12)
})

test_that("a loss over class counts at two ages is refereed for TF24", {
  # Calibration's shape: squared misfits of class counts at two inventories,
  # one sweep, against a pinned-step central difference of the same loss.
  p <- tf24_fitness_stand_parameters()
  ev <- events(census(c(2.5, 4.5)))
  ctrl <- Control(node_density_coordinate = "birth_date", ode_tol_rel = 1e-6,
                  ode_tol_abs = 1e-6)
  run_tf24 <- function(q, record = character(0)) {
    run(q, tf24_half_wet_environment(), ctrl, events = ev, record = record)$solver
  }
  solver <- run_tf24(p, "states")
  ages <- c(2.5, 4.5, solver$time)
  breaks <- c(0, 0.005, 0.015, Inf)
  observed <- c(3, 1, 0.1)
  loss <- function(census) {
    sum(vapply(ages, function(a) {
      sum((size_class_counts(census, breaks, time = a)$value - observed)^2)
    }, numeric(1)))
  }
  census <- node_census(solver, ages)
  seed <- 0
  for (a in ages) {
    sc <- size_class_counts(census, breaks, time = a)
    for (k in seq_along(sc$value)) {
      seed <- seed + 2 * (sc$value[[k]] - observed[[k]]) * sc$seed[[k]]
    }
  }
  traits <- c("1.lma", "1.hmat", "1.vcmax_25")
  swept <- node_census_seeded_gradient(solver, seed, ages, traits = traits,
                                       hyperpar = NULL)
  expect_null(swept$refusal)
  q <- pin_steps(solver)
  fd <- vapply(c("lma", "hmat", "vcmax_25"), function(name) {
    central_difference(q, 1, name, NULL,
                       function(r) loss(node_census(run_tf24(r, "states"), ages)),
                       rel = 1e-5)
  }, numeric(1))
  expect_lt(max(abs(fd - swept$gradient) / abs(swept$gradient)), 1e-5)
})

test_that("node census entry points refuse what they cannot answer", {
  solver <- ff16_stand_run(ff16_stand_parameters(lifetime = 3))
  census <- node_census(solver)
  good <- cbind(density = rep(1, nrow(census)))
  expect_error(node_census_seeded_gradient(solver, good[-1, , drop = FALSE]),
               "rows")
  expect_error(node_census_seeded_gradient(solver, unname(good)),
               "column names")
  expect_error(node_census_seeded_gradient(solver, cbind(diameter = good[, 1])),
               "not diameter")
  expect_error(node_census_seeded_gradient(solver, good * NA_real_), "finite")
  expect_error(node_census_seeded_gradient(solver, good, traits = "lma"),
               "species index")
  expect_error(node_census_gradient(solver, traits = "1.eta"),
               "No gradient exists")
  expect_error(size_class_counts(census, c(0.01, 0)), "increasing")
  expect_error(size_class_counts(census, c(0, 1), by = "birth_date"),
               "one quantity")
  expect_error(size_class_counts(census, c(0, 1), time = 99), "stand ages")
  # An introduction is a time the run lands on without a census event.
  introduced <- solver$parameters$node_schedule_times[[1]][10]
  two <- node_census(solver, c(introduced, solver$time))
  expect_error(size_class_counts(two, c(0, 1)), "name one with `time`")
  expect_error(node_census_seeded_gradient(solver, good,
                                           times = c(introduced, solver$time)),
               "rows")
  height <- ff16_stand_run(ff16_stand_parameters(lifetime = 2), ctrl = Control())
  expect_error(node_census(height), "birth-date")
})
