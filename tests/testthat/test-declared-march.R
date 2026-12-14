## The declared graph marched forward in calendar time: the renewal equation
## solved as cohorts of patches by start date.

constant_trajectory <- function(ages = seq(0, 400, by = 0.05), ...) {
  data.frame(age = ages, ...)
}

markov <- function(r1, r2 = 0.05) {
  list(plant:::transition("A to B", r1, to = "B", from = "A"),
       plant:::transition("B to A", r2, to = "A", from = "B"))
}

test_that("a march from the stationary landscape stays there", {
  census <- list(A = constant_trajectory(), B = constant_trajectory())
  m <- plant:::declared_march_solve(census, markov(0.2), time_step = 1,
                                    until = 30)
  ## The stationary inflows are an exact fixed point of the march, and
  ## patches are conserved to rounding.
  expect_lt(max(abs(sweep(m$inflow, 2L, m$inflow[1L, ]))), 1e-14)
  expect_equal(rowSums(m$share), rep(1, 31), tolerance = 1e-12)
  ## The share is a snapshot, which differs from the stationary solve's mean
  ## over a trajectory by the midpoint rule on the march's step.
  st <- plant:::declared_solve(census, markov(0.2))
  expect_equal(m$share[[31, "A"]], st$share[["A"]], tolerance = 2e-3)
})

test_that("a march from one start point follows the Markov chain's transient", {
  ## With every patch in A at time 0, p_A(t) = pi + (1 - pi) exp(-(r1 + r2) t);
  ## the march's error falls fourfold as its step halves.
  r1 <- 0.2
  r2 <- 0.05
  census <- list(A = constant_trajectory(), B = constant_trajectory())
  exact <- function(t) r2 / (r1 + r2) + r1 / (r1 + r2) * exp(-(r1 + r2) * t)
  err <- vapply(c(1, 0.5), function(dt) {
    m <- plant:::declared_march_solve(census, markov(r1, r2), time_step = dt,
                                      until = 20, initial = c(A = 1))
    expect_equal(rowSums(m$share), rep(1, nrow(m$share)), tolerance = 1e-12)
    max(abs(m$share[, "A"] - exact(m$time)))
  }, numeric(1))
  expect_lt(err[[1]], 1e-3)
  expect_equal(err[[1]] / err[[2]], 4, tolerance = 0.05)
})

test_that("a hazard in calendar time is read at each cohort's date", {
  ## A to B at r1 (1 + 0.05 t): the share of A against the ODE
  ## dp/dt = -r1(t) p + r2 (1 - p), from the stationary share at r1(0).
  r1 <- 0.2
  r2 <- 0.05
  tr <- list(plant:::transition("A to B", plant:::hazard_age(
               function(age, time) r1 * (1 + 0.05 * time)), to = "B", from = "A"),
             plant:::transition("B to A", r2, to = "A", from = "B"))
  census <- list(A = constant_trajectory(), B = constant_trajectory())
  m <- plant:::declared_march_solve(census, tr, time_step = 0.5, until = 20)
  p <- r2 / (r1 + r2)
  h <- 1e-3
  for (t in seq(0, 20 - h / 2, by = h)) {
    f <- function(t, p) -r1 * (1 + 0.05 * t) * p + r2 * (1 - p)
    k1 <- f(t, p); k2 <- f(t + h / 2, p + h / 2 * k1)
    k3 <- f(t + h / 2, p + h / 2 * k2); k4 <- f(t + h, p + h * k3)
    p <- p + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
  }
  expect_equal(m$share[[nrow(m$share), "A"]], p, tolerance = 2e-3)
  expect_lt(abs(m$share[nrow(m$share), "A"] - p), 2e-4)
})

test_that("a fork under a changing hazard is exact for each start date", {
  ## The event's rate is lambda(t) = 0.1 (1 + 0.02 t), split at x = 2.3 along
  ## a trajectory where x is the age: a cohort started at tau leaves by the
  ## early branch with probability 1 - exp(-int_0^2.3 lambda(tau + a) da).
  lambda <- function(age, time) 0.1 * (1 + 0.02 * time)
  d <- constant_trajectory(ages = seq(0, 60, by = 1))
  d$x <- d$age
  fire <- plant:::hazard_age(lambda)
  tr <- list(plant:::transition("early", plant:::hazard_gated(fire, "x", 2.3,
                                                             "below", max = 1),
                                to = "A"),
             plant:::transition("late", plant:::hazard_gated(fire, "x", 2.3,
                                                            "above", max = 1),
                                to = "A"))
  m <- plant:::declared_march_solve(list(A = d), tr, time_step = 0.7,
                                    until = 7, initial = c(A = 1))
  early <- m$branches[m$branches$transition == "early" &
                        m$branches$start_date >= 0, ]
  tau <- early$start_date
  H <- 0.1 * (2.3 + 0.02 * (tau * 2.3 + 2.3^2 / 2))
  expect_equal(early$probability, 1 - exp(-H), tolerance = 1e-12)
})

test_that("hazards in calendar time are drawn from a trajectory's start", {
  ## lambda = 0.1 + 0.01 t from t0 = 10: H(a) = (0.1 + 0.1) a + 0.005 a^2.
  h <- plant:::hazard_age(function(age, time) 0.1 + 0.01 * time)
  e <- 0.7
  a <- plant:::hazard_inverse(h, e, 100, t0 = 10)
  expect_equal(a, (-0.2 + sqrt(0.04 + 4 * 0.005 * e)) / (2 * 0.005),
               tolerance = 1e-8)
  expect_equal(plant:::hazard_rate(h, data.frame(age = 2, time = 12)), 0.22)
})

test_that("a march runs a landscape, and runs at start dates repeat it", {
  p <- testing_parameters("FF16")
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 20)
  p$fitness_weighting <- "none"
  fire <- plant:::hazard_age(function(age, time) 0.02 * (1 + 0.01 * time))
  sc <- scenario(p, control = control(node_density_coordinate = "birth_date"),
                 events = events(plant:::transition("fire", fire, to = "bare")))
  land <- landscape(sc, seed = prescribed_seed())
  graph <- function(...) {
    plant:::trajectory_graph(start_points = list(bare = 0), ...)
  }
  a <- run(land, as = graph(time_step = 2), until = 20)
  expect_s3_class(a, "plant_declared_march")
  expect_identical(a$rung, "A")
  expect_identical(a$cost$trajectories, 1L)
  expect_equal(unname(a$share[, "bare"]), rep(1, 11), tolerance = 1e-12)
  ## The stationary graph at time 0 is the march's start: a constant hazard
  ## gives the same inflow to within the march's step.
  st <- run(land, as = graph())
  expect_equal(a$inflow[[1L, "bare"]], st$start_points$inflow, tolerance = 1e-2)
  ## Under constant drivers, runs at start dates 50 years apart interpolated
  ## at fixed age repeat the one run.
  b <- run(land, as = graph(time_step = 2, start_dates = 50), until = 20)
  expect_identical(b$rung, "B")
  expect_gt(b$cost$trajectories, 1L)
  expect_equal(b$inflow, a$inflow, tolerance = 1e-8)
  expect_equal(b$offspring_production, a$offspring_production,
               tolerance = 1e-8)
  shares <- plant:::class_shares(a, function(d) ifelse(d$age < 10, "young",
                                                       "old"))
  expect_equal(as.numeric(tapply(shares$share, shares$time, sum)),
               rep(1, 11), tolerance = 1e-12)
})

test_that("what a march refuses", {
  p <- testing_parameters("FF16")
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 20)
  p$fitness_weighting <- "none"
  timed <- plant:::hazard_age(function(age, time) 0.02 + 0 * time)
  sc <- scenario(p, events = events(plant:::transition("fire", timed,
                                                       to = "bare")))
  expect_error(run(landscape(sc, seed = prescribed_seed()),
                   as = plant:::trajectory_graph(), until = 10),
               "emergent graph solves the stationary landscape")
  expect_error(run(landscape(sc, seed = prescribed_seed()),
                   as = plant:::trajectory_graph()),
               "has a hazard in calendar time")
  expect_error(run(landscape(sc),
                   as = plant:::trajectory_graph(start_points = list(bare = 0)),
                   until = 10),
               "prescribed seed rain")
  expect_error(plant:::trajectory_graph(time_step = 2), "for a declared graph")
  census <- list(A = constant_trajectory(), B = constant_trajectory())
  expect_error(plant:::declared_march_solve(census, markov(0.2),
                                            time_step = 3, until = 10),
               "whole number of steps")
  expect_error(plant:::declared_march_solve(census, markov(0.2),
                                            time_step = 1, until = 10,
                                            initial = c(A = 0.5)),
               "summing to one")
})
