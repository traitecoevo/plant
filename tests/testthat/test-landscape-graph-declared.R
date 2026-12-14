## The declared trajectory graph: start points and destinations named by the
## user, nothing discovered or merged. Solved for the stationary landscape,
## then marched forward in calendar time, the renewal equation solved as
## cohorts of patches by start date.

## A trajectory along which nothing changes, over `ages`, with the columns
## given.
constant_trajectory <- function(ages = seq(0, 400, by = 0.05), ...) {
  data.frame(age = ages, ...)
}

## Two start points, A and B, with a transition each way at constant rates.
markov <- function(r1, r2 = 0.05) {
  list(plant:::transition("A to B", r1, to = "B", from = "A"),
       plant:::transition("B to A", r2, to = "A", from = "B"))
}

test_that("a two-class Markov chain is a graph of constant trajectories", {
  ## A to B at r1, B to A at r2: the stationary share of A is r2 / (r1 + r2).
  r1 <- 0.2
  r2 <- 0.05
  tr <- list(plant:::transition("A to B", r1, to = "B", from = "A"),
             plant:::transition("B to A", r2, to = "A", from = "B"))
  g <- plant:::declared_solve(list(A = constant_trajectory(),
                                   B = constant_trajectory()), tr)
  expect_equal(g$share[["A"]], r2 / (r1 + r2), tolerance = 1e-5)
  expect_equal(sum(g$share), 1, tolerance = 1e-12)
  expect_equal(unname(rowSums(g$P)), c(1, 1), tolerance = 1e-12)
  ## Residence in each class is exponential, so its mean is 1 / rate.
  expect_equal(g$mass[["A"]], 1 / r1, tolerance = 1e-4)
})

test_that("Levins' metapopulation is a graph whose hazard reads the landscape", {
  ## Occupied patches go extinct at e; empty ones are colonised at c p, where
  ## p is the share occupied. Iterated on p, the graph finds p = 1 - e / c.
  e <- 0.1
  c <- 0.4
  p <- 0.5
  for (it in 1:200) {
    tr <- list(plant:::transition("extinction", e, to = "empty",
                                  from = "occupied"),
               plant:::transition("colonisation", c * p, to = "occupied",
                                  from = "empty"))
    g <- plant:::declared_solve(list(empty = constant_trajectory(),
                                     occupied = constant_trajectory()), tr)
    p <- g$share[["occupied"]]
  }
  expect_equal(p, 1 - e / c, tolerance = 1e-5)
})

test_that("a gate's crossing is placed between entries, not at them", {
  ## A rate of 1 while x < 2.3, with x = age on entries a whole year apart:
  ## the crossing is found at 2.3, and the cumulative hazard there is 2.3
  ## exactly, whereas the trapezium on the entries puts it half an interval
  ## out.
  d <- data.frame(age = 0:6, x = 0:6)
  gated <- plant:::transition("fork", plant:::hazard_gated(1, "x", 2.3),
                              to = "A")
  expect_equal(plant:::gate_crossings(gated, d), 2.3)
  at <- sort(c(d$age, 2.3))
  H <- plant:::declared_cumulative(gated, d, at)
  expect_equal(H[length(H)], 2.3, tolerance = 1e-12)
  plain <- plant:::transition("fork", plant:::hazard_state(
    function(s) 1 * (s$x < 2.3), 1), to = "A")
  expect_equal(plant:::declared_cumulative(plain, d)[nrow(d)], 2.5)
  ## The two branches of a fork divide the event's hazard between them.
  above <- plant:::transition("on", plant:::hazard_gated(1, "x", 2.3, "above"),
                              to = "B")
  expect_equal(H + plant:::declared_cumulative(above, d, at), at,
               tolerance = 1e-12)
})

test_that("a fork's probability is exact wherever the entries fall", {
  ## The same event at rate 1 forks to A before x reaches 2.3 and to B after:
  ## the probability of A is 1 - exp(-2.3), on entries a year apart and on a
  ## single interval holding the crossing, because the trajectory is solved
  ## with the crossing as an entry of its own.
  fork <- list(
    plant:::transition("early", plant:::hazard_gated(1, "x", 2.3), to = "A"),
    plant:::transition("late", plant:::hazard_gated(1, "x", 2.3, "above"),
                       to = "B"))
  for (ages in list(0:20, c(0, 20))) {
    d <- data.frame(age = ages, x = ages)
    g <- plant:::declared_solve(list(A = d, B = d), fork)
    early <- g$arrows$from == "A" & g$arrows$transition == "early"
    expect_equal(g$arrows$probability[early], 1 - exp(-2.3), tolerance = 1e-12)
    expect_equal(sum(g$P["A", ]), 1, tolerance = 1e-12)
  }
})

test_that("the seed a released store brings is its mean where patches leave", {
  ## A store growing as the age, released by a constant hazard r back to
  ## the same start point: the mean store released is the mean age at which
  ## patches leave, 1 / r, over a trajectory long enough to end.
  r <- 0.1
  d <- data.frame(age = seq(0, 300, by = 0.01))
  d$store_1 <- d$age
  disturbance <- plant:::transition("disturbance", r, to = "A")
  g <- plant:::declared_solve(list(A = d), list(disturbance))
  g$census <- list(A = d)
  released <- plant:::declared_released(g, list(disturbance), 1L)
  expect_equal(released[["A", 1]], 1 / r, tolerance = 1e-6)
})

test_that("a gated hazard is a state hazard to the other solvers", {
  h <- plant:::hazard_gated(plant:::hazard_weibull(30, 2), "store_1", 1,
                            max = 1)
  expect_identical(h$kind, "state")
  s <- data.frame(age = c(5, 5), store_1 = c(0.5, 2))
  expect_equal(plant:::hazard_rate(h, s),
               c(plant:::weibull_at(h$gate$hazard, "rate", 5), 0))
  expect_error(plant:::hazard_gated(plant:::hazard_age(function(a) a), "x", 1),
               "needs `max`")
})

test_that("one start point with a Weibull hazard is plant's patch-age run", {
  ## As the emergent graph's test of the same case: the two differ by the
  ## survival beyond max_patch_lifetime and by the trapezium in survival
  ## over the recorded entries, small with introductions 0.25 years apart.
  p <- testing_parameters("FF16")
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 20)
  p$node_schedule_times <- list(sort(unique(c(
    p$node_schedule_times[[1]], seq(0, p$max_patch_lifetime - 1e-9,
                                    by = 0.25)))))
  ctrl <- control(node_density_coordinate = "birth_date")
  ref <- run(scenario(p, control = ctrl))
  regime <- Weibull_Disturbance_Regime(p$max_patch_lifetime)
  q <- p
  q$fitness_weighting <- "none"
  sc <- scenario(q, control = ctrl, events = events(plant:::transition(
    "stand-replacing", plant:::hazard_weibull(regime$mean_interval(), 2),
    to = "bare")))
  res <- run(landscape(sc, dispersal = prescribed_arrivals()),
             as = plant:::declared_graph(start_points = list(bare = 0)))
  expect_s3_class(res, "plant_declared_graph")
  expect_equal(res$offspring_production, ref$offspring_production,
               tolerance = 6e-5)
  expect_equal(res$max_patch_lifetime_share,
               regime$pr_survival(p$max_patch_lifetime), tolerance = 1e-12)
  expect_identical(res$cost$trajectories, 1L)
})

test_that("a declared graph refuses what it cannot place", {
  sc <- landscape_scenario(landscape_parameters(10), stand_replacing(0.2))
  land <- landscape(sc, dispersal = prescribed_arrivals())
  expect_error(run(land, as = plant:::declared_graph(
    start_points = list(bare = 0))), "names none")
  sc <- landscape_scenario(landscape_parameters(10),
                           stand_replacing(0.2, to = "elsewhere"))
  expect_error(run(landscape(sc, dispersal = prescribed_arrivals()),
                   as = plant:::declared_graph(start_points = list(bare = 0))),
               "not a declared start point")
  sc <- landscape_scenario(landscape_parameters(10),
                           stand_replacing(0.2, to = "bare"))
  expect_error(run(landscape(sc, dispersal = prescribed_arrivals()),
                   as = plant:::declared_graph(start_points = list(bare = 0),
                                               end = c(bare = "nowhere"))),
               "`end` names \"nowhere\"")
  ## A declared graph discovers and merges nothing, so takes none of the
  ## emergent graph's settings, and the emergent graph none of its own.
  expect_error(plant:::declared_graph(start_points = list(bare = 0),
                                      n_fork_ages = 4), "unused argument")
  expect_error(plant:::declared_graph(start_points = list(0)), "named once")
  expect_error(plant:::declared_graph(), "named once")
  expect_error(plant:::trajectory_graph(end = c(a = "b")), "unused argument")
  expect_s3_class(plant:::declared_graph(list(bare = 0)), "plant_graph_settings")
  sc <- landscape_scenario(landscape_parameters(10), plant:::transition(
    "partial", 0.1, harvest(fraction = 0.5, size_max = 2), to = "bare"))
  expect_error(run(landscape(sc, dispersal = prescribed_arrivals()),
                   as = plant:::declared_graph(start_points = list(bare = 0))),
               "other than as bare ground")
})

test_that("a seeder returns by arrival, and the released seed is reported", {
  ## The helper's seeder, with every transition given a destination: a
  ## disturbance that loses the store leads to bare ground with no seeder,
  ## and an arrival while the seeder is absent brings 2 seeds per unit area.
  p <- landscape_parameters(20, birth_rate = 0, every = 0.25)
  tr <- list(
    plant:::transition("arrival", plant:::hazard_state(function(s) {
      0.2 * (s$density_1 == 0)
    }, 0.2), plant:::patch_reset(offspring = 2), to = "seeded"),
    plant:::transition("disturbance", 0.3, store = "lose", to = "bare"))
  land <- landscape(scenario(p, events = do.call(events, tr)),
                    dispersal = plant:::offspring_dispersal(dispersed = 0.5,
                                                 store_lifetime = 10,
                                                 release_period = 0.1,
                                                 arrivals = "prescribed"))
  g <- run(land, as = plant:::declared_graph(
    start_points = list(bare = 0, seeded = 2)))
  sp <- g$start_points
  expect_equal(sum(sp$share), 1, tolerance = 1e-12)
  ## Nearly all that enters "seeded" is the arrival's 2 seeds; the rest is
  ## the few stands reaching max_patch_lifetime, whose smaller store is
  ## released there. A lost store releases nothing into "bare".
  expect_equal(sp$released_1[sp$start_point == "seeded"], 2, tolerance = 5e-3)
  expect_lt(sp$released_1[sp$start_point == "seeded"], 2)
  expect_equal(sp$released_1[sp$start_point == "bare"], 0)
  ## The seeder is absent on a seeded trajectory only in its first interval,
  ## before the release establishes, so seed arrives there again but rarely.
  arrows <- g$transitions
  expect_lt(arrows$probability[arrows$from == "seeded" &
                                 arrows$transition == "arrival"], 0.03)
  ## The same landscape as finite patches, which make start points from the
  ## outcomes, gives the same share on the seeded trajectory.
  set.seed(1)
  fp <- run(arrival_landscape(0.5, n = 40), as = "patches", until = 400)
  seeded <- landscape_class_shares(fp, function(d) ifelse(d$density_1 > 0, "seeded",
                                                "bare"))
  expect_equal(seeded$share[seeded$class == "seeded"],
               sp$share[sp$start_point == "seeded"], tolerance = 0.1)
})

test_that("closed seed rain settles where the emergent graph's does", {
  ## One start point and a constant stand-replacing hazard, closed: both
  ## graphs run the same trajectory to the same fixed point in seed rain.
  ## The scenario of the emergent graph's own test of closed seed rain.
  emergent <- run(landscape(landscape_scenario(
    landscape_parameters(), stand_replacing(), coordinate = "birth_date")),
    as = "graph")
  declared <- run(landscape(landscape_scenario(
    landscape_parameters(), stand_replacing(to = "bare"),
    coordinate = "birth_date")),
    as = plant:::declared_graph(start_points = list(bare = 0)))
  expect_true(declared$fixed_point$converged)
  expect_equal(declared$birth_rate, emergent$birth_rate, tolerance = 1e-3)
  expect_equal(declared$offspring_production, emergent$offspring_production,
               tolerance = 1e-3)
})

test_that("class shares of a declared graph sum to its shares", {
  sc <- landscape_scenario(landscape_parameters(10),
                           stand_replacing(0.2, to = "bare"))
  g <- run(landscape(sc, dispersal = prescribed_arrivals()),
           as = plant:::declared_graph(start_points = list(bare = 0)))
  cs <- landscape_class_shares(g, function(d) ifelse(d$age < 3, "young", "old"))
  expect_equal(sum(cs$share), 1, tolerance = 1e-12)
  ## Leaving at a constant 0.2 per year over a lifetime of 10 years, the
  ## stationary ages fall as exp(-0.2 a) on [0, 10], so a stand is younger
  ## than 3 with probability (1 - exp(-0.6)) / (1 - exp(-2)).
  expect_equal(cs$share[cs$class == "young"],
               (1 - exp(-0.6)) / (1 - exp(-2)), tolerance = 1e-3)
  expect_error(landscape_class_shares(g, function(d) "young"), "one label per row")
  expect_error(landscape_class_shares(g, function(d) rep("a", nrow(d)), by_time = TRUE),
               "takes no `window` or `by_time`")
})

## ---- the march --------------------------------------------------------------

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
  disturbance <- plant:::hazard_age(lambda)
  tr <- list(plant:::transition("early", plant:::hazard_gated(disturbance, "x", 2.3,
                                                             "below", max = 1),
                                to = "A"),
             plant:::transition("late", plant:::hazard_gated(disturbance, "x", 2.3,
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
  disturbance <- plant:::hazard_age(function(age, time) 0.02 * (1 + 0.01 * time))
  sc <- scenario(p, control = control(node_density_coordinate = "birth_date"),
                 events = events(plant:::transition("disturbance", disturbance, to = "bare")))
  land <- landscape(sc, dispersal = prescribed_arrivals())
  graph <- function(...) {
    plant:::declared_graph(start_points = list(bare = 0), ...)
  }
  a <- run(land, as = graph(time_step = 2), until = 20)
  expect_s3_class(a, "plant_declared_march")
  expect_false(a$run_at_start_dates)
  expect_identical(a$cost$trajectories, 1L)
  expect_equal(unname(a$share[, "bare"]), rep(1, 11), tolerance = 1e-12)
  ## The stationary graph at time 0 is the march's start: a constant hazard
  ## gives the same inflow to within the march's step.
  st <- run(land, as = graph())
  expect_equal(a$inflow[[1L, "bare"]], st$start_points$inflow, tolerance = 1e-2)
  ## Under constant drivers, runs at start dates 50 years apart interpolated
  ## at fixed age repeat the one run.
  b <- run(land, as = graph(time_step = 2, start_dates = 50), until = 20)
  expect_true(b$run_at_start_dates)
  expect_gt(b$cost$trajectories, 1L)
  expect_equal(b$inflow, a$inflow, tolerance = 1e-8)
  expect_equal(b$offspring_production, a$offspring_production,
               tolerance = 1e-8)
  shares <- plant:::landscape_class_shares(a, function(d) ifelse(d$age < 10, "young",
                                                       "old"))
  expect_equal(as.numeric(tapply(shares$share, shares$time, sum)),
               rep(1, 11), tolerance = 1e-12)
})

test_that("a gated fork on short trajectories stays stationary", {
  ## Trajectories shorter than many steps, a fork gated on the age-like
  ## column x, and the forced return at the end: the stationary inflows are a
  ## fixed point of the march. The same hazard given in calendar time, which
  ## draws each cohort's table afresh, agrees with the tables cohorts share.
  d <- constant_trajectory(ages = seq(0, 6, by = 0.1))
  d$x <- d$age
  b <- constant_trajectory(ages = seq(0, 4, by = 0.1))
  fork <- function(disturbance) {
    list(plant:::transition("early", plant:::hazard_gated(disturbance, "x", 2.3,
                                                         "below", max = 1),
                            to = "B", from = "A"),
         plant:::transition("late", plant:::hazard_gated(disturbance, "x", 2.3,
                                                        "above", max = 1),
                            to = "A", from = "A"))
  }
  shared <- plant:::declared_march_solve(
    list(A = d, B = b), fork(plant:::hazard_age(function(age) 0.3 + 0 * age)),
    time_step = 0.5, until = 15)
  expect_lt(max(abs(sweep(shared$inflow, 2L, shared$inflow[1L, ]))), 1e-14)
  expect_equal(rowSums(shared$share), rep(1, 31), tolerance = 1e-12)
  fresh <- plant:::declared_march_solve(
    list(A = d, B = b),
    fork(plant:::hazard_age(function(age, time) 0.3 + 0 * time)),
    time_step = 0.5, until = 15)
  expect_equal(fresh$inflow, shared$inflow, tolerance = 1e-10)
  expect_equal(fresh$share, shared$share, tolerance = 1e-10)
})

test_that("a hazard reads calendar time only through an argument for it", {
  expect_false(plant:::is_timed_hazard(plant:::hazard_age(function(age) 0.1 + 0 * age)))
  expect_false(plant:::is_timed_hazard(plant:::hazard_age(
    function(age, k = 2) 0.01 * age^k)))
  expect_true(plant:::is_timed_hazard(plant:::hazard_age(function(a, t) 0.1 + 0 * a)))
  expect_true(plant:::is_timed_hazard(plant:::hazard_age(
    function(age, time = 0) 0.1 + 0 * age)))
})

test_that("runs at start dates are read between dates at a fixed age", {
  lo <- data.frame(age = 0:3, x = 1, n = c(0, 1, 2, 3))
  hi <- data.frame(age = 0:3, x = 3, n = c(0, 2, 4, 6))
  census <- list(start_dates = c(0, 10), runs = list(lo, hi))
  mid <- plant:::census_at(census, 2.5, TRUE)
  expect_equal(mid$x, rep(1.5, 4))
  expect_equal(mid$n, c(0, 1.25, 2.5, 3.75))
  expect_identical(mid$age, lo$age)
  expect_identical(plant:::census_at(census, -5, TRUE)$x, lo$x)
  expect_identical(plant:::census_at(census, 15, TRUE)$x, hi$x)
  expect_identical(plant:::census_at(lo, 2.5, FALSE), lo)
  census$runs[[2L]]$age <- census$runs[[2L]]$age * 1.01
  expect_error(plant:::census_at(census, 2.5, TRUE), "different ages")
})

test_that("a march shifts the drivers' series with its calendar", {
  x <- c(-400, 0, seq(10, 300, by = 10))
  y <- ifelse(x <= 0, 1, 1 - 0.4 * pmin(x / 100, 1))
  env <- TF24_Environment()
  env$extrinsic_drivers_set_variable("rainfall", x, y)
  shifted <- plant:::declared_shifted(list(env = env), 50, -100, 250)
  expect_equal(shifted$env$drivers$rainfall$x, x + 50)
  expect_equal(shifted$env$drivers$rainfall$y, y)
  expect_error(plant:::declared_shifted(list(env = env), 50, -500, 250),
               "is given from -400 to 300")
  expect_error(plant:::declared_shifted(list(env = env), 50, -100, 350),
               "is given from -400 to 300")
  env$extrinsic_drivers_set_variable("rainfall", x, ifelse(x < 0, 0.9, y))
  expect_error(plant:::declared_shifted(list(env = env), 50, -100, 250),
               "one value up to time 0")
  env$extrinsic_drivers_set_variable("rainfall", x[-2], y[-2])
  expect_error(plant:::declared_shifted(list(env = env), 50, -100, 250),
               "with a point at 0")
})

test_that("what a march refuses", {
  p <- testing_parameters("FF16")
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 20)
  p$fitness_weighting <- "none"
  timed <- plant:::hazard_age(function(age, time) 0.02 + 0 * time)
  sc <- scenario(p, events = events(plant:::transition("disturbance", timed,
                                                       to = "bare")))
  expect_error(run(landscape(sc, dispersal = prescribed_arrivals()),
                   as = plant:::trajectory_graph(), until = 10),
               "emergent graph solves the stationary landscape")
  expect_error(run(landscape(sc, dispersal = prescribed_arrivals()),
                   as = plant:::trajectory_graph()),
               "has a hazard in calendar time")
  expect_error(run(landscape(sc),
                   as = plant:::declared_graph(start_points = list(bare = 0)),
                   until = 10),
               "prescribed seed rain")
  expect_error(plant:::trajectory_graph(time_step = 2), "unused argument")
  census <- list(A = constant_trajectory(), B = constant_trajectory())
  expect_error(plant:::declared_march_solve(census, markov(0.2),
                                            time_step = 3, until = 10),
               "whole number of steps")
  expect_error(plant:::declared_march_solve(census, markov(0.2),
                                            time_step = 1, until = 10,
                                            initial = c(A = 0.5)),
               "summing to one")
})
