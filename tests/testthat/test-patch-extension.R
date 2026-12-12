## A running patch extended into the future (DeterministicPatchRunner$extend):
## introductions at later times, with the birth rate over the stretch they close
## appended as segments that are never revised.

extension_runner <- function(model, p, control = Control()) {
  DeterministicPatchRunner(model, environment_type(model))(
    p, Environment(model), empty_events(), control)
}

## The same patch two ways: given every exchange time and the rate over each
## stretch before it runs, and extended one stretch at a time as a grid of
## patches extends it. The first is built with a lifetime of `lifetime` and the
## second with `start_lifetime`, which the extension raises.
two_ways <- function(model, lifetime, dt, rate, start_lifetime = lifetime) {
  p <- landscape_parameters(lifetime, model, birth_rate = 1)
  exchange <- seq(dt, lifetime, by = dt)
  default_times <- p$node_schedule_times[[1]]
  default_times <- default_times[default_times <= start_lifetime]

  q <- p
  q$node_schedule_times <- list(sort(unique(c(default_times, exchange))))
  up_front <- extension_runner(model, q)
  up_front$extend(exchange, list(rate))
  up_front$run()

  r <- p
  r$max_patch_lifetime <- start_lifetime
  r$node_schedule_times <- list(default_times)
  extended <- extension_runner(model, r)
  for (k in seq_along(exchange)) {
    extended$extend(exchange[k], list(rate[k]))
    extended$run_to(exchange[k])
    expect_identical(extended$time, exchange[k])
  }
  extended$run_to(Inf)
  list(up_front = up_front, extended = extended, exchange = exchange)
}

expect_same_run <- function(a, b) {
  expect_true(a$complete)
  expect_true(b$complete)
  expect_identical(b$ode_times, a$ode_times)
  expect_identical(b$ode_step_sizes, a$ode_step_sizes)
  expect_identical(b$patch$ode_state, a$patch$ode_state)
  expect_identical(b$patch$offspring_production, a$patch$offspring_production)
  expect_identical(b$patch$net_reproduction_ratios,
                   a$patch$net_reproduction_ratios)
  expect_identical(b$parameters$node_schedule_times,
                   a$parameters$node_schedule_times)
  expect_identical(b$parameters$max_patch_lifetime,
                   a$parameters$max_patch_lifetime)
  expect_identical(b$birth_rate_appended, a$birth_rate_appended)
}

test_that("a patch extended stretch by stretch is the patch given it all up front", {
  lifetimes <- c(FF16 = 8, K93 = 8, TF24 = 2)
  for (model in names(lifetimes)) {
    ## A rate that steps at every exchange, up and down.
    rate <- rep(c(2, 0.5, 1.25, 0.8), length.out = 2 * lifetimes[[model]])
    x <- two_ways(model, lifetimes[[model]], 0.5, rate)
    expect_same_run(x$up_front, x$extended)
    appended <- x$extended$birth_rate_appended[[1]]
    expect_identical(appended$from, 0)
    expect_identical(appended$to, x$exchange)
    expect_identical(appended$birth_rate, rate)
  }
})

test_that("an extension past the lifetime raises it, as a runner built with it", {
  rate <- rep(c(2, 0.5), 5)
  x <- two_ways("FF16", 5, 0.5, rate, start_lifetime = 2)
  expect_same_run(x$up_front, x$extended)
  expect_identical(x$extended$parameters$max_patch_lifetime, 5)
})

test_that("a run() of an extended runner runs the extended schedule again", {
  x <- two_ways("FF16", 4, 0.5, rep(c(1.5, 0.75), 4))
  state <- x$extended$patch$ode_state
  produced <- x$extended$patch$offspring_production
  x$extended$run()
  expect_identical(x$extended$patch$ode_state, state)
  expect_identical(x$extended$patch$offspring_production, produced)
})

test_that("an appended rate equal to the one it follows changes nothing", {
  p <- landscape_parameters(4, birth_rate = 1.25)
  exchange <- seq(0.5, 4, by = 0.5)
  p$node_schedule_times <- list(sort(unique(c(p$node_schedule_times[[1]],
                                              exchange))))
  plain <- extension_runner("FF16", p)
  plain$run()
  extended <- extension_runner("FF16", p)
  extended$extend(exchange, list(rep(1.25, length(exchange))))
  extended$run()
  expect_identical(extended$patch$ode_state, plain$patch$ode_state)
  expect_identical(extended$patch$offspring_production,
                   plain$patch$offspring_production)
})

test_that("offspring production reads the appended rate at each birth date", {
  ## Under no weighting, offspring production is the trapezium over birth dates
  ## of each cohort's weighted output times the birth rate at its birth date,
  ## and the net reproduction ratio the same without the birth rate. The weight
  ## is the same factor for every cohort, so their ratio is a ratio of
  ## trapeziums of the cohorts' fecundities.
  rate <- c(2, 0.25, 1, 3, 0.5, 1.5, 0.75, 2.5)
  x <- two_ways("FF16", 4, 0.5, rate)
  patch <- x$extended$patch
  sp <- patch$species[[1]]
  t <- sp$node_times
  fecundity <- sp$net_reproduction_ratio_by_node
  ## Left-continuous: a cohort born at an end carries the rate of the stretch it
  ## closes, and the cohort born at the start the rate before the first stretch.
  at <- vapply(t, function(u) {
    if (u <= 0) 1 else rate[min(which(x$exchange >= u))]
  }, numeric(1))
  expect_true(any(t %in% x$exchange))
  expect_equal(patch$offspring_production / patch$net_reproduction_ratios,
               plant:::trapezium(t, fecundity * at) / plant:::trapezium(t, fecundity),
               tolerance = 1e-12)
})

test_that("a runner stopped at an entry stands at its time, its actions not yet applied", {
  p <- landscape_parameters(4, birth_rate = 1)
  p$node_schedule_times <- list(sort(unique(c(p$node_schedule_times[[1]], 2))))
  ev <- events(harvest(time = 2, fraction = 0.5))
  solver <- DeterministicPatchRunner("FF16", "FF16_Env")(
    p, Environment("FF16"), ev, Control())
  solver$run_to(2)
  expect_identical(solver$time, 2)
  expect_false(solver$complete)
  expect_length(solver$event_log$time, 0L)
  ## The cohort the entry introduces is not there yet.
  times <- solver$patch$species[[1]]$node_times
  expect_identical(max(times), max(p$node_schedule_times[[1]][
    p$node_schedule_times[[1]] < 2]))
  ## The next leg takes the entry: the harvest, then the introduction.
  solver$run_to(2 + 1e-9)
  expect_identical(solver$event_log$time, 2)
  expect_true(2 %in% solver$patch$species[[1]]$node_times)
})

test_that("extend() refuses what would revise the past, by name", {
  p <- landscape_parameters(4, birth_rate = 1)
  solver <- extension_runner("FF16", p)
  solver$extend(1, list(2))
  solver$run_to(1)
  expect_error(solver$extend(1, list(1)), "not after the current time")
  expect_error(solver$extend(0.5, list(1)), "not after the current time")
  expect_error(solver$extend(c(2, 1.5), list(c(1, 1))), "strictly increasing")
  expect_error(solver$extend(2, list(c(1, 1))), "1 times")
  expect_error(solver$extend(2, list(1, 1)), "one vector of birth rates per species")
  expect_error(solver$extend(2, list(-1)), "finite and not negative")
  expect_error(solver$extend(2, list(NaN)), "finite and not negative")
  expect_error(solver$extend(numeric(0), list(numeric(0))), "no times")
  ## Appended twice before the patch reaches the first: the second starts where
  ## the first ends, and may not reach back into it.
  solver$extend(3, list(0.5))
  expect_error(solver$extend(2.5, list(1)), "never revised")
  ## Nothing refused was written.
  appended <- solver$birth_rate_appended[[1]]
  expect_identical(appended$to, c(1, 3))
  expect_identical(appended$birth_rate, c(2, 0.5))

  ## The patch-age weighting reads the lifetime.
  q <- landscape_parameters(4, birth_rate = 1)
  q$fitness_weighting <- "patch_age"
  aged <- extension_runner("FF16", q)
  expect_error(aged$extend(5, list(1)), "patch_age")
  aged$extend(3, list(1))

  ## A pinned run's recorded steps end at its lifetime.
  done <- extension_runner("FF16", p)
  done$run()
  pinned <- extension_runner("FF16", pin_steps(done))
  expect_error(pinned$extend(5, list(1)), "pinned to recorded ODE steps")
})

test_that("the stand gradient of an extended run is the extended run's", {
  ## The sweep and the forward walk rebind the strategies, which must carry the
  ## appended rate: without it offspring production's column came out a third
  ## off a difference of the extended run.
  lifetime <- 8
  exchange <- seq(0.5, lifetime - 0.5, by = 0.5)
  rate <- rep(c(4, 1), length.out = length(exchange))
  ctrl <- Control(node_density_coordinate = "birth_date",
                  offspring_height_tol = 1e-12)
  extended_run <- function(lma) {
    p <- testing_parameters("FF16")
    p$max_patch_lifetime <- lifetime
    p <- add_strategies(p, trait_matrix(c(lma, 3), c("lma", "hmat")),
                        birth_rate = 2)
    p$node_schedule_times <- list(sort(unique(c(p$node_schedule_times[[1]],
                                                exchange))))
    r <- DeterministicPatchRunner("FF16", "FF16_Env")(
      p, Environment("FF16"), empty_events(), ctrl)
    r$extend(exchange, list(rate))
    r$keep_states <- TRUE
    r$run()
    r
  }
  lma <- 0.0825
  h <- 1e-4 * lma
  value <- function(r) stand_gradient(r, traits = "1.lma", mode = "reverse")$value
  difference <- (value(extended_run(lma + h)) - value(extended_run(lma - h))) /
    (2 * h)
  r <- extended_run(lma)
  for (mode in c("reverse", "forward")) {
    g <- stand_gradient(r, traits = "1.lma", mode = mode)$gradient[names(difference), 1]
    expect_lt(max(abs(g / difference - 1)), 1e-3, label = mode)
  }
})

test_that("an extension drops the record of the steps a refinement took", {
  p <- landscape_parameters(3, birth_rate = 1)
  solver <- extension_runner("FF16", p)
  solver$refine_schedule()
  expect_gt(length(solver$parameters$ode_times), 0L)
  solver$extend(4, list(1))
  expect_length(solver$parameters$ode_times, 0L)
  expect_length(solver$parameters$ode_step_sizes, 0L)
  ## Its parameters build a runner again, which the record would have pinned
  ## to the run before the extension.
  again <- extension_runner("FF16", solver$parameters)
  expect_identical(again$parameters$max_patch_lifetime, 4)
})

test_that("a held rate carries on past the end of what was appended", {
  ## Extended once and run past its end, the patch holds the last rate; an
  ## extension later starts where the patch stands, and the held rate covers
  ## the stretch between.
  p <- landscape_parameters(4, birth_rate = 1)
  solver <- extension_runner("FF16", p)
  solver$extend(1, list(2))
  solver$run_to(2)
  now <- solver$time
  solver$extend(3, list(0.5))
  appended <- solver$birth_rate_appended[[1]]
  expect_identical(appended$to, c(1, now, 3))
  expect_identical(appended$birth_rate, c(2, 2, 0.5))
})
