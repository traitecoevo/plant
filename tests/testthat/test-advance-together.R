## Several patch engines advanced to one calendar time together
## (advance_together()), as a grid of patches steps between exchanges of seed.

## `n` one-species engines of `model`, each with its own trait and birth rate,
## run unweighted for `lifetime` years and started at 0.
grid_engines <- function(model, n, lifetime, threads = 1L, control = Control(),
                         collect = FALSE) {
  lapply(seq_len(n), function(j) {
    p <- landscape_parameters(lifetime, model, birth_rate = j,
                              scale = 0.9 + 0.05 * j)
    e <- PatchEngine(model, environment_type(model))(
      p, Environment(model), empty_events(), control, 1, Inf, 0.1, 1e-6, 1e-9)
    e$steps <- collect
    e$threads <- threads
    e$start(0, 0, 0, j, numeric(0), "")
    e
  })
}

## Engine j's seed rain over the stretch to the k-th exchange time.
grid_rate <- function(j, k) 1 + ((j + k) %% 3) / 2

## Each engine given its own seed rain to every exchange time, then all of
## them advanced there by `advance`.
step_grid <- function(engines, exchange, advance) {
  for (k in seq_along(exchange)) {
    for (j in seq_along(engines)) {
      engines[[j]]$extend(exchange[k], grid_rate(j, k), numeric(0), FALSE)
    }
    advance(engines, exchange[k])
  }
  engines
}

one_after_another <- function(engines, time) {
  for (e in engines) {
    expect_identical(e$advance(time, FALSE), "arrived")
  }
}

## The engines taken to `time` together, with no seed rain set on the way.
advance <- function(engines, time, patch_threads) {
  engines[[1]]$advance_together(engines, time, list(), list(), FALSE,
                                logical(0), patch_threads)
}

together <- function(patch_threads) {
  function(engines, time) {
    out <- advance(engines, time, patch_threads)
    expect_true(all(out$advanced))
    expect_identical(out$rows, lapply(engines, function(e) e$row(e$rows)))
  }
}

grid_result <- function(engines) {
  lapply(engines, function(e) {
    list(time = e$time, complete = e$complete,
         ode_times = e$runner(FALSE)$ode_times,
         state = e$patch$ode_state,
         offspring = e$patch$offspring_production,
         ratios = e$patch$net_reproduction_ratios,
         census = e$census)
  })
}

test_that("engines advanced together are engines advanced one after another", {
  exchange <- seq(0.5, 5, by = 0.5)
  reference <- grid_result(step_grid(grid_engines("FF16", 5, 5), exchange,
                                     one_after_another))
  ## Each stands at the last exchange, its entry not yet taken, with a census
  ## row at its start and at every exchange.
  expect_identical(vapply(reference, `[[`, numeric(1), "time"), rep(5, 5))
  expect_identical(nrow(reference[[1]]$census), length(exchange) + 1L)
  ## 1 is the loop on R's thread; -3 deals the engines over three slots on it,
  ## the last first; 2 and 4 are threads.
  for (patch_threads in c(1L, 2L, 4L, -3L)) {
    got <- grid_result(step_grid(grid_engines("FF16", 5, 5), exchange,
                                 together(patch_threads)))
    expect_identical(got, reference, info = paste("patch_threads", patch_threads))
  }
})

test_that("K93 engines advanced on threads are the same engines advanced in turn", {
  exchange <- seq(0.5, 4, by = 0.5)
  reference <- grid_result(step_grid(grid_engines("K93", 3, 4), exchange,
                                     one_after_another))
  got <- grid_result(step_grid(grid_engines("K93", 3, 4), exchange,
                               together(3L)))
  expect_identical(got, reference)
})

test_that("a runner's own cohort threads give way to the patch threads", {
  ## TF24 rates its cohorts on workers. On patch threads each runner rates them
  ## in the plain loop, which changes no number, and keeps its setting.
  exchange <- seq(0.5, 1.5, by = 0.5)
  reference <- grid_result(step_grid(grid_engines("TF24", 3, 1.5), exchange,
                                     one_after_another))
  engines <- step_grid(grid_engines("TF24", 3, 1.5, threads = 2L), exchange,
                       together(2L))
  expect_identical(grid_result(engines), reference)
  for (e in engines) {
    runner <- e$runner(FALSE)
    expect_identical(runner$threads, 2L)
    expect_identical(runner$cohorts_rated_on_workers, 0)
  }
})

test_that("advance_together() refuses what it cannot advance, by name", {
  engines <- grid_engines("FF16", 3, 3)
  for (e in engines) {
    e$extend(1, 1, numeric(0), FALSE)
  }
  expect_error(advance(list(engines[[1]], engines[[2]], engines[[1]]), 1, 2L),
    "engine 3 is engine 1 again")
  expect_error(advance(c(engines, grid_engines("K93", 1, 3)), 1, 1L),
               "PatchEngine<FF16")
  expect_error(advance(engines, 0.75, 1L),
               "no schedule entry at t = 0.75")
  expect_error(advance(engines, NA_real_, 1L), "NaN")
  collecting <- grid_engines("FF16", 3, 3, collect = TRUE)
  engines[[2]] <- collecting[[2]]
  engines[[2]]$extend(1, 1, numeric(0), FALSE)
  expect_error(advance(engines, 1, 2L),
               "engine 2 cannot be advanced off")
  ## Nothing was advanced by a refusal, and on R's thread `collect` is fine.
  expect_identical(vapply(engines, function(e) e$time, numeric(1)), rep(0, 3))
  advance(engines, 1, 1L)
  expect_identical(vapply(engines, function(e) e$time, numeric(1)), rep(1, 3))
})

test_that("an engine that fails on a thread is named, and the others advance", {
  ## With the top layer on, a cohort born at a birth rate of zero is refused at
  ## its introduction, which on a thread is a plain exception handed back.
  ctrl <- control(node_density_coordinate = "birth_date", absorb_epsilon = 1e-3)
  engines <- grid_engines("FF16", 3, 3, control = ctrl)
  for (e in engines) {
    e$extend(1, 1, numeric(0), FALSE)
  }
  advance(engines, 1, 2L)
  engines[[1]]$extend(1.5, 1, numeric(0), FALSE)
  engines[[2]]$extend(1.5, 0, numeric(0), FALSE)
  engines[[3]]$extend(1.5, 0, numeric(0), FALSE)
  for (patch_threads in c(2L, 1L)) {
    expect_error(advance(engines, 1.5, patch_threads),
                 "engine 2: Species 1 has birth rate zero")
  }
  expect_identical(engines[[1]]$time, 1.5)
})

test_that("a seed rain set on the way is the seed rain set before", {
  ## advance_together() extends each engine before running it, on the same
  ## thread; it holds back the engines told to, and those with a decision
  ## time on the way.
  exchange <- seq(0.5, 3, by = 0.5)
  reference <- grid_result(step_grid(grid_engines("FF16", 4, 3), exchange,
                                     together(1L)))
  for (patch_threads in c(1L, 3L, -2L)) {
    engines <- grid_engines("FF16", 4, 3)
    for (k in seq_along(exchange)) {
      out <- engines[[1]]$advance_together(
        engines, exchange[k], lapply(seq_along(engines), grid_rate, k = k),
        rep(list(numeric(0)), 4), FALSE, logical(4), patch_threads)
      expect_true(all(out$advanced))
    }
    expect_identical(grid_result(engines), reference,
                     info = paste("patch_threads", patch_threads))
  }
  engines <- grid_engines("FF16", 3, 3)
  engines[[2]]$set_decisions(0.25)
  out <- engines[[1]]$advance_together(
    engines, 0.5, rep(list(1), 3), rep(list(numeric(0)), 3), FALSE,
    c(FALSE, FALSE, TRUE), 2L)
  expect_identical(out$advanced, c(TRUE, FALSE, FALSE))
  expect_identical(out$rows[2:3], list(NULL, NULL))
  expect_identical(vapply(engines, function(e) e$time, numeric(1)), c(0.5, 0, 0))
})

test_that("engines started together are engines started one at a time", {
  ## From bare ground and from kept census rows of a source, the states and
  ## histories read first and the runners built on threads: every census and
  ## state is the one each start gives on its own.
  build <- function(n) {
    lapply(seq_len(n), function(j) {
      p <- testing_parameters("FF16")
      p$max_patch_lifetime <- 6
      p$fitness_weighting <- "none"
      p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 1)
      PatchEngine("FF16", "FF16_Env")(p, Environment("FF16"), empty_events(),
                                      Control(), 1, Inf, 0.1, 1e-6, 1e-9)
    })
  }
  source <- build(1)[[1]]
  source$collect <- TRUE
  source$start(0, 0, 0, 1, numeric(0), "")
  source$advance(source$horizon, TRUE)
  rows <- source$rows
  expect_gt(rows, 20)
  n <- 8L
  plan <- lapply(seq_len(n), function(j) {
    if (j %% 2 == 1) {
      list(from = NULL, row = 0L, outcome = empty_events(), t0 = 0.5 * j,
           release = 0.2 * j, store = 0, transition = "")
    } else {
      k <- as.integer(2L + (7L * j) %% (rows - 2L))
      t <- source$row(k)[["time"]]
      list(from = source, row = k, t0 = t, release = 0, store = 0.1 * j,
           outcome = events(outcome_events(harvest(fraction = 0.5), t)),
           transition = "partial")
    }
  })
  result <- function(engines) {
    lapply(engines, function(e) {
      e$advance(e$horizon, TRUE)
      list(census = e$census, state = e$patch$ode_state, account = e$seed_account)
    })
  }
  reference <- build(n)
  for (j in seq_len(n)) {
    x <- plan[[j]]
    if (is.null(x$from)) {
      reference[[j]]$start(x$t0, x$store, x$release, 1, numeric(0), x$transition)
    } else {
      reference[[j]]$start_from(x$from, x$row, x$outcome, x$store, x$release, 1,
                                numeric(0), x$transition)
    }
  }
  reference <- result(reference)
  field <- function(name) lapply(plan, `[[`, name)
  for (patch_threads in c(1L, 2L, 4L, -3L)) {
    engines <- build(n)
    engines[[1]]$start_together(
      engines, field("from"), vapply(plan, `[[`, integer(1), "row"),
      field("outcome"), field("store"), field("release"), rep(list(1), n),
      rep(list(numeric(0)), n), vapply(plan, `[[`, character(1), "transition"),
      vapply(plan, `[[`, numeric(1), "t0"), patch_threads)
    expect_identical(result(engines), reference,
                     info = paste("patch_threads", patch_threads))
  }
  engines <- build(2)
  expect_error(engines[[1]]$start_together(
    list(engines[[1]], engines[[1]]), list(NULL, NULL), c(0L, 0L),
    list(empty_events(), empty_events()), list(0, 0), list(0, 0), list(1, 1),
    list(numeric(0), numeric(0)), c("", ""), c(1, 1), 2L), "engine 2 is engine 1")
  expect_error(engines[[1]]$start_together(
    list(engines[[2]]), list(source), 0L, list(empty_events()), list(0),
    list(0), list(1), list(numeric(0)), "", 1, 2L), "row must be 1 or more")
})
