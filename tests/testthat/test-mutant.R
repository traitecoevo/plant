## What an invasion run has to reproduce. The invaders take the run's steps and
## read the field it made at each rate evaluation, so a mutant identical to a
## resident reproduces that resident's ratio exactly.
##
## The pinned numbers are this branch's. They moved from develop's by up to 4e-4
## relative because the light field is read off value-and-slope knots, 4-470x
## closer to the exact canopy light than develop's spline; develop's own numbers
## move by up to 7e-4 when its spline tolerance is tightened from 1e-4 to 1e-9.
## Read a change here against that: these ratios resolve the light field's error,
## not the pinned run's.

test_that("mutant method works", {
  # basic setup
  p0 <- testing_parameters("FF16")
  p0$max_patch_lifetime <- 50

  e <- Environment("FF16")
  ctrl <- Control()

  tol <- 1e-4
  
  # We'll run tests with 1 and 3 residents, each with different numbers of mutants
  
  lma <- c(0.05, 0.1, 0.2)
  birth_rate <- 1

  # 1 resident strategies
  pr1 <- add_strategies(p0, trait_matrix(lma[2], "lma"), birth_rate = rep(birth_rate, 1))

  pr1m1 <- add_strategies(pr1, trait_matrix(lma[3], "lma"), birth_rate = rep(birth_rate, 1))

  pr1m3 <- add_strategies(pr1, trait_matrix(lma, "lma"), birth_rate = rep(birth_rate, 3))

  pr1m10 <- add_strategies(pr1, trait_matrix(seq(lma[1], lma[3], length.out=10), "lma"), birth_rate = rep(birth_rate, 10))

  # test error handling
  # solver object but not yet run
  types <- extract_RcppR6_template_types(pr1, "Parameters")
  solver <- do.call("DeterministicPatchRunner", types)(pr1, e, empty_events(), ctrl)

  expect_error(solver$run_mutant(p0), "Run a resident first")

  # check mutant fitness against resindet and expected values
  solver <- run(pr1, e, ctrl)$solver
  pr1_rr <- solver$patch$net_reproduction_ratios
  expected <- 2.77316
  expect_equal(pr1_rr, expected, tolerance = tol)

  solver$run_mutant(pr1m1)
  pr1m1_rr <- solver$patch$net_reproduction_ratios
  expected <- c(2.77316, 3.708121)
  expect_equal(pr1m1_rr, expected, tolerance = tol)
  expect_equal(pr1m1_rr[1], pr1_rr, tolerance = tol)

  solver$run_mutant(pr1m3)
  pr1m3_rr <- solver$patch$net_reproduction_ratios
  expected <- c(2.77316, 3.745544e-10, 2.77316, 3.708121)
  expect_equal(pr1m3_rr, expected, tolerance = tol)
  expect_equal(pr1m3_rr[1], pr1_rr, tolerance = tol)

  solver$run_mutant(pr1m10)
  pr1m10_rr <- solver$patch$net_reproduction_ratios
  expected <- c(2.77316, 3.745544e-10, 9.295552e-07, 0.136394, 2.77316, 3.890101, 1.525211, 1.160076, 1.871274, 2.765771, 3.708121)
  expect_equal(pr1m10_rr, expected, tolerance = tol)
  expect_equal(pr1m10_rr[1], pr1_rr, tolerance = tol)

  # 3 resident strategies
  pr3 <- add_strategies(p0, trait_matrix(lma, "lma"), birth_rate = rep(birth_rate, 3))
  
  pr3m1 <- add_strategies(pr3, trait_matrix(lma[3], "lma"), birth_rate = rep(birth_rate, 1))

  pr3m3 <- add_strategies(pr3, trait_matrix(lma, "lma"), birth_rate = rep(birth_rate, 3))

  pr3m10 <- add_strategies(pr3, trait_matrix(seq(lma[1], lma[3], length.out = 10), "lma"), birth_rate = rep(birth_rate, 10))

  solver <- run(pr3, e, ctrl)$solver
  pr3_rr <- solver$patch$net_reproduction_ratios
  expected <- c(4.266668e-10, 2.83187, 0.09125858)
  expect_equal(pr3_rr, expected, tolerance = tol)


  solver$run_mutant(pr3m1)
  pr3m1_rr <- solver$patch$net_reproduction_ratios
  expected <- c(4.266668e-10, 2.83187, 0.09125858, 0.09125858)
  expect_equal(pr3m1_rr, expected, tolerance = tol)
  expect_equal(pr3m1_rr[1:3], pr3_rr, tolerance = tol)

  solver$run_mutant(pr3m3)
  pr3m3_rr <- solver$patch$net_reproduction_ratios
  expected <- c(4.266668e-10, 2.83187, 0.09125858, 4.266668e-10, 2.83187, 0.09125858)
  expect_equal(pr3m3_rr, expected, tolerance = tol)
  expect_equal(pr3m3_rr[1:3], pr3_rr, tolerance = tol)

  solver$run_mutant(pr3m10)
  pr3m10_rr <- solver$patch$net_reproduction_ratios
  expected <- c(4.266668e-10, 2.83187, 0.09125858, 4.266668e-10, 5.59171e-06, 0.2661018, 2.83187, 2.689998, 0.3798588, 0.07099742, 0.07227027, 0.08342955, 0.09125858)
  expect_equal(pr3m10_rr, expected, tolerance = tol)
  expect_equal(pr3m10_rr[1:3], pr3_rr, tolerance = tol)
})

test_that("mutant method densities", {
  # For a mutant strategy identical to the resident, the mutant method must
  # reproduce exactly the fitness that strategy attains when run as a resident.
  # This is an identity of the machinery rather than a near-equilibrium
  # approximation -- it holds at any birth rate and any patch lifetime (the two
  # sides agree to ~1e-13 below, far inside the 1e-3 tolerance). We therefore
  # check the invariant across a spread of birth rates (including the degenerate
  # zero-birth case) at two patch lifetimes.
  #
  # Short patch lifetimes are used on purpose: because the agreement is
  # lifetime-independent, a shorter patch retains the full strength of the check
  # while running several times faster than the model's default lifetime. (The
  # earlier versions sampled birth rates around a hard-coded equilibrium at the
  # default lifetime, but the test never asserted anything *about* that
  # equilibrium -- only the resident-vs-mutant identity -- so the long, costly
  # patch bought no extra coverage.)
  ctrl <- Control()

  traits <- trait_matrix(0.0825, c("lma"))
  tol <- 1e-3

  # fitness at birth rate x computed two ways: as a resident, and as a mutant
  # of the resident -- which must agree. The identity holds against whatever
  # competitive landscape the resident run produces, so we do NOT refine the
  # cohort schedule first: refinement is irrelevant to the invariant but was the
  # dominant cost (it roughly tripled this block's run time).
  f_test <- function(p, x) {
    p1 <- p
    p1$strategies[[1]]$birth_rate_y <- x

    solver <- run(p1, control = ctrl)$solver
    r_rr <- solver$patch$net_reproduction_ratios

    solver$run_mutant(p1)
    m_rr <- solver$patch$net_reproduction_ratios

    dplyr::tibble(birth_rate = x, resident_f = log(r_rr), mutant_f = log(m_rr))
  }

  run_case <- function(life, birth_rates) {
    p0 <- testing_parameters("FF16")
    p0$max_patch_lifetime <- life
    pr1 <- add_strategies(p0, traits, birth_rate = 1)

    outputs <- purrr::map_df(birth_rates, ~ f_test(pr1, .x))

    expect_equal(birth_rates, outputs$birth_rate, tolerance = tol)
    expect_equal(outputs$resident_f, outputs$mutant_f, tolerance = tol)
  }

  run_case(30, c(0, 5, 10, 20))
  run_case(20, c(0, 5, 10, 20))
})

test_that("an invasion meets the run's harvests, and introduces only where it did", {
  p <- testing_parameters("FF16")
  p$max_patch_lifetime <- 20
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 1)
  ev <- events(events_default(p), harvest(time = 8, fraction = 0.5),
               climate_extreme(time = 12, intensity = 45))

  # An invader with the residents' traits meets both events, as they did, and
  # comes back with their fitness, which the events move.
  solver <- run(p, events = ev)$solver
  harvested <- solver$patch$net_reproduction_ratios
  solver$run_mutant(p)
  expect_equal(solver$patch$net_reproduction_ratios, harvested, tolerance = 1e-12)
  expect_equal(solver$event_log$type, c("harvest", "climate_extreme"))
  expect_gt(abs(log(harvested / run(p)$net_reproduction_ratios)), 0.01)

  one_species <- run(p, events = events(events_default(p),
                                        harvest(time = 8, fraction = 0.5,
                                                species = 1)))$solver
  expect_error(one_species$run_mutant(p), "an invader is none of them")

  solver <- run(p)$solver
  expect_no_error(solver$run_mutant(p))
  times <- p$node_schedule_times[[1]]
  off <- p
  off$node_schedule_times <- list(sort(c(times, mean(times[2:3]))))
  expect_error(solver$run_mutant(off), "where the resident introduced nothing")
})

test_that("a run after an invasion runs the invaders as a community of their own", {
  p <- testing_parameters("FF16")
  p$max_patch_lifetime <- 20
  q <- add_strategies(p, trait_matrix(0.1, "lma"), birth_rate = 1)
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 1)
  alone <- run(q)$net_reproduction_ratios

  solver <- run(p)$solver
  solver$run_mutant(q)
  expect_gt(abs(log(solver$patch$net_reproduction_ratios / alone)), 0.01)
  solver$run()
  expect_equal(solver$patch$net_reproduction_ratios, alone, tolerance = 1e-12)
  # And the next invasion reads that run, not the first.
  solver$run_mutant(q)
  expect_equal(solver$patch$net_reproduction_ratios, alone, tolerance = 1e-12)
})

test_that("an invader's patch reads its run after the deterministic runner has let it go", {
  p <- testing_parameters("FF16")
  p$max_patch_lifetime <- 20
  q <- add_strategies(p, trait_matrix(0.1, "lma"), birth_rate = 1)
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 1)

  solver <- run(p)$solver
  solver$run_mutant(q)
  invader <- solver$patch
  invader$compute_environment()
  before <- invader$ode_rates

  # The next run drops the deterministic runner's hold on the invaded run, and
  # then the deterministic runner goes.
  solver$run()
  rm(solver)
  gc()

  invader$compute_environment()
  expect_identical(invader$ode_rates, before)
})

test_that("mutant method densities, TF24", {
  # The same resident-vs-mutant identity as the block above, for a model that
  # refuses a step: one whose end leaves TF24's storage pool below empty, which
  # the adaptive stepper answers by shrinking and retrying.
  #
  # run_mutant() pins the stepper to the resident's recorded step times, and that
  # path used to call the stepper with no domain handling at all, so the first of
  # those refusals killed the pinned run (#642). It failed for every TF24 strategy
  # tried, this identity case included.
  #
  # ⚠️ THE FIX IS NOT THE ONE THIS COMMENT USED TO NAME. odelia 0.4.0 subdivided a
  # refused pinned step; this pinned run does not subdivide at all, deliberately --
  # see NEWS.md under Known issues, where the reason is that subdividing is what
  # made the answer depend on how many invaders shared the call. A pinned run that met
  # a refusal would now FAIL rather than shrink, and `expect_no_error` below
  # passing is the statement that it meets none.
  #
  # ⚠️ THE LIFETIME BUYS THE REGIME AND THE COHORT COUNT IS WHAT COSTS, and the
  # default schedule confounds them by deriving its introduction count from the
  # lifetime. Held at 6 and varying only how many of that schedule's 89
  # introductions are kept, against the 1e-3 this compares at:
  #
  #   introductions     20     40     60     89
  #   steps            311    363    452    497
  #   log gap        4e-15  4e-13  1e-14  4e-15
  #   seconds          2.7    6.0   11.2     18
  #
  # The gap does not fall with either count, because this is an identity rather
  # than an approximation. So a longer recording buys only more of the regime,
  # and twenty introductions are enough to hold the identity at 4e-15.
  #
  # ⚠️ THOSE STEP COUNTS ARE A TWENTIETH OF WHAT THEY WERE, and the pool is why.
  # This table read 6071 to 12714 steps and 71 to 623 seconds while compute_rates
  # ran the clamped pre-v9 pool the templating commit transcribed; restoring the
  # charge and drain form took the same four fixtures to 311 to 497. The stiffness
  # the schedule was thinned to avoid was mostly the pool integrating past its own
  # ceiling. Both counts are asserted below rather than left to the constants.
  # At the default storage relaxation offset twenty introductions take 189 steps.
  ctrl <- Control()
  tol <- 1e-3

  p0 <- testing_parameters("TF24")
  p0$max_patch_lifetime <- 6
  p1 <- add_strategies(p0, trait_matrix(0, "TF24_floor_lambda_o"),
                       hyperpar = default_hyperpar("TF24"), birth_rate = 1)
  p1 <- thin_node_schedule(p1, 20)

  solver <- run(p1, env = tf24_half_wet_environment(), control = ctrl)$solver
  resident_rr <- solver$patch$net_reproduction_ratios

  # Not assertions about the model, just guards that the pinned run below has
  # something to rerun: a resident that died out would make the identity
  # trivial, and a short recording would make it cheap in the wrong way.
  expect_true(all(is.finite(resident_rr)) && all(resident_rr > 0))
  expect_gt(length(solver$ode_times), 150)
  expect_equal(solver$patch$species[[1]]$size, 20L)

  # Identical mutant, reading the resident's own recorded field, must
  # recover the resident's own fitness.
  expect_no_error(solver$run_mutant(p1))
  mutant_rr <- solver$patch$net_reproduction_ratios

  expect_equal(log(mutant_rr), log(resident_rr), tolerance = tol)
})

test_that("an invader replays a step too short to move its stages, TF24", {
  # With a step limit of 0.05, 2.70 + 0.05 rounds short of 2.75 and the run
  # takes a step of an ulp there; its stages sit where the step before ends.
  p <- testing_parameters("TF24")
  p$fitness_weighting <- "none"
  p$max_patch_lifetime <- 10
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), hyperpar = default_hyperpar("TF24"),
                      birth_rate = 1)
  p$node_schedule_times <- list(node_schedule_times_periodic(0, 10, 0.25))
  env <- Environment("TF24")
  env$extrinsic_drivers_set_constant("rainfall", 1)
  ctrl <- Control(node_density_coordinate = "birth_date", ode_step_size_max = 0.05)
  solver <- run(p, env, ctrl, record = "states")$solver
  expect_gt(sum(diff(solver$ode_times) < 1e-12), 0)
  resident_rr <- solver$patch$net_reproduction_ratios
  expect_no_error(solver$run_mutant(solver$parameters))
  expect_equal(solver$patch$net_reproduction_ratios, resident_rr, tolerance = 1e-10)
})

test_that("invaders from lma x0.7 to x4 run on the run's steps, TF24", {
  # An invader is integrated on the resident's steps and cannot shrink them, so
  # each stage must keep its pool from overshooting. The storage relaxation
  # offset holds that out to lma x4 on birth date; at a zero offset the invader
  # at x4 overflows its density. Where the overflow starts moves with the root
  # profile: from x2 at root_depth_shape_eta = 0.2, and between x2.5 and x3 at
  # 1.
  stand <- function(lma_factor, offset) {
    p <- testing_parameters("TF24")
    p$max_patch_lifetime <- 6
    lma <- p$strategy_default$pars[["lma"]]
    p <- add_strategies(p, trait_matrix(c(0, lma * lma_factor),
                                        c("TF24_floor_lambda_o", "lma")),
                        hyperpar = default_hyperpar("TF24"), birth_rate = 1)
    p <- thin_node_schedule(p, 20)
    s <- p$strategies[[1]]
    s$pars$storage_relaxation_offset <- offset
    p$strategies[[1]] <- s
    p
  }
  run_offset <- function(offset) {
    run(stand(1, offset), env = tf24_half_wet_environment(),
        control = Control(node_density_coordinate = "birth_date"))$solver
  }

  offset <- TF24_Model()$pars$storage_relaxation_offset
  solver <- run_offset(offset)
  for (m in c(0.7, 4)) {
    solver$run_mutant(stand(m, offset))
    expect_true(is.finite(solver$patch$net_reproduction_ratios))
  }

  solver <- run_offset(0)
  solver$run_mutant(stand(0.7, 0))
  expect_true(is.finite(solver$patch$net_reproduction_ratios))
  expect_error(solver$run_mutant(stand(4, 0)), "Non-finite cohort density")
})

test_that("an invader of a pulsed stand meets its pulses, TF24", {
  # The residents' run stops at each pulse and rates its nodes afresh in the
  # wetter field. An invader that stepped through would take the first stage of
  # every step after a pulse in the field before it, and a copy of the resident
  # scored a third below it on this stand. The pulses fall between
  # introductions, which is where that happened. Storms of 21 mm on average:
  # at 14 mm, with fine roots spread down the profile (root_depth_shape_eta =
  # 1), the resident scores 0.02. At 21 mm it scores 6.0 (219 at eta 0.2).
  p <- testing_parameters("TF24")
  p$fitness_weighting <- "none"
  p$max_patch_lifetime <- 12
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 1)
  p$node_schedule_times <- list(node_schedule_times_periodic(0, 12, 1))
  set.seed(1)
  t <- sort(runif(rpois(1, 20 * 12), 0, 12))
  ev <- events(events_default(p), rainfall_pulse(t, rexp(length(t), 1 / 0.021)))
  env <- Environment("TF24")
  env$extrinsic_drivers_set_constant("rainfall", 0)
  ctrl <- Control(node_density_coordinate = "birth_date", ode_step_size_max = 0.05)
  solver <- run(p, env, ctrl, events = ev)$solver
  resident <- solver$patch$species[[1]]$net_reproduction_ratio_by_node
  expect_gt(sum(!t %in% p$node_schedule_times[[1]]), 200)
  expect_gt(solver$patch$net_reproduction_ratios, 1)

  solver$run_mutant(solver$parameters)
  copy <- solver$patch$species[[1]]$net_reproduction_ratio_by_node
  ## Cohort by cohort, since their outputs span many orders of magnitude.
  expect_true(all(resident > 0))
  expect_lt(max(abs(copy / resident - 1)), 1e-12)
  expect_equal(sum(solver$event_log$type == "resource_pulse"), length(t))
})

test_that("an invader's first cohort is not weighted by a window, TF24", {
  # A species' first cohort takes establishment only from its birth on, so an
  # invader introduced from the window's start scores that cohort apart from
  # the residents' of the same date, whose cell reaches back to the cohort
  # before: 18% under these pulses. Introduced one cohort earlier, the cohort
  # the window first weights is the same in both runs.
  p <- testing_parameters("TF24")
  p$max_patch_lifetime <- 12
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 1)
  p$node_schedule_times <- list(node_schedule_times_periodic(0, 12, 1))
  p <- fitness_window(p, 4, 8)
  set.seed(1)
  t <- sort(runif(rpois(1, 20 * 12), 0, 12))
  ev <- events(events_default(p), rainfall_pulse(t, rexp(length(t), 1 / 0.014)))
  env <- Environment("TF24")
  env$extrinsic_drivers_set_constant("rainfall", 0)
  ctrl <- Control(node_density_coordinate = "birth_date", ode_step_size_max = 0.05)
  solver <- run(p, env, ctrl, events = ev)$solver
  resident <- solver$patch$net_reproduction_ratios
  late <- p
  late$node_schedule_times <- list(node_schedule_times_periodic(4, 12, 1))
  expect_error(solver$run_mutant(late), "species 1's first cohort, born at t = 4")
  early <- p
  early$node_schedule_times <- list(node_schedule_times_periodic(3, 12, 1))
  solver$run_mutant(early)
  expect_equal(solver$patch$net_reproduction_ratios, resident, tolerance = 1e-12)
})

test_that("an invader of a long pulsed stand replays where a model refuses a stage, TF24", {
  # A replay takes the resident's steps and cannot shrink one a model refuses,
  # so a stage the resident's run would retry kills it. On this realisation,
  # with the window's cohorts kept from the top layer, a mutant's leaf meets a
  # collar a difference step from the continuity root, which phylloptim's
  # gradient once threw at rather than reporting no gradient.
  set.seed(1)
  t <- sort(runif(rpois(1, 20 * 1060), 0, 1060))
  depth <- rexp(length(t), 1 / 0.014)
  keep <- t < 80
  mk <- function(lma) {
    p <- testing_parameters("TF24")
    p$max_patch_lifetime <- 80
    p <- add_strategies(p, trait_matrix(lma, "lma"), birth_rate = 1)
    p$node_schedule_times <- list(node_schedule_times_periodic(0, 80, 1))
    fitness_window(p, 20, 60)
  }
  p <- mk(0.0825)
  env <- Environment("TF24")
  env$extrinsic_drivers_set_constant("rainfall", 0)
  ctrl <- Control(node_density_coordinate = "birth_date", ode_step_size_max = 0.05,
                  absorb_epsilon = 0.05)
  solver <- run(p, env, ctrl,
                events = events(events_default(p), rainfall_pulse(t[keep], depth[keep])))$solver
  expect_no_error(solver$run_mutant(mk(0.0825 * 0.98)))
  expect_gt(solver$patch$net_reproduction_ratios, 0)
})
