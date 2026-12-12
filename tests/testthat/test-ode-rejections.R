## The solver's rejected step attempts, reported beside ode_times: every attempt
## costs a step's rate evaluations, accepted or not, so the two together are
## what a run cost. The count must describe the run ode_times describe, which
## is the solver's last run from its start, and reading it must move nothing.

# One TF24 species on twelve introductions over six years, dense enough to
# shade itself: a stand whose solver rejects attempts.
rejections_stand <- function() {
  p <- testing_parameters("TF24")
  p$max_patch_lifetime <- 6
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 10)
  thin_node_schedule(p, 12)
}

test_that("a TF24 run reports its rejected attempts, the same on a rerun", {
  p <- rejections_stand()
  a <- run(p)
  n <- a$solver$ode_rejections
  expect_gt(n, 0)

  b <- run(p)
  expect_identical(b$solver$ode_rejections, n)
  expect_identical(b$solver$ode_times, a$solver$ode_times)
  expect_identical(b$solver$patch$ode_state, a$solver$patch$ode_state)
  expect_identical(b$offspring_production, a$offspring_production)

  ## The same runner run again counts that run alone, not the two together.
  state <- a$solver$patch$ode_state
  a$solver$run()
  expect_identical(a$solver$ode_rejections, n)
  expect_identical(a$solver$patch$ode_state, state)
})

test_that("a run continued from where it stopped counts the whole run", {
  p <- rejections_stand()
  whole <- run(p)$solver
  ## Stopped at the leg that crosses t = 3, with attempts rejected on both
  ## sides of it.
  part <- run(p, until = 3)
  expect_gt(part$solver$ode_rejections, 0)
  expect_lt(part$solver$ode_rejections, whole$ode_rejections)
  rest <- run(part)$solver
  expect_identical(rest$ode_times, whole$ode_times)
  expect_identical(rest$ode_rejections, whole$ode_rejections)
})

test_that("a refined run counts the run of its final schedule alone", {
  p <- rejections_stand()
  ## One pass, which bisects, then the run of the schedule it leaves.
  refined <- run(p, control = control(schedule_nsteps = 1), refine_schedule = TRUE)
  final <- refined$scenario$p
  expect_gt(length(final$node_schedule_times[[1]]),
            length(p$node_schedule_times[[1]]))
  ## The same schedule, run adaptively rather than pinned to the steps the
  ## refinement carried out.
  final$ode_times <- numeric(0)
  final$ode_step_sizes <- numeric(0)
  final$ode_soil_input_slopes <- list()
  final$ode_soil_substep_ends <- list()
  plain <- run(final)$solver
  expect_gt(plain$ode_rejections, 0)
  expect_identical(refined$solver$ode_rejections, plain$ode_rejections)
  expect_identical(refined$solver$ode_times, plain$ode_times)
})

test_that("an invasion of a resident that kept no states leaves its count", {
  p <- rejections_stand()
  res <- run(p)
  n <- res$solver$ode_rejections
  times <- res$solver$ode_times
  expect_gt(n, 0)

  ## Refused after the resident is run again on its own steps to keep its
  ## field: that rerun rejects nothing, and the resident's result, which still
  ## stands, keeps the count of the run that found those steps.
  times_intro <- p$node_schedule_times[[1]]
  off <- p
  off$node_schedule_times <- list(sort(c(times_intro, mean(times_intro[2:3]))))
  expect_error(run_mutant(res, off), "where the resident introduced nothing")
  solver <- plant:::as_solver(res)
  expect_identical(solver$ode_times, times)
  expect_identical(solver$ode_rejections, n)
  ## A gradient's recording runs it again on those steps, and keeps it too.
  invisible(solver$store_recording())
  expect_identical(solver$ode_rejections, n)

  ## The invaders take the residents' steps and reject none.
  invaded <- run_mutant(res, p)$solver
  expect_identical(invaded$ode_times, times)
  expect_identical(invaded$ode_rejections, 0)
})

test_that("a run pinned to its own steps rejects none of them", {
  p <- rejections_stand()
  a <- run(p)$solver
  expect_gt(a$ode_rejections, 0)
  b <- run(pin_steps(a))$solver
  expect_identical(b$ode_rejections, 0)
  expect_identical(b$ode_times, a$ode_times)
  expect_identical(b$patch$ode_state, a$patch$ode_state)
})
