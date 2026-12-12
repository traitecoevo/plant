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
  part <- run(p, until = 3)
  expect_lte(part$solver$ode_rejections, whole$ode_rejections)
  rest <- run(part)$solver
  expect_identical(rest$ode_times, whole$ode_times)
  expect_identical(rest$ode_rejections, whole$ode_rejections)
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
