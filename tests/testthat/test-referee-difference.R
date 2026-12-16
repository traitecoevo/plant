# The referee the stand-gradient tests difference with (referee_difference() in
# helper-plant.R), on functions of one strategy's lma whose derivative is known.
# No stand is run: `measure` reads the lma it is handed.

referee_parameters <- function() ff16_parameters(1)

test_that("the referee reads each metric where adjacent differences agree", {
  p <- referee_parameters()
  x0 <- p$strategies[[1]]$pars$lma
  # `steep` is truncation-limited: its error at a relative step r is
  # (300 r)^2 / 6, so only the small steps resolve it. `noisy` is linear with an
  # offset of 1e-12 that changes sign at the value, standing for the noise of a
  # solve inside a run: a difference reads it divided by its own width, so only
  # the large steps resolve it. `rough` has both, and resolves in the middle.
  # `flat` does not move.
  measure <- function(q) {
    x <- q$strategies[[1]]$pars$lma
    side <- sign(x - x0)
    c(steep = exp(300 * x / x0), noisy = 2 * x + 1e-12 * side,
      rough = exp(300 * x / x0) * (1 + 3e-9 * side), flat = 1)
  }
  exact <- c(steep = 300 / x0 * exp(300), noisy = 2,
             rough = 300 / x0 * exp(300), flat = 0)
  got <- referee_difference(p, 1, "lma", measure, tolerance = 1e-4)
  expect_equal(names(got$value), names(exact))
  for (m in c("steep", "noisy", "rough")) {
    expect_lt(abs(got$value[[m]] - exact[[m]]), 1e-4 * abs(exact[[m]]),
              label = m)
  }
  expect_identical(got$value[["flat"]], 0)
  expect_equal(got$plateau_at[c("steep", "noisy", "rough")],
               c(steep = "the small-step end", noisy = "the large-step end",
                 rough = "the middle"))
  expect_equal(got$step[c("steep", "noisy", "rough")],
               c(steep = 1e-6, noisy = 1e-4, rough = 1e-5))
  expect_equal(got$absolute_step, got$step * x0)
  # `noisy` carries rounding of 1e-12 on a value of about 2 * x0 + 1.
  expect_lt(abs(got$value[["noisy"]] - exact[["noisy"]]),
            difference_resolution(2 * x0 + 1, got$absolute_step[["noisy"]]))
  # Each metric reads where its own pair agrees, and the pair's spread is
  # within half the tolerance.
  expect_true(all(got$spread < 0.5e-4))
  # A measure that names nothing gets its readings back unnamed, in its order.
  unnamed <- referee_difference(p, 1, "lma", function(q) unname(measure(q)),
                                tolerance = 1e-4)
  expect_identical(unnamed$value, unname(got$value))
})

test_that("the referee refuses a column no step resolves, naming it", {
  p <- referee_parameters()
  x0 <- p$strategies[[1]]$pars$lma
  # A jump 1e-8 (relative) above the value, inside every step: each difference
  # reads the jump over its own width, and no two agree.
  jump <- function(q) {
    x <- q$strategies[[1]]$pars$lma
    c(mass = x + as.numeric(x > x0 * (1 + 1e-8)))
  }
  expect_error(referee_difference(p, 1, "lma", jump, tolerance = 1e-4),
               "1.lma: no two adjacent differences of mass agree")
  # The same jump beyond the largest step is never straddled.
  far <- function(q) {
    x <- q$strategies[[1]]$pars$lma
    c(mass = x + as.numeric(x > x0 * (1 + 1e-3)))
  }
  got <- referee_difference(p, 1, "lma", far, tolerance = 1e-4)
  expect_equal(got$value[["mass"]], 1, tolerance = 1e-10)
  # A metric quantised at 5e-6 of its value: the two small steps do not move
  # it and read zero, which is not a plateau while the large steps read the
  # slope.
  coarse <- function(q) {
    x <- q$strategies[[1]]$pars$lma
    c(mass = round(x / (x0 * 5e-6)) * x0 * 5e-6)
  }
  got <- referee_difference(p, 1, "lma", coarse, tolerance = 1e-4)
  expect_equal(got$value[["mass"]], 1, tolerance = 1e-10)
  expect_identical(got$plateau_at[["mass"]], "the large-step end")
  # A run that fails at one step is refused, not stepped around.
  failing <- function(q) {
    x <- q$strategies[[1]]$pars$lma
    c(mass = if (abs(x - x0) < x0 * 2e-7) NaN else 2 * x)
  }
  expect_error(referee_difference(p, 1, "lma", failing, tolerance = 1e-4),
               "1.lma: a difference of mass is not finite")
})
