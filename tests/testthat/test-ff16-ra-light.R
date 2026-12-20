# Reproductive allocation as a reaction norm on light (a_f4, a_f5)
#
#   RA(H, L) = a_f1 * L^a_f5 / (1 + exp(a_f2 * (1 - H / hmat_eff)))
#   hmat_eff = hmat * (1 + a_f4 * (1 - L))
#
# with L the canopy openness at the top of the plant's own crown. Both default
# to zero, which recovers the height-only logistic.

## The closed form, mirroring FF16_Model::fraction_allocation_reproduction.
ff16_ra_expected <- function(pars, height, openness) {
  hmat_eff <- pars$hmat * (1 + pars$a_f4 * (1 - openness))
  pars$a_f1 * openness^pars$a_f5 /
    (1 + exp(pars$a_f2 * (1 - height / hmat_eff)))
}

## Read RA back out of the C++ model. fecundity_dt = RA * dB/dt / (omega +
## a_f3) is exactly invertible, and both terms are exposed. This needs positive
## net production: below the whole-plant compensation point every rate is
## zero and RA is unobservable, which is why L = 0 is not tested here.
ff16_ra_observed <- function(s, height, openness) {
  env <- Environment("FF16")
  env$set_fixed_environment(openness, 100)
  ind <- FF16_Individual(s)
  ind$set_state("height", height)
  ind$compute_rates(env)
  net_mass_production_dt <- ind$aux("net_mass_production_dt")
  expect_gt(net_mass_production_dt, 0)
  ind$rate("fecundity") * (s$pars$omega + s$pars$a_f3) / net_mass_production_dt
}

ff16_strategy_with <- function(a_f4 = 0, a_f5 = 0, a_f1 = 1, a_f2 = 50) {
  s <- FF16_Model()
  s$pars$a_f4 <- a_f4
  s$pars$a_f5 <- a_f5
  s$pars$a_f1 <- a_f1
  s$pars$a_f2 <- a_f2
  s
}

test_that("the new parameters reach the strategy", {
  s <- ff16_strategy_with(a_f4 = 0.5, a_f5 = 2, a_f1 = 0.6, a_f2 = 10)
  expect_identical(s$pars$a_f4, 0.5)
  expect_identical(s$pars$a_f5, 2)
  expect_identical(s$pars$a_f1, 0.6)
  expect_identical(s$pars$a_f2, 10)
})

test_that("a_f4 = a_f5 = 0 recovers FF16 bit for bit", {
  p0 <- testing_parameters("FF16")
  env <- Environment("FF16")
  ctrl <- Control(node_density_coordinate = "birth_date")

  m_default <- trait_matrix(0.0825, "lma")
  ## Setting the parameters explicitly also exercises them as traits.
  m_zero <- cbind(m_default, a_f4 = 0, a_f5 = 0)

  hp <- default_hyperpar("FF16")
  out_default <- run(add_strategies(p0, m_default, hyperpar = hp,
                                    birth_rate = list(20)), env, ctrl)$solver
  out_zero <- run(add_strategies(p0, m_zero, hyperpar = hp,
                                 birth_rate = list(20)), env, ctrl)$solver

  expect_identical(out_zero$patch$offspring_production,
                   out_default$patch$offspring_production)
  expect_identical(out_zero$ode_times, out_default$ode_times)
  ## ... and still on the pinned regression target of test-model-ff16.R.
  expect_equal(out_zero$patch$offspring_production, 17.1406, tolerance = 1e-4)
})

test_that("RA is independent of a_f4 and a_f5 in full sun", {
  height <- 17
  reference <- ff16_ra_observed(ff16_strategy_with(), height, 1.0)
  expect_equal(reference, ff16_ra_expected(FF16_Model()$pars, height, 1.0))
  for (a_f4 in c(-0.5, 0, 0.5, 2)) {
    for (a_f5 in c(0, 0.5, 2)) {
      ## Exact: L = 1 makes L^a_f5 == 1 and hmat_eff == hmat for any values.
      expect_identical(ff16_ra_observed(ff16_strategy_with(a_f4, a_f5),
                                        height, 1.0), reference)
    }
  }
})

test_that("shade moves RA in the direction each parameter says", {
  height <- 17
  openness <- c(1.0, 0.9, 0.8, 0.7, 0.6)
  ra_of <- function(s) {
    vapply(openness, function(l) ff16_ra_observed(s, height, l), numeric(1))
  }

  ra_flat <- ra_of(ff16_strategy_with())
  expect_equal(ra_flat, rep(ra_flat[[1]], length(openness)))

  ## Shade delay: RA falls as light falls; a negative a_f4 brings it forward.
  ra_delay <- ra_of(ff16_strategy_with(a_f4 = 0.5))
  expect_true(all(diff(ra_delay) < 0))
  expect_identical(ra_delay[[1]], ra_flat[[1]])
  ra_early <- ra_of(ff16_strategy_with(a_f4 = -0.5))
  expect_true(all(diff(ra_early) > 0))

  ## Shade cap: a pure multiplier L^a_f5 on the full-sun value.
  ra_cap <- ra_of(ff16_strategy_with(a_f5 = 2))
  expect_true(all(diff(ra_cap) < 0))
  expect_equal(ra_cap / ra_flat, openness^2)
})

test_that("RA matches the closed form, with a_f1 and a_f2 varied too", {
  grid <- expand.grid(height = c(14, 17, 20),
                      openness = c(1.0, 0.85, 0.7),
                      a_f4 = c(-0.5, 0, 0.5),
                      a_f5 = c(0, 1.5),
                      a_f1 = c(1, 0.6),
                      a_f2 = c(50, 10))
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    s <- ff16_strategy_with(g$a_f4, g$a_f5, g$a_f1, g$a_f2)
    expect_equal(ff16_ra_observed(s, g$height, g$openness),
                 ff16_ra_expected(s$pars, g$height, g$openness),
                 tolerance = 1e-12,
                 info = paste(names(g), unlist(g), collapse = " "))
  }
})

test_that("the absorbing top layer refuses a light-reactive strategy", {
  ## No single height has every cohort above it at full allocation once
  ## allocation reads light, so the layer is refused rather than misplaced.
  p0 <- testing_parameters("FF16")
  ctrl <- Control(node_density_coordinate = "birth_date", absorb_epsilon = 0.02)
  m <- cbind(trait_matrix(0.0825, "lma"), a_f4 = -0.5)
  p <- add_strategies(p0, m, hyperpar = default_hyperpar("FF16"),
                      birth_rate = list(20))
  expect_error(run(p, Environment("FF16"), ctrl), "a_f4 = a_f5 = 0")
})

# ---------------------------------------------------------------------------
# Return concavity (a_f6): seed bought by allocation u is u (1 - a_f6 u)

test_that("a_f6 = 0 recovers FF16 bit for bit", {
  p0 <- testing_parameters("FF16")
  ctrl <- Control(node_density_coordinate = "birth_date")
  hp <- default_hyperpar("FF16")
  m <- trait_matrix(0.0825, "lma")
  a <- run(add_strategies(p0, m, hyperpar = hp, birth_rate = list(20)),
           Environment("FF16"), ctrl)$solver
  b <- run(add_strategies(p0, cbind(m, a_f6 = 0), hyperpar = hp,
                          birth_rate = list(20)), Environment("FF16"), ctrl)$solver
  expect_identical(b$patch$offspring_production, a$patch$offspring_production)
  expect_identical(b$ode_times, a$ode_times)
})

test_that("a_f6 scales seed output by 1 - a_f6 u and leaves growth alone", {
  height <- 17
  for (openness in c(1, 0.8)) {
    for (a_f6 in c(0.25, 0.75)) {
      s0 <- ff16_strategy_with(a_f4 = 0.3)
      s <- ff16_strategy_with(a_f4 = 0.3)
      s$pars$a_f6 <- a_f6
      u <- ff16_ra_expected(s$pars, height, openness)
      env <- Environment("FF16")
      env$set_fixed_environment(openness, 100)
      rates <- lapply(list(s0, s), function(st) {
        ind <- FF16_Individual(st)
        ind$set_state("height", height)
        ind$compute_rates(env)
        c(fecundity = ind$rate("fecundity"), height = ind$rate("height"))
      })
      expect_equal(rates[[2]][["fecundity"]] / rates[[1]][["fecundity"]],
                   1 - a_f6 * u, tolerance = 1e-12)
      expect_identical(rates[[2]][["height"]], rates[[1]][["height"]])
    }
  }
})
