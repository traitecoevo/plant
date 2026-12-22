# The marginal-return rules for reproductive allocation (a_f11, a_f12)
#
#   RA = a_f1 / (1 + exp(a_f2 * (rho - a_f11) / a_f13))
#
# with rho = d(net production) / d(live mass) the marginal return on growth
# [1 / yr], a_f11 its threshold (of either sign) and a_f13 the constant scale
# of return over which the switch is as sharp as a_f2 says. a_f12 selects the rule: 0 the height rule
# with its cues (everything before this file), 1 the local return (the next
# unit of leaf is assumed to see the light the crown sees now), 2 the return
# with light gain (the next unit of leaf sees the light a taller crown reaches
# in the stand as it is). Under 1 and 2 height does not enter the rule.

ff16_return_strategy <- function(..., collect_all_auxiliary = TRUE) {
  s <- FF16_Model()
  values <- list(...)
  for (n in names(values)) s$pars[[n]] <- values[[n]]
  s$collect_all_auxiliary <- collect_all_auxiliary
  s
}

ff16_return_individual <- function(s, height, env) {
  if (is.numeric(env)) {
    openness <- env
    env <- Environment("FF16")
    env$set_fixed_environment(openness, 100)
  }
  ind <- FF16_Individual(s)
  ind$set_state("height", height)
  ind$compute_rates(env)
  ind
}

## RA read back out of the rates: fecundity_dt = RA * dB/dt / (omega + a_f3)
## inverts exactly at a_f6 = 0.
ff16_return_ra <- function(s, height, env) {
  ind <- ff16_return_individual(s, height, env)
  net <- ind$aux("net_mass_production_dt")
  expect_gt(net, 0)
  ind$rate("fecundity") * (s$pars$omega + s$pars$a_f3) / net
}

ff16_return_expected <- function(pars, rho) {
  z <- pars$a_f2 * (rho - pars$a_f11) / pars$a_f13
  pars$a_f1 / (1 + exp(z / (1 + (z / 600)^8)^(1 / 8)))
}

## A stand's light environment, with shade that deepens towards the ground.
ff16_return_stand_environment <- function() {
  p0 <- testing_parameters("FF16")
  p0$max_patch_lifetime <- 30
  m <- trait_matrix(0.0825, "lma")
  res <- run(add_strategies(p0, m, hyperpar = default_hyperpar("FF16"),
                            birth_rate = list(20)),
             Environment("FF16"),
             Control(node_density_coordinate = "birth_date"))
  res$solver$patch$environment
}

test_that("the new parameters reach the strategy, and default to the height rule", {
  s <- FF16_Model()
  expect_identical(s$pars$a_f12, 0)
  expect_gt(s$pars$a_f11, 0)
  expect_identical(s$pars$a_f13, 0.25)
  s <- ff16_return_strategy(a_f11 = 0.3, a_f12 = 2)
  expect_identical(s$pars$a_f11, 0.3)
  expect_identical(s$pars$a_f12, 2)
})

test_that("the default threshold is the return of an open-grown default plant at 15.8 m", {
  s <- ff16_return_strategy()
  expect_equal(ff16_return_individual(s, 15.8, 1.0)$aux("marginal_return"),
               s$pars$a_f11, tolerance = 1e-10)
})

test_that("the defaults leave FF16 untouched, whatever the threshold", {
  ## a_f11 is not read under the height rule: rates are identical bit for bit.
  for (height in c(0.5, 8, 16, 19)) {
    for (openness in c(1, 0.6)) {
      base <- ff16_return_individual(FF16_Model(), height, openness)
      moved <- ff16_return_individual(
        ff16_return_strategy(a_f11 = 7, collect_all_auxiliary = FALSE),
        height, openness)
      expect_identical(moved$rates, base$rates)
      expect_identical(moved$aux("net_mass_production_dt"),
                       base$aux("net_mass_production_dt"))
    }
  }
  ## And collecting the auxiliary does not move a rate.
  expect_identical(ff16_return_individual(ff16_return_strategy(), 12, 0.7)$rates,
                   ff16_return_individual(FF16_Model(), 12, 0.7)$rates)
  expect_false("marginal_return" %in%
               ff16_return_individual(FF16_Model(), 12, 0.7)$aux_names)
})

test_that("the local return is the reference model's analytic derivative", {
  cmp <- make_reference_plant("FF16")
  s <- ff16_return_strategy()
  for (height in c(0.5, 3, 8, 15.8, 20)) {
    for (openness in c(1, 0.6, 0.3)) {
      ## Under the height rule the auxiliary records the local return.
      got <- ff16_return_individual(s, height, openness)$aux("marginal_return")
      expect_equal(got, cmp$MarginalReturn(cmp$traits, height, openness),
                   tolerance = 1e-6)
      ## The same number is what rule 1 reads.
      expect_equal(ff16_return_individual(ff16_return_strategy(a_f12 = 1),
                                          height, openness)$aux("marginal_return"),
                   got, tolerance = 1e-12)
    }
  }
})

test_that("in uniform light the two returns are the same", {
  for (height in c(0.5, 8, 15.8)) {
    for (openness in c(1, 0.5)) {
      local <- ff16_return_individual(ff16_return_strategy(a_f12 = 1),
                                      height, openness)$aux("marginal_return")
      gain <- ff16_return_individual(ff16_return_strategy(a_f12 = 2),
                                     height, openness)$aux("marginal_return")
      expect_equal(gain, local, tolerance = 1e-9)
    }
  }
})

test_that("under a stand the return with light gain is the larger, and is the outside difference", {
  env <- ff16_return_stand_environment()
  cmp <- make_reference_plant("FF16")
  state <- env$light_availability$state
  ## a height inside the shaded part of the profile, where light rises upward
  height <- 0.5 * max(state[, "height"][state[, "light_availability"] < 0.9])
  expect_gt(height, 0.5)
  local <- ff16_return_individual(ff16_return_strategy(a_f12 = 1),
                                  height, env)$aux("marginal_return")
  gain <- ff16_return_individual(ff16_return_strategy(a_f12 = 2),
                                 height, env)$aux("marginal_return")
  expect_gt(gain, local)
  ## An independent difference of production along the fixed light profile,
  ## at a step ten times the model's, against the reference model's live mass.
  d <- 1e-3
  net <- function(h) {
    ff16_return_individual(ff16_return_strategy(), h, env)$aux("net_mass_production_dt")
  }
  live <- function(h) cmp$LiveMass(cmp$traits, cmp$LeafArea(h))
  outside <- (net(height * (1 + d)) - net(height * (1 - d))) /
    (live(height * (1 + d)) - live(height * (1 - d)))
  expect_equal(gain, outside, tolerance = 1e-3)
  expect_gt(abs(outside - local), 100 * abs(gain - outside))
})

test_that("allocation switches at the threshold, and is the closed form", {
  cmp <- make_reference_plant("FF16")
  ## the last case has a negative return: a threshold can be of either sign
  cases <- list(c(6, 1), c(12, 1), c(15.8, 1), c(6, 0.6), c(15.8, 0.6))
  for (rule in c(1, 2)) {
    for (case in cases) {
      {
        height <- case[[1]]
        openness <- case[[2]]
        rho <- ff16_return_individual(ff16_return_strategy(a_f12 = rule),
                                      height, openness)$aux("marginal_return")
        ## exactly half of a_f1 where the return equals the threshold
        s <- ff16_return_strategy(a_f12 = rule, a_f11 = rho, a_f1 = 0.8)
        expect_equal(ff16_return_ra(s, height, openness), 0.4, tolerance = 1e-10)
        for (offset in c(-0.02, -0.004, 0.004, 0.02)) {
          s <- ff16_return_strategy(a_f12 = rule, a_f11 = rho + offset, a_f1 = 0.8)
          got <- ff16_return_ra(s, height, openness)
          expect_equal(got, ff16_return_expected(s$pars, rho), tolerance = 1e-10)
          ## the reference model carries the same rule
          for (n in c("a_f1", "a_f2", "a_f11", "a_f13")) {
            assign(paste0("p.", n), s$pars[[n]], envir = cmp)
          }
          expect_equal(cmp$ReproductiveAllocationReturn(rho), got, tolerance = 1e-10)
          ## and the auxiliary records what was applied
          expect_equal(ff16_return_individual(s, height, openness)$aux(
            "fraction_allocation_reproduction"), got, tolerance = 1e-12)
        }
        ## a return above the threshold: growing; below it: reproducing
        expect_lt(ff16_return_ra(ff16_return_strategy(a_f12 = rule, a_f11 = rho - 0.15),
                                 height, openness), 1e-9)
        expect_equal(ff16_return_ra(ff16_return_strategy(a_f12 = rule, a_f11 = rho + 0.15),
                                    height, openness), 1, tolerance = 1e-9)
        ## the scale sets the sharpness: a wider scale is a blunter switch
        blunt <- ff16_return_strategy(a_f12 = rule, a_f11 = rho + 0.004, a_f13 = 1)
        sharp <- ff16_return_strategy(a_f12 = rule, a_f11 = rho + 0.004, a_f13 = 0.05)
        expect_gt(ff16_return_ra(sharp, height, openness),
                  ff16_return_ra(blunt, height, openness))
      }
    }
  }
})

test_that("a seedling's very large return gives no allocation and finite rates", {
  for (rule in c(1, 2)) {
    for (a_f2 in c(50, 500)) {
      s <- ff16_return_strategy(a_f12 = rule, a_f11 = 1e-3, a_f2 = a_f2,
                                a_f13 = 0.01)
      ind <- ff16_return_individual(s, 0.4, 1.0)
      ## the unsaturated exponent would overflow
      expect_gt(a_f2 * (ind$aux("marginal_return") - s$pars$a_f11) / s$pars$a_f13,
                1000)
      expect_true(all(is.finite(ind$rates)))
      expect_lt(ind$aux("fraction_allocation_reproduction"), 1e-200)
      expect_gt(ind$rate("height"), 0)
    }
  }
})

test_that("in the open the local rule switches where a height rule with that hmat does", {
  ## The return falls with height in the open, so a threshold is a height.
  heights <- seq(4, 19, by = 1)
  s0 <- ff16_return_strategy()
  rho <- vapply(heights, function(h) {
    ff16_return_individual(s0, h, 1.0)$aux("marginal_return")
  }, numeric(1))
  expect_true(all(diff(rho) < 0))
  h_star <- 12
  theta <- ff16_return_individual(s0, h_star, 1.0)$aux("marginal_return")
  by_return <- ff16_return_strategy(a_f12 = 1, a_f11 = theta)
  by_height <- ff16_return_strategy(hmat = h_star)
  expect_equal(ff16_return_ra(by_return, h_star, 1.0),
               ff16_return_ra(by_height, h_star, 1.0), tolerance = 1e-10)
  ra <- vapply(heights, function(h) ff16_return_ra(by_return, h, 1.0), numeric(1))
  expect_true(all(diff(ra) >= 0))
  expect_lt(ra[heights == 8], 1e-3)
  expect_gt(ra[heights == 16], 0.999)
})

test_that("strategies outside the rules' meaning are refused", {
  refused <- function(..., message) {
    s <- ff16_return_strategy(...)
    expect_error(FF16_Individual(s), message)
  }
  refused(a_f12 = 3, message = "a_f12 must be 0")
  refused(a_f12 = 0.5, message = "a_f12 must be 0")
  refused(a_f12 = -1, message = "a_f12 must be 0")
  refused(a_f11 = Inf, message = "a_f11 must be finite")
  refused(a_f13 = 0, message = "a_f13 must be positive")
  refused(a_f13 = -0.25, a_f12 = 1, message = "a_f13 must be positive")
  ## A threshold at or below zero is a strategy: grow until production stops
  ## rising, or past it.
  expect_silent(FF16_Individual(ff16_return_strategy(a_f11 = 0, a_f12 = 1)))
  expect_silent(FF16_Individual(ff16_return_strategy(a_f11 = -0.02, a_f12 = 2)))
  for (name in c("a_f4", "a_f5", "a_f7", "a_f8", "a_f9")) {
    args <- list(a_f12 = 1, 0.2, message = "must all be zero under them")
    names(args)[[2]] <- name
    do.call(refused, args)
  }
  ## The cues remain a strategy under the height rule.
  expect_silent(FF16_Individual(ff16_return_strategy(a_f8 = 0.2)))
  expect_silent(FF16_Individual(ff16_return_strategy(a_f12 = 2)))
})

test_that("the absorbing top layer refuses a marginal-return strategy", {
  p0 <- testing_parameters("FF16")
  ctrl <- Control(node_density_coordinate = "birth_date", absorb_epsilon = 0.02)
  for (rule in c(1, 2)) {
    m <- cbind(trait_matrix(0.0825, "lma"), a_f12 = rule)
    p <- add_strategies(p0, m, hyperpar = default_hyperpar("FF16"),
                        birth_rate = list(20))
    expect_error(run(p, Environment("FF16"), ctrl), "a_f12 = 0")
  }
})

test_that("a stand runs under each rule, and light gain delays reproduction", {
  p0 <- testing_parameters("FF16")
  p0$max_patch_lifetime <- 30
  ctrl <- Control(node_density_coordinate = "birth_date")
  hp <- default_hyperpar("FF16")
  ## the threshold at which an open-grown plant of this lma switches at 6 m
  s6 <- add_strategies(p0, trait_matrix(0.0825, "lma"), hyperpar = hp,
                       birth_rate = list(20))$strategies[[1]]
  s6$collect_all_auxiliary <- TRUE
  theta <- ff16_return_individual(s6, 6, 1.0)$aux("marginal_return")
  run_with <- function(rule, record = "none") {
    m <- cbind(trait_matrix(0.0825, "lma"), a_f12 = rule, a_f11 = theta)
    run(add_strategies(p0, m, hyperpar = hp, birth_rate = list(20)),
        Environment("FF16"), ctrl)$solver$patch$offspring_production
  }
  local <- run_with(1)
  gain <- run_with(2)
  expect_true(is.finite(local) && local > 0)
  expect_true(is.finite(gain) && gain > 0)
  expect_false(isTRUE(all.equal(local, gain)))
})
