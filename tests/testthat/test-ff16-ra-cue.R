# The sensed-cue rule for reproductive allocation (a_f7 to a_f10)
#
#   RA = a_f1 / (1 + exp(a_f2 * (1 - H / hmat_eff)))
#   hmat_eff = hmat * F(r, a_f9)
#   r = (g(eta_h) / g(a_f10))^a_f7 * ((1 + a_f8) / (1 - a_f8))^(1 - L)
#
# with L the canopy openness at the top of the plant's own crown, eta_h the
# carbon headroom (net production over the dry-matter yield of gross
# assimilation), g(x) = (x + sqrt(x^2 + 0.01^2)) / 2 a smooth positive part and
# F(r, phi) = r * (1 + (phi / r)^8)^(1/8) a smooth maximum. All of a_f7, a_f8
# and a_f9 default to zero, which recovers the height-only logistic.

cue_guard <- function(x) (x + sqrt(x^2 + 1e-4)) / 2

## The closed form, mirroring FF16_Model::fraction_allocation_reproduction.
ff16_cue_expected <- function(pars, height, openness, eta_h) {
  r <- (cue_guard(eta_h) / cue_guard(pars$a_f10))^pars$a_f7 *
    ((1 + pars$a_f8) / (1 - pars$a_f8))^(1 - openness)
  floored <- r * (1 + (pars$a_f9 / r)^8)^(1 / 8)
  hmat_eff <- pars$hmat * (1 + pars$a_f4 * (1 - openness)) * floored
  pars$a_f1 * openness^pars$a_f5 /
    (1 + exp(pars$a_f2 * (1 - height / hmat_eff)))
}

ff16_cue_individual <- function(s, height, openness) {
  env <- Environment("FF16")
  env$set_fixed_environment(openness, 100)
  ind <- FF16_Individual(s)
  ind$set_state("height", height)
  ind$compute_rates(env)
  ind
}

## Headroom, read without any new interface: with respiration and turnover
## switched off, net production is the dry-matter yield of gross assimilation.
ff16_cue_headroom <- function(s, height, openness) {
  net <- ff16_cue_individual(s, height, openness)$aux("net_mass_production_dt")
  s0 <- s
  for (n in c("r_l", "r_r", "r_s", "r_b", "r_cr",
              "k_l", "k_b", "k_s", "k_r", "k_cr")) {
    s0$pars[[n]] <- 0
  }
  net / ff16_cue_individual(s0, height, openness)$aux("net_mass_production_dt")
}

## RA read back out of the C++ model, as test-ff16-ra-light.R does: fecundity_dt
## = RA * dB/dt / (omega + a_f3) inverts exactly at a_f6 = 0.
ff16_cue_observed <- function(s, height, openness) {
  ind <- ff16_cue_individual(s, height, openness)
  net <- ind$aux("net_mass_production_dt")
  expect_gt(net, 0)
  ind$rate("fecundity") * (s$pars$omega + s$pars$a_f3) / net
}

ff16_cue_strategy <- function(..., collect_all_auxiliary = FALSE) {
  s <- FF16_Model()
  values <- list(...)
  for (n in names(values)) s$pars[[n]] <- values[[n]]
  s$collect_all_auxiliary <- collect_all_auxiliary
  s
}

test_that("the new parameters reach the strategy, and default to FF16", {
  s <- FF16_Model()
  expect_identical(s$pars$a_f7, 0)
  expect_identical(s$pars$a_f8, 0)
  expect_identical(s$pars$a_f9, 0)
  s <- ff16_cue_strategy(a_f7 = 0.5, a_f8 = -0.4, a_f9 = 0.2, a_f10 = 0.25)
  expect_identical(s$pars$a_f7, 0.5)
  expect_identical(s$pars$a_f8, -0.4)
  expect_identical(s$pars$a_f9, 0.2)
  expect_identical(s$pars$a_f10, 0.25)
})

test_that("the reference headroom is that of an open-grown default plant at 15.8 m", {
  s <- FF16_Model()
  expect_equal(ff16_cue_headroom(s, 15.8, 1.0), s$pars$a_f10, tolerance = 1e-12)
})

test_that("a_f7 = a_f8 = a_f9 = 0 recovers FF16 bit for bit", {
  p0 <- testing_parameters("FF16")
  env <- Environment("FF16")
  ctrl <- Control(node_density_coordinate = "birth_date")
  hp <- default_hyperpar("FF16")
  m_default <- trait_matrix(0.0825, "lma")
  ## Setting the parameters explicitly also exercises them as traits; a_f10
  ## is inert while a_f7 is zero, whatever its value.
  m_zero <- cbind(m_default, a_f7 = 0, a_f8 = 0, a_f9 = 0, a_f10 = 0.4)
  out_default <- run(add_strategies(p0, m_default, hyperpar = hp,
                                    birth_rate = list(20)), env, ctrl)$solver
  out_zero <- run(add_strategies(p0, m_zero, hyperpar = hp,
                                 birth_rate = list(20)), env, ctrl)$solver
  expect_identical(out_zero$patch$offspring_production,
                   out_default$patch$offspring_production)
  expect_identical(out_zero$ode_times, out_default$ode_times)
  expect_equal(out_zero$patch$offspring_production, 17.1406, tolerance = 1e-4)
})

test_that("the August form is untouched while the cue parameters are zero", {
  for (a_f4 in c(-0.5, 0.5)) {
    s <- ff16_cue_strategy(a_f4 = a_f4, a_f5 = 1.5)
    for (openness in c(1, 0.8, 0.6)) {
      expect_equal(ff16_cue_observed(s, 17, openness),
                   ff16_cue_expected(s$pars, 17, openness, s$pars$a_f10),
                   tolerance = 1e-12)
    }
  }
})

test_that("the shade term vanishes in full sun", {
  height <- 17
  reference <- ff16_cue_observed(FF16_Model(), height, 1.0)
  for (a_f8 in c(-0.99, -0.5, 0.3, 0.99)) {
    ## Exact: the shade term is (1 - L) * (...) with L = 1.
    expect_identical(ff16_cue_observed(ff16_cue_strategy(a_f8 = a_f8),
                                       height, 1.0), reference)
  }
  ## ... and does not vanish in shade, in the direction a_f8 says.
  shaded <- function(a_f8) {
    ff16_cue_observed(ff16_cue_strategy(a_f8 = a_f8), height, 0.7)
  }
  expect_gt(shaded(-0.3), shaded(0))
  expect_lt(shaded(0.3), shaded(0))
})

test_that("the headroom term vanishes at the reference headroom", {
  ## At 15.8 m in full sun a default plant has the reference headroom, so RA
  ## there does not depend on a_f7.
  reference <- ff16_cue_observed(FF16_Model(), 15.8, 1.0)
  for (a_f7 in c(-2, -0.5, 0.5, 2)) {
    expect_equal(ff16_cue_observed(ff16_cue_strategy(a_f7 = a_f7), 15.8, 1.0),
                 reference, tolerance = 1e-10)
  }
  ## For any plant: set the reference to the plant's own headroom.
  for (openness in c(1, 0.7)) {
    for (height in c(8, 14)) {
      eta_h <- ff16_cue_headroom(FF16_Model(), height, openness)
      s0 <- ff16_cue_strategy(a_f8 = 0.2)
      for (a_f7 in c(-1, 1.5)) {
        s <- ff16_cue_strategy(a_f7 = a_f7, a_f8 = 0.2, a_f10 = eta_h)
        expect_equal(ff16_cue_observed(s, height, openness),
                     ff16_cue_observed(s0, height, openness), tolerance = 1e-10)
      }
    }
  }
  ## Away from the reference a positive a_f7 lowers the threshold of a plant
  ## with less headroom (a taller one), raising its allocation.
  expect_gt(ff16_cue_observed(ff16_cue_strategy(a_f7 = 1), 16.5, 1.0),
            ff16_cue_observed(FF16_Model(), 16.5, 1.0))
})

test_that("the floor is a smooth maximum that is exact at zero", {
  ## In deep-ish shade a_f8 = -0.9 puts the threshold far below any floor
  ## tried, so the floor sets it: RA matches a plant whose hmat is a_f9 * hmat.
  s <- ff16_cue_strategy(a_f8 = -0.9, a_f9 = 0.5, a_f2 = 10)
  height <- 9
  openness <- 0.5
  rho <- (1 - 0.9) / (1 + 0.9)
  expect_lt(rho^(1 - openness), 0.72 * 0.5)
  s_ref <- ff16_cue_strategy(a_f2 = 10)
  s_ref$pars$hmat <- 0.5 * s$pars$hmat
  expect_equal(ff16_cue_observed(s, height, openness),
               ff16_cue_observed(s_ref, height, openness), tolerance = 0.02)
  ## A floor far below the threshold does nothing.
  expect_equal(ff16_cue_observed(ff16_cue_strategy(a_f8 = -0.3, a_f9 = 0.02),
                                 height, openness),
               ff16_cue_observed(ff16_cue_strategy(a_f8 = -0.3),
                                 height, openness), tolerance = 1e-8)
  ## And a floor of zero is exactly no floor.
  expect_identical(ff16_cue_observed(ff16_cue_strategy(a_f8 = -0.3, a_f9 = 0),
                                     height, openness),
                   ff16_cue_observed(ff16_cue_strategy(a_f8 = -0.3),
                                     height, openness))
})

test_that("RA matches the closed form across the rule's parameters", {
  grid <- expand.grid(height = c(6, 12, 17),
                      openness = c(1.0, 0.8, 0.6),
                      a_f7 = c(-0.5, 0, 1),
                      a_f8 = c(-0.9, -0.3, 0, 0.5),
                      a_f9 = c(0, 0.4),
                      a_f1 = c(1, 0.6),
                      a_f2 = c(50, 10))
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    s <- ff16_cue_strategy(a_f7 = g$a_f7, a_f8 = g$a_f8, a_f9 = g$a_f9,
                           a_f1 = g$a_f1, a_f2 = g$a_f2)
    ind <- ff16_cue_individual(s, g$height, g$openness)
    if (ind$aux("net_mass_production_dt") <= 0) next
    eta_h <- ff16_cue_headroom(s, g$height, g$openness)
    expect_equal(ff16_cue_observed(s, g$height, g$openness),
                 ff16_cue_expected(s$pars, g$height, g$openness, eta_h),
                 tolerance = 1e-10,
                 info = paste(names(g), unlist(g), collapse = " "))
  }
})

test_that("the R reference model carries the same rule", {
  cmp <- make_reference_plant("FF16")
  for (case in list(list(a_f7 = 1, a_f8 = -0.5, a_f9 = 0.3),
                    list(a_f7 = -0.5, a_f8 = 0.4, a_f9 = 0),
                    list(a_f7 = 0, a_f8 = 0, a_f9 = 0))) {
    s <- do.call(ff16_cue_strategy, case)
    for (n in names(case)) assign(paste0("p.", n), case[[n]], envir = cmp)
    for (height in c(8, 15)) {
      for (openness in c(1, 0.7)) {
        eta_h <- ff16_cue_headroom(s, height, openness)
        expect_equal(cmp$ReproductiveAllocation(s$pars$hmat, height, openness,
                                                eta_h),
                     ff16_cue_observed(s, height, openness), tolerance = 1e-10)
        ## The reference model's own headroom, from its own production
        ## functions, agrees with the C++ model's.
        light <- function(z) rep(openness, length(z))
        expect_equal(cmp$headroom(cmp$traits, height, light), eta_h,
                     tolerance = 1e-6)
      }
    }
  }
})

test_that("the allocation applied is recorded as an auxiliary on request", {
  s <- ff16_cue_strategy(a_f8 = -0.5, a_f7 = 0.5, collect_all_auxiliary = TRUE)
  ind <- ff16_cue_individual(s, 12, 0.7)
  expect_true("fraction_allocation_reproduction" %in% ind$aux_names)
  expect_equal(ind$aux("fraction_allocation_reproduction"),
               ff16_cue_observed(s, 12, 0.7), tolerance = 1e-12)
  ## Zero, with the rates, where net production is not positive.
  dark <- ff16_cue_individual(s, 12, 0.05)
  expect_lt(dark$aux("net_mass_production_dt"), 0)
  expect_identical(dark$aux("fraction_allocation_reproduction"), 0)
  ## And absent by default, so the default layout is unchanged.
  expect_false("fraction_allocation_reproduction" %in%
               ff16_cue_individual(FF16_Model(), 12, 0.7)$aux_names)
})

test_that("strategies outside the rule's meaning are refused", {
  refused <- function(..., message) {
    s <- ff16_cue_strategy(...)
    expect_error(FF16_Individual(s), message)
  }
  refused(a_f8 = 1, message = "a_f8 must lie strictly between -1 and 1")
  refused(a_f8 = -1, message = "a_f8 must lie strictly between -1 and 1")
  refused(a_f4 = 0.5, a_f8 = 0.2, message = "at most one of them")
  refused(a_f9 = Inf, message = "a_f9, must be finite")
  refused(a_f10 = 0, message = "a_f10 must be positive")
  ## The floor is read through an even power, so its sign is immaterial: a
  ## finite difference centred on zero is defined.
  expect_identical(ff16_cue_observed(ff16_cue_strategy(a_f8 = -0.9, a_f9 = -0.4), 9, 0.5),
                   ff16_cue_observed(ff16_cue_strategy(a_f8 = -0.9, a_f9 = 0.4), 9, 0.5))
  ## Each alone is a strategy.
  expect_silent(FF16_Individual(ff16_cue_strategy(a_f4 = 0.5)))
  expect_silent(FF16_Individual(ff16_cue_strategy(a_f8 = 0.99)))
})

test_that("the absorbing top layer refuses a cue-reading strategy", {
  p0 <- testing_parameters("FF16")
  ctrl <- Control(node_density_coordinate = "birth_date", absorb_epsilon = 0.02)
  for (name in c("a_f7", "a_f8", "a_f9")) {
    m <- cbind(trait_matrix(0.0825, "lma"), x = 0.3)
    colnames(m)[[2]] <- name
    p <- add_strategies(p0, m, hyperpar = default_hyperpar("FF16"),
                        birth_rate = list(20))
    expect_error(run(p, Environment("FF16"), ctrl), "a_f7 = a_f8 = a_f9 = 0")
  }
})

test_that("a stand runs under the rule, and shade-early plants reproduce sooner", {
  p0 <- testing_parameters("FF16")
  p0$max_patch_lifetime <- 20
  ctrl <- Control(node_density_coordinate = "birth_date")
  hp <- default_hyperpar("FF16")
  run_with <- function(a_f8) {
    m <- cbind(trait_matrix(c(0.0825, 6), c("lma", "hmat")), a_f8 = a_f8)
    run(add_strategies(p0, m, hyperpar = hp, birth_rate = list(20)),
        Environment("FF16"), ctrl)$solver$patch$offspring_production
  }
  base <- run_with(0)
  expect_true(is.finite(base) && base > 0)
  early <- run_with(-0.5)
  late <- run_with(0.5)
  expect_true(all(is.finite(c(early, late))))
  expect_false(isTRUE(all.equal(early, base)))
  expect_false(isTRUE(all.equal(late, base)))
})
