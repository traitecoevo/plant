test_that("Defaults", {
  # Biological parameters now live in the nested `pars` sub-object.
  expected_pars <- list(
    a_l2     = 0.306,
    S_D   = 0.25,
    a_y      = 0.7,
    a_l1     = 5.44,
    a_r1     = 0.07,
    a_cr1    = 0,
    a_b1      = 0.17,
    r_b   = 8024 / 608,
    r_cr  = 4012/608,
    r_l   = 39.27 / 0.1978791,
    r_r   = 217,
    r_s   = 4012/608,
    a_f3  = 3.0*3.8e-5,
    a_bio  = 0.0245,
    d_I   = 0.01,
    a_dG1   = 5.5,
    a_dG2   = 20,
    a_st1 = 0.10,
    a_st2 = 0.10,
    a_st3 = 0.8,
    storage_relaxation_offset = 7 / 365,
    a_sw = 0.0,
    a_pl0 = 0.0,
    a_pl1 = 0.0,
    a_pl2 = 0.2,
    a_pl3 = 0.05,
    a_pl4 = 3.0,
    a_f1   = 1,
    a_f2   = 50,
    a_d0   = 0.1,
    eta    = 12,
    hmat   = 16.5958691,
    k_b    = 0.2,
    k_l   = 0.4565855,
    k_cr   = 0.2,
    k_r    = 1,
    k_s   = 0.2,
    lma    = 0.1978791,
    rho    = 608,
    omega  = 3.8e-5,
    theta_tip = 1.0/4669,
    k_I = 0.5,
    vcmax_25 = 96,
    stem_P50 = 2.8887256653360196,
    # Terminal-segment conductivity: the old whole-stem 1, back-derived so
    # resistance is unchanged at TF24_H_ANCHOR. Ratio 2.9782.
    K_s = 0.33577377016801868,
    stem_c = 2.04,
    stem_b = 2.8887256653360196 / (-log(1 - 50.0 / 100.0))^(1 / 2.04),
    psi_crit = 2.8887256653360196 / (-log(1 - 50.0 / 100.0))^(1 / 2.04) * log(1/0.05)^(1/2.04),
    TF24_beta2 = 1.5,
    TF24_cost_scale = 7.5,
    TF24_floor_lambda_o = 0,
    jmax_25 = 157.44,
    R_d_25 = 1.44,
    phi_J = 0.3 / 0.85,
    curv_fact_elec_trans = 0.7,
    curv_fact_colim = 0.99,
    root_depth_shape_eta = 1,
    # (root_P50, root_c) is the pair the model carries; root_b and root_psi_crit
    # are derived from it here the way TF24_Pars derives them, rather than pinned
    # as literals. phylloptim takes the same pair and derives both itself, so a
    # literal here would be a third spelling free to disagree with both.
    root_P50 = 3.4,
    root_c = 2.680147,
    root_b = 3.4 / (-log(1 - 50.0 / 100.0))^(1 / 2.680147),
    root_psi_crit = (3.4 / (-log(1 - 50.0 / 100.0))^(1 / 2.680147)) *
                      log(1 / 0.05)^(1 / 2.680147),
    rooting_depth_max = 1.5,
    # Stem hydraulic path. theta_c is 0, a uniform stem, so theta_tip is also
    # the whole-stem Huber value. See plant/models/stem_hydraulics.h.
    D_c = 0.2,
    theta_c = 0,
    L_tip = 0.02,
    recruitment_decay = 0,
    use_energy_balance = 0,
    d = 0.05,
    alpha_PAR = 0.85,
    alpha_NIR = 0.2,
    L_crown = 2.0,
    g_min = 0.0,
    use_stem_gravity = 1)

  # Top-level strategy fields: the pars sub-object plus infrastructure.
  expected_top <- c("pars", "control", "collect_all_auxiliary",
                    "birth_rate_x", "birth_rate_y", "is_variable_birth_rate",
                    "birth_rate_interpolation")

  s <- TF24_Model()
  expect_inherits(s, "TF24_Model")

  expect_identical(sort(names(s)), sort(expected_top))
  expect_identical(s$control, Control())
  expect_identical(s$collect_all_auxiliary, FALSE)
  expect_identical(s$birth_rate_x, numeric(0))
  expect_identical(s$birth_rate_y, c(1.0))
  expect_identical(s$is_variable_birth_rate, FALSE)

  pars_keys <- sort(names(expected_pars))
  expect_identical(sort(names(s$pars)), pars_keys)
  expect_identical(unclass(s$pars)[pars_keys], expected_pars[pars_keys])
})

test_that("TF24 collect_all_auxiliary option", {

  s <- TF24_Model()
  p <- TF24_Individual(s)
  expect_equal(p$aux_size, 16)
  expect_equal(length(p$internals$auxs), 16)
expect_equal(p$aux_names, c(
    "competition_effect",
    "height_inverse",
    "net_mass_production_dt",
    "root_mass",
    "opt_psi_leaf",
    "opt_root_psi",
    "transpiration",
    "E_up_",
    "profit",
    "shadow_cost",
    "stom_cond_CO2",
    "assimilation",
    "Tleaf", "leaf_marginal_return", "sapwood_marginal_return",
    "maintenance_flux"
  ))

  s <- TF24_Model(collect_all_auxiliary=TRUE)
  expect_true(s$collect_all_auxiliary)
  p <- TF24_Individual(s)
  expect_equal(p$aux_size, 17)
  expect_equal(length(p$internals$auxs), 17)
  expect_equal(p$aux_names, c(
    "competition_effect",
    "height_inverse",
    "net_mass_production_dt",
    "root_mass",
    "opt_psi_leaf",
    "opt_root_psi",
    "transpiration",
    "E_up_",
    "profit",
    "shadow_cost",
    "stom_cond_CO2",
    "assimilation",
    "Tleaf", "leaf_marginal_return", "sapwood_marginal_return",
    "maintenance_flux", "area_sapwood"
  ))
})

test_that("TF24_Model hyper-parameterisation", {
  s <- TF24_Model()

  # lma
  lma <- c(0.1,1)
  ret <- default_hyperpar("TF24")(trait_matrix(lma, "lma"), s)

  expect_true(all(c("lma", "k_l", "r_l") %in% colnames(ret)))
  expect_equal(ret[, "lma"], lma)
  expect_equal(ret[, "k_l"], c(1.46678,0.028600), tolerance=1e-5)
  expect_equal(ret[, "r_l"], c(505.331, 220.633), tolerance=1e-5)

  # wood density
  rho <- c(200,300)
  tf24_hyperpar_rho <- default_hyperpar("TF24", B_hks2 = 1)
  ret <- tf24_hyperpar_rho(trait_matrix(rho, "rho"), s)
  expect_true(all(c("rho", "TF24_cost_scale", "r_s", "r_b") %in% colnames(ret)))
  expect_equal(ret[, "rho"], rho)
  expect_equal(ret[, "TF24_cost_scale"], 7.5 * (rho / 608)^(-1), tolerance = 1e-8)
  expect_equal(ret[, "r_s"], c(20.06000,13.37333), tolerance=1e-5)
  expect_equal(ret[, "r_b"], 2*ret[, "r_s"])

  # vcmax
  vcmax_25 <- c(0, 50,100)
  ret <- default_hyperpar("TF24")(trait_matrix(vcmax_25, "vcmax_25"), s)
  expect_true("r_l" %in% colnames(ret))
  # Leaf nitrogen is how r_l is built, not a parameter of its own (#611).
  expect_false("nmass_l" %in% colnames(ret))
  expect_equal(ret[, "vcmax_25"], vcmax_25)
  expect_equal(ret[, "r_l"], c(271.2375, 311.6662, 352.0949), tolerance=1e-5)
  
  # seed mass
  omega <- 3.8e-5*c(1,2,3)
  ret <- default_hyperpar("TF24")(trait_matrix(omega, "omega"), s)
  expect_true(all(c("omega", "a_f3") %in% colnames(ret)))
  expect_equal(ret[, "omega"], omega)
  expect_equal(ret[, "a_f3"], 3*omega)


  ## Empty trait matrix:
  ret <- default_hyperpar("TF24")(trait_matrix(numeric(0), "lma"), s)
  expect_equal(ret, trait_matrix(numeric(0), "lma"))
})

test_that("the TF24 trade-off function at the default traits keeps the default stem curve", {
  ## A strategy built from traits and the bare default must share one
  ## vulnerability curve (#611). r_l still differs (#579).
  s <- TF24_Model()
  ret <- default_hyperpar("TF24")(trait_matrix(s$pars$K_s, "K_s"), s, filter = FALSE)
  for (v in c("stem_P50", "stem_c", "stem_b", "psi_crit")) {
    expect_equal(unname(ret[1, v]), s$pars[[v]], tolerance = 1e-14, info = v)
  }
})

test_that("the TF24 trade-off function no longer produces a_p1/a_p2 and k_I does not affect output", {
  m <- trait_matrix(c(0.1, 0.2), "lma")
  s <- TF24_Model()
  ret <- default_hyperpar("TF24")(m, s)

  ## Legacy assimilation parameters a_p1/a_p2 are no longer derived by the
  ## hyperpar function (they remain strategy-level constants, not traits).
  expect_false("a_p1" %in% colnames(ret))
  expect_false("a_p2" %in% colnames(ret))

  ## k_I is no longer used inside the hyperpar function, so varying it in the
  ## strategy does not change the hyperpar output.
  s2 <- TF24_Model()
  s2$pars$k_I <- 0.8
  ret2 <- default_hyperpar("TF24")(m, s2)
  expect_equal(ret, ret2)
})

test_that("narea calculation", {
  x <- c(1.38, 3.07, 2.94)
  p0 <- TF24_Parameters()
  m <- trait_matrix(x, "hmat")
  expect_silent(sl <- plant:::generate_strategy(p0, m, hyperpar = default_hyperpar("TF24"), birth_rate = 1.0))

  cmp <- lapply(x, function(xi) generate_strategy(p0, trait_matrix(xi, "hmat"), hyperpar = default_hyperpar("TF24"), birth_rate = 1.0)[[1]])
  expect_equal(sl, cmp)
})

# integration test - runs a full patch meta-population
# the offspring arrival produced integrates all demographic behaviours

test_that("offspring arrival", {

  # This drives a full patch through every demographic process and pins the
  # resulting offspring production so the numbers cannot drift silently.
  #
  # We deliberately use a short patch (max_patch_lifetime = 5) and a low
  # height-at-maturity (hmat = 5) rather than the model defaults. Lowering hmat
  # lets plants mature and reproduce *within* the short patch, so offspring
  # production sits at an O(10) magnitude (it was O(100) before the NSC storage
  # pool of #517 gated growth on reserves, which slows maturation). That matters
  # for the regression:
  # at the default hmat over so short a patch, reproduction underflows towards
  # zero, and an `expect_equal(tolerance = ...)` against a near-zero target
  # degenerates into a vacuous absolute comparison that any small number passes.
  # The short, low-hmat configuration also cuts TF24's integration time by
  # roughly 7x (TF24 is costly per step -- each rate evaluation runs the
  # root-collar-psi leaf optimisation) while keeping the test a genuine
  # end-to-end check.
  #
  # Tolerance is 2e-2 (relative), not machine-epsilon: offspring_production is an
  # integrated deterministic output, so per-step FMA/rounding differences
  # accumulate across
  # architectures. Under the NSC reserve-gated growth of #517 the growth rate
  # passes through exp/sqrt/logistic terms (the reserve gate and smooth
  # positive-part of net production), which are more platform-sensitive than the
  # old linear growth -- the observed macOS/Windows spread here is ~1e-3, up from
  # ~1e-5 for the pre-#517 model. 2e-2 absorbs that with margin while still
  # catching any real regression, which moves these values by whole units or
  # orders of magnitude.
  p0 <- testing_parameters("TF24")
  env <- Environment("TF24")
  # The height arm of the comparison below, named explicitly: TF24's default is
  # now the birth-date coordinate ("auto" resolves to it), so a bare Control()
  # here would silently run both arms in the same coordinate and compare a
  # number against itself.
  ctrl <- Control(node_density_coordinate = "height")
  p0$max_patch_lifetime <- 5

  # one species
  p1 <- add_strategies(p0, trait_matrix(c(0.0825, 5), c("lma", "hmat")),
                       hyperpar = default_hyperpar("TF24"), birth_rate = list(20))

  out <- run(p1, env, ctrl)
  expect_equal(out$offspring_production, 10.95408575, tolerance = 2e-2)

  # two species: the second strategy has a moderately higher lma (0.10 vs
  # 0.0825), so it grows more slowly and is more heavily shaded. We pin the
  # dominant species (loosely, for the cross-platform reasons above) and assert
  # the second stays negligible, rather than pinning its tiny value, which is
  # too platform-fragile to compare at a fixed relative tolerance.
  #
  # The exclusion this pins is a property of the *height* coordinate, which the
  # ctrl above selects; the birth-date run below names its own.
  p2 <- add_strategies(p0, trait_matrix(c(0.0825, 0.10, 5, 5), c("lma", "hmat")),
                       hyperpar = default_hyperpar("TF24"), birth_rate = list(20, 20))

  out <- run(p2, env, ctrl)
  expect_equal(out$offspring_production[[1]], 8.50315940, tolerance = 2e-2)
  expect_lt(out$offspring_production[[2]], 0.5)

  # Same two species, integrated in birth date (#590). They coexist at
  # comparable abundance -- a ratio of ~4.8, against ~2.4e5 above. At
  # max_patch_lifetime = 30 the ratio is 2.7, i.e. it narrows with patch
  # lifetime, where progressive exclusion would widen it.
  #
  # Birth date is the right coordinate here. The compression term is the total
  # derivative of growth along a cohort's trajectory, which equals dg/dh only
  # when growth is a function of size, and #517's reserve gate breaks that: the
  # finite-difference probe moves height at fixed *absolute* carbon, shifting
  # the reserve fraction, whereas a real cohort grows at roughly constant
  # reserve fraction.
  #
  # The evidence that this is a wrong derivative rather than a coarse one is
  # refinement. Over two halvings of the node spacing (88 -> 175 -> 349 nodes)
  # the birth-date answers are already converged -- fast 287.2/287.1/287.2, slow
  # 59.53/59.66/59.69 -- while the height answers are still climbing (fast
  # 67.32/73.18/74.98) and the exclusion ratio does not shrink toward the
  # birth-date one, it grows: 2.43e5/2.49e5/2.51e5. Quadrature error would
  # close; a different derivative does not.
  #
  # Bounding the storage pool by the shape of its flow (#609) moved all four
  # numbers here, and moved them by very different amounts: the height answers
  # fall by a factor of about 2.7 (82.09 -> 30.22, 67.54 -> 23.20) and the
  # birth-date ones by 19 and 27 per cent. That gap is the same probe again --
  # the height coordinate differences growth against height at fixed absolute
  # carbon, so it reads the reserve fraction moving and amplifies any change to
  # the pool, while the birth-date density rate never asks.
  #
  # Most of the movement is the *fill* limiter rather than the drain: the pool
  # previously had no upper bound and the median cohort of a mature stand sat at
  # a reserve fraction of exactly 1 with the read clipped there, where it now
  # sits at 0.62 with nothing on the clip.
  #
  # TF24 v13 re-pinned all four, and the three single-run values above, at the
  # new default light: the SWdown driver at 900 W m^-2 is 2056.5 umol m^-2 s^-1
  # of PPFD above the canopy where the PPFD driver was 1800. They FALL with more
  # light (24.32 -> 12.86 for one species) because this stand is already past
  # its light optimum: offspring peak near 1400 and the extra light dries the
  # soil faster. A build of v13 with the old light reproduced every old value
  # to ~1e-12, so the change is the light and not the code.
  #
  # TF24 v18 re-pinned these four, 2.9 to 4.3% lower (9.72 -> 9.36 for one
  # species): almost all of it the stem's gravitational head, now on by
  # default, with the batch's other changes a few parts in ten thousand.
  #
  # TF24 v19 re-pinned all four at root_depth_shape_eta = 1, which spreads the
  # fine roots down the profile: 9.36 -> 10.95 and 5.79 -> 8.50 on the height
  # coordinate, 147.12 -> 147.43 and 22.82 -> 20.07 on birth date.
  out_bd <- run(p2, env, Control(node_density_coordinate = "birth_date"))
  expect_equal(out_bd$offspring_production[[1]], 147.42966587, tolerance = 2e-2)
  expect_equal(out_bd$offspring_production[[2]], 20.07486623, tolerance = 2e-2)
})

test_that("the height-linear parameters reproduce the pre-path-integral results", {
  # The stem path integral (plant/models/stem_hydraulics.h) replaced a resistance
  # strictly linear in height. Setting D_c, theta_c and L_tip to zero and K_s
  # back to its old whole-stem value of 1, with no storage relaxation offset,
  # must recover that model exactly -- end-to-end through a full deterministic run, not
  # just in the closed form.
  #
  # The values pinned here are develop's own, i.e. the ones the tests above this
  # one carried before the path integral landed, at the same 2e-2 tolerance and
  # for the same cross-platform reasons. They are adopted without modification,
  # which is the strongest available statement that the new machinery adds a
  # capability rather than changing the old behaviour.
  #
  # ⚠️ RE-PINNED AT TF24 v13, so they are no longer develop's numbers. The new
  # default light (SWdown 900, i.e. 2056.5 PPFD above the canopy, where the old
  # driver gave 1800) moves every run. The old values -- 30.22207354,
  # 23.20349831, 233.05915606, 43.63800899 -- were reproduced to ~1e-12 by a v13
  # build with SWdown set back to 1800 / (0.5 * 4.57), which is the statement
  # this test exists to make, measured once rather than carried. Re-pinned again
  # at TF24 v18, where the stem's gravitational head, on by default and not part
  # of the path integral, applies to both models alike. Re-pinned again at TF24
  # v19, for root_depth_shape_eta = 1 (18.82 -> 16.89, 12.11 -> 11.88, 180.20 ->
  # 149.88, 36.30 -> 25.05), which the path integral does not touch either.
  linear <- function(p) {
    # Every strategy, not just the first: resetting only strategies[[1]] leaves
    # the second species on the path integral and silently compares two
    # different models.
    for (i in seq_along(p$strategies)) {
      s <- p$strategies[[i]]
      s$pars$D_c <- 0
      s$pars$theta_c <- 0
      s$pars$L_tip <- 0
      s$pars$K_s <- 1
      s$pars$storage_relaxation_offset <- 0
      p$strategies[[i]] <- s
    }
    p
  }

  p0 <- testing_parameters("TF24")
  env <- Environment("TF24")
  # ⚠️ PINNED TO THE HEIGHT COORDINATE. These are develop's pre-#516 values, and
  # they were taken when Control()'s default resolved to the height coordinate
  # for TF24. #516 makes "auto" resolve to birth_date for TF24, so a bare
  # Control() here compares two coordinates rather than two hydraulic models --
  # it reads 404.5 against 30.2, which looks like a broken exactness test and is
  # not one. The coordinate has to be named for the comparison to mean anything.
  ctrl <- Control(node_density_coordinate = "height")
  p0$max_patch_lifetime <- 5

  p1 <- add_strategies(p0, trait_matrix(c(0.0825, 5), c("lma", "hmat")),
                       hyperpar = default_hyperpar("TF24"), birth_rate = list(20))
  out <- run(linear(p1), env, ctrl)
  expect_equal(out$offspring_production, 16.88627713, tolerance = 2e-2)

  p2 <- add_strategies(p0, trait_matrix(c(0.0825, 0.10, 5, 5), c("lma", "hmat")),
                       hyperpar = default_hyperpar("TF24"), birth_rate = list(20, 20))
  out2 <- run(linear(p2), env, ctrl)
  expect_equal(out2$offspring_production[[1]], 11.88496040, tolerance = 2e-2)
  expect_lt(out2$offspring_production[[2]], 0.5)

  out_bd <- run(linear(p2), env, Control(node_density_coordinate = "birth_date"))
  expect_equal(out_bd$offspring_production[[1]], 149.87815455, tolerance = 2e-2)
  expect_equal(out_bd$offspring_production[[2]], 25.05035858, tolerance = 2e-2)
})

# Water mass-balance: transpiration integrated up the stem side of every
# individual must match the water depleted from the soil on the root side, under
# a time-varying rainfall driver. Reduced to 5 soil depths (from 15) purely for
# speed (~5x faster, no material change to the closure). The check is
# deliberately one-sided (1 - ratio < tol, i.e. ratio > 1 - tol): over so short
# a transient patch the cumulative-flux closure does not settle to a tight
# two-sided tolerance. See #533 for tightening it.

test_that("E conservation", {

max_patch_lifetime <-2
p0 <- testing_parameters("TF24")
p0$max_patch_lifetime <- max_patch_lifetime
traits <- trait_matrix(c(0.07), c("lma"))
p1 <- add_strategies(p0, traits)

env <- Environment("TF24")
env$set_soil_number_of_depths(5)
env$set_soil_water_state(rep(c(0.2), times = 5))
x = seq(0,max_patch_lifetime,length.out = 100)
y = 0.25*sin(2*pi*x) + 1
env$extrinsic_drivers_set_variable("rainfall", x=x, y=y)
ctrl <- Control()


results <- tidy(run(p1, env = env, control = ctrl, record = "steps"))

results %>%
  expand_state() %>%
  purrr::pluck("species") %>%
  dplyr::mutate(E_indiv = E_up_ * area_leaf * 60 * 60 * 12 * 365 / 1000) %>%
  integrate_over_size_distribution() %>%
  dplyr::pull(E_indiv) -> stem_side

results$env$soil_moist_cumulative_flux %>%
  dplyr::mutate(
    root_side = (sum_resource_depletion - dplyr::lag(sum_resource_depletion)) /
                (time - dplyr::lag(time))) -> root_side

expect_true(1 - (stem_side/root_side$root_side[-1])[length(stem_side)] < 5e-2)
})

test_that("A deterministic run completes under extreme seasonal drought (#517, #550)", {
  # This regime used to blow up (#550): under extreme seasonal drought the
  # instantaneous growth-dependent mortality a_dG1*exp(-a_dG2*productivity_area)
  # overflowed to ~1e32, running the coupled (log_density, mortality) ODE away
  # (and, separately, a soil layer at the residual floor drove psi_soil ~1e8 MPa
  # -> non-finite leaf consumption, #549). Both are now fixed: the NSC storage
  # pool (#517) makes mortality depend on *buffered* relative reserves r=S/S_max,
  # so it is bounded in [a_dG1*e^-a_dG2, a_dG1]; and the soil retention/uptake
  # numerics are clamped (#549). The run must now COMPLETE with finite,
  # non-negative offspring production rather than aborting. Robust across a range
  # of patch lifetimes and drought amplitudes (the mortality cap this replaced
  # was chaotic across exactly this sweep); one representative point is checked
  # here to keep the test cheap. NSC makes completion platform-independent, so
  # this is no longer skipped on Windows (contrast the pre-#517 blow-up test).
  #
  # Completion alone no longer tells the fixed model from the broken one: with
  # productivity per leaf area put back in the mortality exponent, the run now
  # completes too, but the drought kills the stand (offspring ~3e-9, against
  # ~5 here). The floor on offspring is what catches that. Fifteen years is
  # fifteen rainfall cycles; the cost of the run is linear in the lifetime.
  mpl <- 15
  p0 <- testing_parameters("TF24")
  p0$max_patch_lifetime <- mpl
  p1 <- add_strategies(p0, trait_matrix(0.07, "lma"))

  env <- Environment("TF24")
  env$set_soil_number_of_depths(5)
  env$set_soil_water_state(rep(0.2, 5))
  x <- seq(0, mpl, length.out = mpl * 6)
  y <- 0.4 * sin(2 * pi * x) + 0.5   # rainfall sweeps [0.1, 0.9]
  env$extrinsic_drivers_set_variable("rainfall", x = x, y = y)

  out <- run(p1, env)
  expect_true(is.finite(out$offspring_production))
  expect_gt(out$offspring_production, 1e-3)
})


# --- NSC storage bounds (#609) -----------------------------------------------
#
# dS/dt is a charge minus a drain, each non-negative without a test and each
# limited by the same reserve fraction, so [0, S_max] is a property of the flow
# rather than of a clamp on either consumer. A clamp would satisfy the bound
# assertions while leaving the rate kinked, so the smoothness check is what
# distinguishes the two.

# Capacity from the model's own allometry rather than a second copy of it.
tf24_storage_capacity_r <- function(height, s = TF24_Model()) {
  z <- rep(0, length(height))
  s$pars$a_st1 * TF24_strategy_expand_allometry(s, height, z, z)$mass_sapwood
}

tf24_storage_at <- function(storage, height = 5, light = 1, theta = 0.4,
                            s = TF24_Model()) {
  env <- Environment("TF24")
  env$set_fixed_environment(light, height_max = 150)
  env$set_soil_water_state(rep(theta, env$get_soil_number_of_depths()))
  env$time <- 5
  ind <- Individual("TF24", "TF24_Env")(s)
  ind$set_state("height", height)
  ind$set_state("storage", storage)
  ind$compute_rates(env)
  list(dS = ind$internals$rates[[match("storage", ind$ode_names)]],
       P = ind$aux("net_mass_production_dt"),
       M = ind$aux("maintenance_flux"))
}

# Net production's smooth positive part, as TF24_Model::compute_rates forms it,
# over a width that is TF24_Model::storage_prod_share of the maintenance flux.
tf24_ppos_r <- function(at) {
  eps <- 1e-3 * at$M
  0.5 * (at$P + sqrt(at$P * at$P + eps * eps))
}

test_that("the capacity a test computes is the capacity the model uses", {
  # A newborn is seeded at a_st3 of its own capacity, so the model states the
  # quantity once and this recovers it -- without which the bounds below would
  # be asserted against a second implementation of the allometry.
  s <- TF24_Model()
  env <- Environment("TF24")
  env$set_fixed_environment(1, height_max = 150)
  env$set_soil_water_state(rep(0.4, env$get_soil_number_of_depths()))
  born <- Individual("TF24", "TF24_Env")(s)
  born$set_initial_states(env)
  st <- born$internals$states
  h0 <- st[[match("height", born$ode_names)]]
  S0 <- st[[match("storage", born$ode_names)]]
  expect_equal(S0 / s$pars$a_st3, tf24_storage_capacity_r(h0), tolerance = 1e-12)
})

test_that("a_st1 = 0 is the model without storage", {
  # Zero capacity switches the pool off: production's positive part goes to
  # growth, the pool stays empty, and mortality reads production per leaf area.
  # Read through the reserve gate instead, it left r = 0, so growth ran at
  # G(0) ~ 27% of production and mortality sat at its maximum a_dG1.
  s <- TF24_Model()
  s$pars$a_st1 <- 0
  p <- s$pars
  env <- Environment("TF24")
  env$set_soil_water_state(rep(0.4, env$get_soil_number_of_depths()))
  env$time <- 5

  born <- Individual("TF24", "TF24_Env")(s)
  env$set_fixed_environment(1, height_max = 150)
  born$set_initial_states(env)
  expect_identical(born$state("storage"), 0)

  # At maturation height half of growth goes to seed, so fecundity reads the
  # growth flux whole: fecundity = F * a_f1 / 2 / (omega + a_f3).
  height <- p$hmat
  f_r <- p$a_f1 / (1 + exp(p$a_f2 * (1 - height / p$hmat)))
  for (light in c(1, 0.02)) {
    env$set_fixed_environment(light, height_max = 150)
    ind <- Individual("TF24", "TF24_Env")(s)
    ind$set_state("height", height)
    ind$compute_rates(env)
    P <- ind$aux("net_mass_production_dt")
    A <- ind$aux("competition_effect")
    label <- sprintf("light = %g", light)

    expect_identical(ind$rate("storage"), 0, info = label)
    expect_equal(ind$rate("fecundity"),
                 max(P, 0) * f_r / (p$omega + p$a_f3),
                 tolerance = 1e-12, info = label)
    expect_equal(ind$rate("mortality"),
                 p$d_I + p$a_dG1 * exp(-p$a_dG2 * P / A),
                 tolerance = 1e-12, info = label)
    if (light == 1) {
      expect_gt(P, 0)                    # non-vacuity: the plant grows
      expect_gt(ind$rate("height"), 0)
      expect_lt(ind$rate("mortality"), p$d_I + 0.01 * p$a_dG1)
    } else {
      expect_lt(P, 0)                    # non-vacuity: a carbon deficit
      expect_identical(ind$rate("height"), 0)
      expect_identical(ind$rate("fecundity"), 0)
      # Unbounded, as before the pool: the deficit takes it past a_dG1.
      expect_gt(ind$rate("mortality"), p$d_I + p$a_dG1)
    }

    # The pool's other parameters reach nothing.
    s2 <- TF24_Model()
    s2$pars$a_st1 <- 0
    s2$pars$a_st2 <- 0.7
    s2$pars$a_st3 <- 0.2
    ind2 <- Individual("TF24", "TF24_Env")(s2)
    ind2$set_state("height", height)
    ind2$compute_rates(env)
    expect_identical(ind2$internals$rates, ind$internals$rates, info = label)
  }
})

test_that("a negative storage capacity is refused", {
  for (bad in c(-0.1, NaN)) {
    s <- TF24_Model()
    s$pars$a_st1 <- bad
    expect_error(Individual("TF24", "TF24_Env")(s), "a_st1 must be >= 0")
  }
})

test_that("a stand without storage runs, and its gradient answers", {
  skip_on_cran()
  p <- testing_parameters("TF24")
  p$max_patch_lifetime <- 0.3
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 20)
  p$strategies[[1]]$pars$a_st1 <- 0
  p$node_schedule_times <- list(c(0, 0.1, 0.2))
  res <- run(p, Environment("TF24"), Control(), record = "states")
  # Each node's states are one block of the patch's state, oldest first.
  patch <- res$solver$patch
  sp <- patch$species[[1]]
  states <- sp$new_node$ode_names
  at <- match("storage", states) + (seq_len(sp$size) - 1) * length(states)
  expect_gt(sp$size, 1)
  expect_identical(patch$ode_state[at], rep(0, sp$size))

  # Every other trait's column is the no-storage model's derivative. a_st1's
  # reads zero, because nothing on that branch reads it.
  g <- stand_gradient(res$solver, hyperpar = NULL)
  expect_false(any(stand_gradient_refused(g)))
  expect_true(all(is.finite(g$gradient)))
  st1 <- grep("\\.a_st1$", colnames(g$gradient))
  expect_length(st1, 1)
  expect_true(all(g$gradient[, st1] == 0))
  expect_true(any(g$gradient[, grep("\\.lma$", colnames(g$gradient))] != 0))
})

test_that("a seeded plant carries its seed's leaf area, whatever departure it had", {
  # set_initial_states rests the departures at zero, so the carried leaf area
  # it leaves must be the seed's own, not one scaled by an earlier departure.
  s <- TF24_Model()
  s$pars$a_pl0 <- 1
  env <- Environment("TF24")
  env$set_fixed_environment(1, height_max = 150)
  env$set_soil_water_state(rep(0.4, env$get_soil_number_of_depths()))
  fresh <- Individual("TF24", "TF24_Env")(s)
  fresh$set_initial_states(env)
  reused <- Individual("TF24", "TF24_Env")(s)
  reused$set_state("log_area_leaf_departure", -1)
  reused$set_initial_states(env)
  expect_identical(reused$aux("competition_effect"), fresh$aux("competition_effect"))
})

test_that("storage cannot leave [0, S_max] under the exact flow", {
  height <- 5
  cap <- tf24_storage_capacity_r(height)

  # A light range carrying net production from clearly positive to clearly
  # negative, so the charge and the drain are each live somewhere in it.
  lights <- c(1, 0.3, 0.2122, 0.15, 0.05)
  production <- vapply(lights, function(L) tf24_storage_at(cap / 2, height, L)$P,
                       numeric(1))
  expect_gt(max(production), 0)
  expect_lt(min(production), 0)

  for (L in lights) {
    expect_gte(tf24_storage_at(0, height, L)$dS, 0)
    expect_lte(tf24_storage_at(cap, height, L)$dS, 0)
  }

  # Strict at each bound in the regime that drives it, so neither is held by a
  # rate that merely happens to be zero there.
  expect_gt(tf24_storage_at(0, height, 1)$dS, 0)
  expect_lt(tf24_storage_at(cap, height, 0.05)$dS, 0)
})

test_that("the storage rate has no kink where the net flux changes sign", {
  # The rate this replaced was net_flux > 0 ? net_flux : floor_gate * net_flux,
  # so d(dS/dt)/dP stepped by 1/floor_gate = (r + 1e-3)/r across the crossing --
  # a factor of two at r = 1e-3 and unbounded as the pool empties. Measured on
  # that rate: 1.972 against the 2.000 predicted.
  height <- 5
  r_target <- 1e-3
  S0 <- r_target * tf24_storage_capacity_r(height)

  G <- 1 / (1 + exp(-(r_target - TF24_Model()$pars$a_st2) / 0.1))
  eps <- 1e-4
  net_flux_of <- function(P) P - 0.5 * (P + sqrt(P * P + eps * eps)) * G
  Lstar <- uniroot(function(L) net_flux_of(tf24_storage_at(S0, height, L)$P),
                   c(1e-4, 1), tol = 1e-14)$root

  # Asserted by convergence rather than at one step width, because at a single
  # width the two answers are not separable: the smoothed positive part of
  # production has a curvature of order 1/eps here, so a one-sided difference
  # carries an O(d) error of its own -- measured 1.0785, 1.0076, 1.00076 and
  # 1.000076 at d = 1e-5 to 1e-8. The rate this replaced reads 1.972 at *every*
  # width, so what separates a kink from a stencil is that only one of them
  # shrinks.
  mid <- tf24_storage_at(S0, height, Lstar)
  ds <- c(1e-5, 1e-6, 1e-7, 1e-8)
  ratio <- vapply(ds, function(d) {
    lo <- tf24_storage_at(S0, height, Lstar * (1 - d))
    hi <- tf24_storage_at(S0, height, Lstar * (1 + d))
    ((hi$dS - mid$dS) / (hi$P - mid$P)) / ((mid$dS - lo$dS) / (mid$P - lo$P))
  }, numeric(1))

  expect_lt(abs(ratio[length(ratio)] - 1), 1e-3)
  # Each decade of step width removes about a decade of the excess, which is
  # first order; a kink's excess is flat in the width.
  excess <- abs(ratio - 1)
  expect_lt(max(excess[-1] / excess[-length(excess)]), 0.3)
})

test_that("the storage rate relaxes on the pool's own timescale near empty", {
  # The drain limiter's shape decides how fast the rate relaxes just above the
  # empty boundary, and that is what the solver has to resolve. Limited by r the
  # eigenvalue is (charge + drain)/S_max, the pool's own depletion rate. Limited
  # by r/(r + D) it is drain * D/(r + D)^2 / S_max, which at r = D is 250 times
  # larger for D = 1e-3 -- an attracting fixed point with a sub-hour time
  # constant for a seedling, against a solver stepping in days, measured at 26
  # times the accepted steps and 38 times the wall clock.
  #
  # Asserted as a ratio against the pool's own rate rather than as a step count,
  # so it is a property of the form and not a benchmark. Posed at a zero
  # relaxation offset, whose divisor lowers the rate this measures.
  height <- 5
  cap <- tf24_storage_capacity_r(height)
  light <- 0.05                        # deep shade, so the drain is what acts
  r0 <- 1e-3                           # where a narrow limiter's knee would sit
  S0 <- r0 * cap

  s <- TF24_Model()
  s$pars$storage_relaxation_offset <- 0
  at <- tf24_storage_at(S0, height, light, s = s)
  P <- at$P
  expect_lt(P, 0)                      # non-vacuity: the pool is draining here
  Ppos <- tf24_ppos_r(at)
  G <- 1 / (1 + exp(-(r0 - s$pars$a_st2) / 0.1))
  own_rate <- (Ppos * (1 - G) + (Ppos - P)) / cap

  h <- 1e-6 * cap
  lambda <- (tf24_storage_at(S0 + h, height, light, s = s)$dS -
             tf24_storage_at(S0 - h, height, light, s = s)$dS) / (2 * h)
  expect_lt(lambda, 0)                 # the boundary attracts, as it must
  expect_lt(abs(lambda) / own_rate, 10)
})

test_that("the relaxation offset divides the pool's rate by 1 + its own rate times the offset", {
  # For a seedling in deep shade the divisor is about 5; at an offset of zero the
  # rate is the charge and the drain alone.
  s <- TF24_Model()
  env <- Environment("TF24")
  env$set_fixed_environment(1, height_max = 150)
  env$set_soil_water_state(rep(0.4, env$get_soil_number_of_depths()))
  born <- Individual("TF24", "TF24_Env")(s)
  born$set_initial_states(env)
  height <- born$internals$states[[match("height", born$ode_names)]]
  cap <- tf24_storage_capacity_r(height)
  light <- 0.05
  r0 <- 1e-3
  S0 <- r0 * cap
  offset <- s$pars$storage_relaxation_offset
  no_offset <- TF24_Model()
  no_offset$pars$storage_relaxation_offset <- 0

  at <- tf24_storage_at(S0, height, light, s = s)
  P <- at$P
  Ppos <- tf24_ppos_r(at)
  G <- 1 / (1 + exp(-(r0 - s$pars$a_st2) / 0.1))
  charge <- Ppos * (1 - G)
  drain <- Ppos - P
  own_rate <- (charge + drain) / cap
  expect_gt(own_rate * offset, 3)      # non-vacuity: the offset binds here

  expect_equal(tf24_storage_at(S0, height, light, s = no_offset)$dS,
               charge * (1 - r0) - drain * r0, tolerance = 1e-12)
  expect_equal(tf24_storage_at(S0, height, light, s = s)$dS,
               (charge * (1 - r0) - drain * r0) / (1 + own_rate * offset),
               tolerance = 1e-12)

  # The relaxation rate, -d(dS/dt)/dS, falls from 200 to 41 /yr, against
  # 1/offset = 52 /yr: the gate's slope moves the divisor with the pool.
  h <- 1e-6 * cap
  relaxation <- function(strategy) {
    -(tf24_storage_at(S0 + h, height, light, s = strategy)$dS -
      tf24_storage_at(S0 - h, height, light, s = strategy)$dS) / (2 * h)
  }
  expect_gt(relaxation(no_offset) * offset, 3)
  expect_lt(relaxation(s) * offset, 1.1)

  negative <- TF24_Model()
  negative$pars$storage_relaxation_offset <- -1 / 365
  expect_error(TF24_Individual(negative),
               "storage_relaxation_offset must be >= 0")
})

test_that("a_pl0 outside [0, 1] is refused", {
  # Past 1 replacement goes negative: a plant would shed tissue faster than it
  # dies. Both ends are allowed; a value just past one is named as above it.
  for (x in list(list(-0.1, "below 0"), list(1 + 1e-12, "above 1"),
                 list(NaN, "not a number"))) {
    s <- TF24_Model()
    s$pars$a_pl0 <- x[[1]]
    expect_error(TF24_Individual(s), "a_pl0 must be in \\[0, 1\\]", info = x[[2]])
    expect_error(TF24_Individual(s), x[[2]], fixed = TRUE)
  }
  for (ok in c(0, 1)) {
    s <- TF24_Model()
    s$pars$a_pl0 <- ok
    expect_s3_class(TF24_Individual(s), "Individual")
  }
  # The subclasses prepare through TF24's prepare_strategy, and so does a run.
  for (model in c("TF24f", "TF24t", "TF24w")) {
    p <- testing_parameters(model)
    p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 20)
    p$strategies[[1]]$pars$a_pl0 <- 1.5
    expect_error(run(p), "a_pl0 must be in \\[0, 1\\]", info = model)
  }
})

test_that("a run keeps every storage state inside [0, capacity]", {
  # Asserted on the state rather than on the read, which is the distinction
  # #609 is about: before this the state reached 1.035 of capacity while every
  # read of it said 1.
  #
  # Both bounds hold, and by different mechanisms. Above, the fill limiter goes
  # negative past capacity and pushes back, so nothing reaches it -- capping the
  # ratio would have removed that term. Below, the solver refuses a step whose
  # end leaves a pool negative, so what used to be 3 per cent of records at 4.5
  # per cent of capacity is now none.
  p <- testing_parameters("TF24")
  p$max_patch_lifetime <- 10
  p <- add_strategies(p, trait_matrix(0.0825, "lma"), hyperpar = default_hyperpar("TF24"),
                      birth_rate = list(1.10))
  out <- tidy(run(p, control = Control(node_density_coordinate = "birth_date"), record = "steps"))

  d <- out$species
  cap <- tf24_storage_capacity_r(d$height)
  ok <- is.finite(d$storage) & is.finite(cap) & cap > 0
  r <- d$storage[ok] / cap[ok]

  expect_gt(sum(ok), 500L)                     # non-vacuity: a populated run
  expect_lte(max(r), 1)
  expect_gte(min(r), 0)
})

test_that("a stage below empty has finite rates that refill the pool", {
  # A stage below empty is a step overshooting, so its rates must stay finite
  # for the error estimate. Posed directly, since no run commits such a state.
  s <- TF24_Model()
  env <- Environment("TF24")
  env$set_fixed_environment(1, height_max = 150)
  env$set_soil_water_state(rep(0.4, env$get_soil_number_of_depths()))
  ind <- Individual("TF24", "TF24_Env")(s)
  ind$set_state("height", 5)
  ind$set_state("storage", -1e-4)
  ind$compute_rates(env)
  rates <- ind$internals$rates
  expect_true(all(is.finite(rates)))
  expect_gt(rates[[match("storage", ind$ode_names)]], 0)
})

## Leaf area as a state: the departure coordinate (#516) -------------------
##
## Leaf area is carried as ln(A / A*(h)), the departure from the leaf area the
## height allometry prefers, rather than as a level. That choice is what makes
## the fixed-allometry model an *exact* special case: integrating A alongside
## height would make A = A*(h) a redundant invariant that Runge-Kutta preserves
## only to truncation error, so height's rate would read a drifted A.
##
## The risk these guard against is the opposite of a wrong number -- a state
## that is inert because it is unwired looks exactly like one that is inert
## because it is resting, and only the second is what this claims.

tf24_departure_env <- function() {
  env <- Environment("TF24")
  env$set_soil_number_of_depths(5)
  env$set_soil_water_state(rep(0.2, 5))
  env$set_fixed_environment(1.0, 40)
  env
}

test_that("the leaf-area departure rests at zero and is exactly inert", {
  env <- tf24_departure_env()
  ind <- TF24_Individual()
  expect_true("log_area_leaf_departure" %in% ind$ode_names)

  ## Zero-initialised *is* the on-trajectory value, so a fresh individual needs
  ## no seeding -- which is also why make_initial_state() and a resume are
  ## correct without one.
  expect_identical(ind$state("log_area_leaf_departure"), 0.0)

  ind$compute_rates(env)
  ## Exactly zero, not merely small: the exactness of the special case rests on
  ## the integrator stepping a rate of 0.0 and leaving the state at 0.0.
  expect_identical(ind$rate("log_area_leaf_departure"), 0.0)
})

test_that("leaf area is the allometric value times exp(departure)", {
  env <- tf24_departure_env()
  s <- TF24_Model()

  for (h in c(0.4, 1.0, 5.0, 15.0)) {
    ind <- TF24_Individual(s)
    ind$set_state("height", h)

    ## At rest, exactly the plain allometry it replaced. Compared against the
    ## strategy's own expand_allometry rather than a formula written out here,
    ## so the allometry still lives in one place.
    at_rest <- ind$aux("competition_effect")
    expect_identical(at_rest,
                     TF24_strategy_expand_allometry(s, h, 0, 0)$area_leaf)

    ## And it moves, by exactly exp(phi). An unwired state would leave leaf
    ## area pinned to the allometry whatever the departure said, and a ratio
    ## is the sharpest form of the claim because the exp factor is the whole
    ## content of the coordinate.
    for (phi in c(-0.7, -0.1, 0.25)) {
      ind$set_state("log_area_leaf_departure", phi)
      expect_equal(ind$aux("competition_effect") / at_rest, exp(phi))
    }
  }
})

test_that("a thinned canopy is an ordinary state, not a domain violation", {
  env <- tf24_departure_env()
  ind <- TF24_Individual()

  ## The departure is a signed log ratio, so it must not be bounded below --
  ## a non-negative declaration would reject ordinary canopy thinning once the
  ## plasticity terms are switched on. Half a canopy is -log(2).
  for (phi in c(-log(2), -2.0, -5.0)) {
    tf24_seat(ind, env, 5.0, phi = phi)
    expect_no_error(ind$compute_rates(env))
    expect_true(is.finite(ind$aux("net_mass_production_dt")))
    expect_gt(ind$aux("competition_effect"), 0)
  }
})

test_that("the sapwood departure sets the Huber value and rests inert", {
  env <- tf24_departure_env()
  ind <- TF24_Individual(TF24_Model(collect_all_auxiliary = TRUE))
  expect_true("log_area_sapwood_departure" %in% ind$ode_names)
  expect_identical(ind$state("log_area_sapwood_departure"), 0.0)
  ind$compute_rates(env)
  expect_identical(ind$rate("log_area_sapwood_departure"), 0.0)
})

test_that("sapwood area is theta * leaf area * exp(sapwood departure)", {
  env <- tf24_departure_env()
  s <- TF24_Model(collect_all_auxiliary = TRUE)
  theta <- s$pars$theta_tip

  for (h in c(1.0, 5.0, 15.0)) {
    ind <- TF24_Individual(s)
    ind$set_state("height", h)
    ind$compute_rates(env)
    leaf <- ind$aux("competition_effect")

    ## At rest, exactly the pipe-model value.
    expect_identical(ind$aux("area_sapwood"), leaf * theta)

    ## A stem that keeps its conducting area while the canopy thins carries a
    ## higher Huber value, which is the whole mechanism: it is what makes
    ## per-leaf-area maintenance cost rise and per-leaf-area hydraulic supply
    ## improve as a plant thins out.
    for (psi in c(-0.3, 0.4, 1.0)) {
      ind$set_state("log_area_sapwood_departure", psi)
      ind$compute_rates(env)
      expect_equal(ind$aux("area_sapwood") / (leaf * theta), exp(psi))
    }
  }
})

test_that("a departed Huber value carries through to storage capacity", {
  env <- tf24_departure_env()
  s <- TF24_Model()
  ## Read back from the model's own reserve fraction rather than from a seeded
  ## pool, since tf24_seat() seeds from an R copy of the allometry and a ratio
  ## of seeded pools would test that copy. Mortality is
  ## d_I + a_dG1 exp(-a_dG2 S / S_max), so one known S recovers S_max.
  cap <- function(psi) {
    ind <- TF24_Individual(s)
    tf24_seat(ind, env, 5.0, psi = psi)
    S <- 1e-3
    ind$set_state("storage", S)
    ind$compute_rates(env)
    excess <- ind$rate("mortality") - s$pars$d_I
    -s$pars$a_dG2 * S / log(excess / s$pars$a_dG1)
  }
  ## Capacity is a_st1 * mass_sapwood, and mass_sapwood is linear in sapwood
  ## area, so it must inherit exp(psi) exactly. This is the route by which
  ## freeing sapwood closes the mortality free lunch: shedding leaves no longer
  ## shrinks the denominator of the reserve fraction that mortality reads.
  for (psi in c(-0.5, 0.6)) {
    expect_equal(cap(psi) / cap(0), exp(psi))
  }
})

test_that("the gate reads the marginal leaf, not the reserve pool", {
  s <- TF24_Model(collect_all_auxiliary = TRUE)
  s$pars$a_pl0 <- 1.0

  probe <- function(theta_soil) {
    env <- Environment("TF24")
    env$set_soil_number_of_depths(5)
    env$set_soil_water_state(rep(theta_soil, 5))
    env$set_fixed_environment(1.0, 40)
    ind <- TF24_Individual(s)
    tf24_seat(ind, env, 5.0)             # reserves at a_st3 = 0.8 of capacity
    ind$compute_rates(env)
    list(dphi = ind$rate("log_area_leaf_departure"),
         dpsi = ind$rate("log_area_sapwood_departure"),
         margin = ind$aux("leaf_marginal_return"))
  }

  wet <- probe(0.30)
  dry <- probe(0.11)

  ## THE POINT OF THE CHANGE. Reserves sit at 0.8 of capacity in BOTH cases, so
  ## a reserve-gated version could not fire at all here. The gate now reads
  ## whether the marginal leaf covers its own upkeep -- Manzoni et al. (2015)'s
  ## optimum -- so it fires while the plant is still carbon-rich, which is what
  ## the field data show and what waiting for reserves cannot do.
  expect_gt(wet$margin, 0)               # leaves pay for themselves
  expect_lt(dry$margin, 0)               # they do not
  expect_equal(wet$dphi, 0, tolerance = 1e-9)
  expect_lt(dry$dphi, -0.1)
  expect_gt(dry$dpsi, 0)

  ## Withholding cannot exceed the turnover it declines to replace, so thinning
  ## is bounded by k_l however negative the balance goes.
  expect_gte(dry$dphi, -s$pars$k_l)

  ## a_pl1 is a marginal return now, not a reserve level, and its default of
  ## zero IS the break-even criterion.
  expect_identical(TF24_Model()$pars$a_pl1, 0.0)
})

test_that("the gate reads a running mean, not the instantaneous balance", {
  s <- TF24_Model(collect_all_auxiliary = TRUE)
  s$pars$a_pl0 <- 1.0

  wet <- Environment("TF24"); wet$set_soil_number_of_depths(5)
  wet$set_soil_water_state(rep(0.30, 5)); wet$set_fixed_environment(1.0, 40)
  dry <- Environment("TF24"); dry$set_soil_number_of_depths(5)
  dry$set_soil_water_state(rep(0.11, 5)); dry$set_fixed_environment(1.0, 40)

  ind <- TF24_Individual(s)
  tf24_seat(ind, wet, 5.0)               # a history of good conditions
  ind$compute_rates(dry)                 # then one dry evaluation

  ## Assimilation swings with the weather. A plant that shed on the strength of
  ## a single dry evaluation would flicker in and out of leaf, so the gate reads
  ## a running mean that a brief spell cannot move far.
  expect_lt(ind$aux("leaf_marginal_return"), 0)          # instantaneous: bad
  expect_gt(ind$state("leaf_marginal_return_tracked"), 0) # the memory: still good
  expect_equal(ind$rate("log_area_leaf_departure"), 0, tolerance = 1e-9)

  ## And the memory chases the instantaneous value at a_pl4, downward here.
  expect_lt(ind$rate("leaf_marginal_return_tracked"), 0)

  ## Seeded from the plant's own first evaluation, so a newborn does not start
  ## at the gate's centre withholding half its replacement. A newborn, at seed
  ## size: set_initial_states seats one there whatever height was set before.
  fresh <- TF24_Individual(s)
  fresh$set_initial_states(wet)
  fresh$compute_rates(wet)
  expect_equal(fresh$state("leaf_marginal_return_tracked"),
               fresh$aux("leaf_marginal_return"), tolerance = 1e-8)
  expect_equal(fresh$rate("leaf_marginal_return_tracked"), 0, tolerance = 1e-8)
})

test_that("the canopy floor bounds thinning, by the shape of the flow", {
  s <- TF24_Model(collect_all_auxiliary = TRUE)
  s$pars$a_pl0 <- 1.0
  floor_phi <- log(s$pars$a_pl3)

  env <- Environment("TF24")
  env$set_soil_number_of_depths(5)
  env$set_soil_water_state(rep(0.11, 5))     # deficit, so the gate is wide open
  env$set_fixed_environment(1.0, 40)

  rate_at <- function(phi) {
    ind <- TF24_Individual(s)
    tf24_seat(ind, env, 5.0, phi = phi)
    ind$compute_rates(env)
    ind$rate("log_area_leaf_departure")
  }

  ## Thinning tapers to nothing AT the floor, so phi >= log(a_pl3) holds by the
  ## form rather than by a clamp. That is what keeps leaf area in a range where
  ## the arithmetic means something: without it the canopy decays exponentially
  ## with no bound -- measured at 2e-8 for a fast-leaved species, and 0.000 for a
  ## suppressed cohort in a plain wet stand, with divisions by leaf area
  ## reaching 1e9 inside a solver step shared with live cohorts.
  expect_lt(rate_at(-0.2), 0)                       # thinning freely
  ## At the floor the shedding term is exactly zero, so what remains is the
  ## rebuild term: the flow points INWARD (upward), not merely to a standstill.
  ## That is the invariant working -- phi cannot cross log(a_pl3) from above.
  expect_gte(rate_at(floor_phi), 0)

  ## Tapering rather than stepping, so the bound costs the solver nothing.
  near <- rate_at(floor_phi + 0.02)
  expect_lt(near, 0)
  expect_gt(near, rate_at(floor_phi + 0.5))

  ## A drought-deciduous species stays reachable by lowering the floor. Not the
  ## habit this is aimed at, but it must not be excluded by construction.
  s$pars$a_pl3 <- 1e-6
  expect_lt(rate_at(log(0.02)), -0.1)
})

test_that("a plant whose leaves pay for themselves replaces all of them", {
  s <- TF24_Model()
  s$pars$a_pl0 <- 1.0
  env <- Environment("TF24")
  env$set_soil_number_of_depths(5)
  env$set_soil_water_state(rep(0.30, 5))
  env$set_fixed_environment(1.0, 40)

  ind <- TF24_Individual(s)
  tf24_seat(ind, env, 5.0)
  ind$compute_rates(env)

  expect_equal(ind$rate("log_area_leaf_departure"), 0, tolerance = 1e-9)
  expect_equal(ind$rate("log_area_sapwood_departure"), 0, tolerance = 1e-9)
})

test_that("a_pl0 = 0 leaves both departures exactly inert", {
  env <- tf24_departure_env()
  expect_identical(TF24_Model()$pars$a_pl0, 0.0)

  ## The off switch is exact, not approximate: it zeroes the withheld fraction,
  ## which leaves the resting model bit-identical. Asserted at reserve levels
  ## that would otherwise thin hard.
  for (storage in c(0.0, 1e-9)) {
    ind <- TF24_Individual()
    ind$set_state("height", 5.0)
    ind$set_state("storage", storage)
    ind$compute_rates(env)
    expect_identical(ind$rate("log_area_leaf_departure"), 0.0)
    expect_identical(ind$rate("log_area_sapwood_departure"), 0.0)
  }
})

test_that("the Huber value has a restoring force and cannot fall below preferred", {
  env <- tf24_departure_env()
  s <- TF24_Model()
  s$pars$a_pl0 <- 1.0
  k_l <- s$pars$k_l
  k_s <- s$pars$k_s

  ## The gate reads the marginal leaf now, so stress is applied through soil
  ## water rather than by draining the pool.
  dry <- Environment("TF24")
  dry$set_soil_number_of_depths(5)
  dry$set_soil_water_state(rep(0.11, 5))
  dry$set_fixed_environment(1.0, 40)
  rate_at <- function(psi, unused = 0) {
    ind <- TF24_Individual(s)
    tf24_seat(ind, dry, 5.0, psi = psi)
    ind$compute_rates(dry)
    ind$rate("log_area_sapwood_departure")
  }

  ## psi >= 0 is invariant, and it is a property of the form rather than a
  ## guard: at psi = 0 the two replacement fractions coincide, so the rate is
  ## (1 - replacement) * (k_l - k_s), which is non-negative because k_l > k_s.
  ## The flow at the boundary points inward, so a stem cannot end up with less
  ## conducting area than its canopy prefers.
  expect_gt(k_l, k_s)
  expect_gte(rate_at(0.0, 0.0), 0)

  ## Excess sapwood is renewed less, so the departure is pulled back. This is
  ## the restoring force that was missing: without it psi drifted, and measured,
  ## it drifted the wrong way and left plants under-built.
  expect_lt(rate_at(1.5, 0.0), rate_at(0.0, 0.0))

  ## The restoring force is relative to carbon status, NOT absolute. Given
  ## carbon to spend, an over-built stem is pulled back to its preferred ratio.
  wet <- Environment("TF24")
  wet$set_soil_number_of_depths(5)
  wet$set_soil_water_state(rep(0.30, 5))
  wet$set_fixed_environment(1.0, 40)
  ample <- function(psi) {
    ind <- TF24_Individual(s)
    tf24_seat(ind, wet, 5.0, psi = psi)
    ind$compute_rates(wet)
    ind$rate("log_area_sapwood_departure")
  }
  expect_lt(ample(1.5), 0)
  expect_equal(ample(0.0), 0, tolerance = 1e-12)

  ## But with reserves EMPTY it keeps rising however over-built the stem is,
  ## because withheld leaf turnover (k_l) outruns withheld sapwood renewal
  ## (k_s) whatever psi does. That is arithmetic rather than a defect -- a plant
  ## thinning its canopy at 46 per cent a year while losing conducting area at
  ## 20 per cent really does raise its Huber value -- but it means neither
  ## departure is bounded under a PERMANENT deficit. See the note (#516): a
  ## plant in that state is dying, and what bounds it is mortality removing the
  ## cohort, not the allometry.
  expect_gt(rate_at(6.0, 0.0), 0)
})

test_that("rebuilding a canopy does not dilute the Huber value", {
  env <- tf24_departure_env()
  s <- TF24_Model()
  s$pars$a_pl0 <- 1.0

  ## A plant with a canopy gap and ample reserves rebuilds. Buying leaf area
  ## alone would lower sapwood per leaf area; buying the whole package at the
  ## preferred ratio must not, so at psi = 0 the rebuild contributes nothing to
  ## the sapwood departure and the boundary flow stays non-negative.
  ind <- TF24_Individual(s)
  tf24_seat(ind, env, 5.0, phi = -0.5)          # reserves ample, so rebuilding is on
  ind$compute_rates(env)

  expect_gt(ind$rate("log_area_leaf_departure"), 0)   # the canopy is rebuilding
  expect_gte(ind$rate("log_area_sapwood_departure"), 0)
})

test_that("new growth is priced at the Huber value the plant actually carries", {
  env <- tf24_departure_env()
  s <- TF24_Model(collect_all_auxiliary = TRUE)

  ## dmass_sapwood_darea_leaf used the resting Huber value, so a plant holding extra
  ## conducting area got its hydraulic benefit for free and paid the pipe-model
  ## price for new growth. That is most of why net production appeared to peak
  ## at 3.3x the pipe-model ratio; priced properly, GROWTH peaks near 1.4-1.8x.
  growth_at <- function(psi, h = 10) {
    ind <- TF24_Individual(s)
    tf24_seat(ind, env, h, psi = psi)
    ind$compute_rates(env)
    c(P = ind$aux("net_mass_production_dt"), dh = ind$rate("height"))
  }

  psis <- seq(0, 2.4, by = 0.3)
  out <- vapply(psis, growth_at, numeric(2))
  P <- out["P", ]; G <- out["dh", ]

  ## Both have interior optima, and the growth one sits well below the
  ## production one -- because extra stem is now paid for in forgone leaf growth.
  ## The ORDERING is the invariant here, not the levels: #617 moved both optima
  ## in (the path integral lowers resistance for tall plants, so extra sapwood
  ## buys less), and pinning a level would have to be re-pinned by any change to
  ## the hydraulics. What must survive is that growth's optimum is strictly
  ## inside production's.
  expect_gt(which.max(P), 1)
  expect_lt(which.max(G), which.max(P))
  expect_lt(exp(psis[which.max(G)]), exp(psis[which.max(P)]))

  ## Bark stays pinned to leaf area, so it must NOT move with the departure:
  ## at rest the whole thing is bitwise what it replaced, which the exactness
  ## check elsewhere covers, and here the resting growth is simply positive.
  expect_gt(G[[1]], 0)
})

## --- Sapwood tracks the Huber value that maximises GROWTH (#516) -----------
## The defining property is not that the controller has the right sign, but that
## its zero sits on the argmax of dh/dt. Production and growth have different
## optima -- production keeps rising well past 3x the pipe-model ratio, because
## nothing in it charges the plant for the stem -- so a controller built on the
## wrong one is wrong in a way that still looks monotone and still converges.

tf24_sapwood_probe <- function(psi, theta_soil, a_sw = 1.0, height = 10) {
  s <- TF24_Model(collect_all_auxiliary = TRUE)
  s$pars$a_sw <- a_sw
  env <- Environment("TF24")
  env$set_soil_number_of_depths(5L)
  env$set_soil_water_state(rep(theta_soil, 5L))
  env$set_fixed_environment(1.0, 40)
  ind <- TF24_Individual(s)
  tf24_seat(ind, env, height, psi = psi)
  ind$compute_rates(env)
  list(R_s = ind$aux("sapwood_marginal_return"),
       dpsi = ind$rate("log_area_sapwood_departure"),
       dheight = ind$rate("height"))
}

test_that("sapwood acclimation is inert at a_sw = 0", {
  ## a_sw = 0 is the default, and is what keeps the fixed-allometry model
  ## recoverable: the controller must contribute exactly nothing, not merely a
  ## small amount. Zero exactly, so it cannot perturb the stepper either.
  off <- tf24_sapwood_probe(0.2, 0.20, a_sw = 0.0)
  expect_identical(off$R_s, 0.0)
  on  <- tf24_sapwood_probe(0.2, 0.20, a_sw = 1.0)
  expect_gt(abs(on$R_s), 1e-3)
  ## and with the controller off the rate is whatever the mass flows alone say
  expect_equal(on$dpsi - off$dpsi, on$R_s, tolerance = 1e-12)
})

test_that("the sapwood controller vanishes exactly at the growth optimum", {
  # Spans BELOW the pipe model: after #617 a short plant's optimum is at
  # psi < 0, so a grid starting at zero would report its left edge as the peak.
  psi <- seq(-0.3, 0.6, by = 0.025)
  d <- vapply(psi, function(p) {
    r <- tf24_sapwood_probe(p, 0.20)
    c(r$R_s, r$dheight)
  }, numeric(2))
  R_s <- d[1, ]; dh <- d[2, ]

  ## R_s crosses zero exactly once, downwards.
  expect_gt(R_s[[1]], 0)
  expect_lt(R_s[[length(R_s)]], 0)
  expect_equal(sum(diff(sign(R_s)) != 0), 1L)

  ## ...and it crosses where growth peaks. Compared on the grid rather than by
  ## interpolation, so a controller optimising production instead (whose zero
  ## sits far to the right, near 3x) fails rather than passing on a tolerance.
  psi_zero <- psi[which.min(abs(R_s))]
  psi_peak <- psi[which.max(dh)]
  expect_equal(psi_zero, psi_peak)

  ## The optimum is genuinely NOT the pipe-model ratio, and -- the part that
  ## cannot be reproduced by any single fixed theta -- it RISES WITH HEIGHT.
  ## After #617 a 5 m plant wants less stem per leaf than the pipe model and a
  ## 20 m plant wants more, so it is the trend that is asserted rather than a
  ## level: the level moved from 1.35x to 1.05x when the path integral landed,
  ## and would move again with the hydraulics -- as it did under the v13 light
  ## chain, which took the 16 m optimum from above 1.1x to 1.08x.
  peak_at <- function(h) {
    d <- vapply(psi, function(p) tf24_sapwood_probe(p, 0.20, height = h)$dheight,
                numeric(1))
    exp(psi[which.max(d)])
  }
  expect_lt(peak_at(5), peak_at(10))
  expect_lt(peak_at(10), peak_at(16))
  expect_lt(peak_at(5), 1.0)          # a short plant wants LESS than the pipe model
  expect_gt(peak_at(16), 1.0)         # a tall one wants more
})

test_that("the sapwood controller switches off when there is no carbon", {
  ## Re-proportioning the stem is an allocation decision, so it must stop when
  ## there is no growth flux to pay for it -- otherwise the drift builds real
  ## tissue for free. Reserves are still full at this soil water, so the reserve
  ## gate G alone would NOT catch this: what has gone to zero is production.
  ## Not exactly zero: the availability factor is a smooth share of throughput,
  ## and a plant in deficit is still credited a growth flux of about
  ## (storage_prod_share * maintenance)^2 / (4 |P|), so it goes to the order of
  ## storage_prod_share^2 = 1e-6 rather than snapping to 0 (3.4e-7 here) --
  ## which is the point, a hard cut here would be a breakpoint in the rate.
  ## Negligible against the order-one return the same probe gives in the wet.
  dry <- tf24_sapwood_probe(0.2, 0.13)
  expect_lt(abs(dry$R_s), 1e-6)
  wet <- tf24_sapwood_probe(0.2, 0.20)
  expect_gt(abs(wet$R_s), 1e-3)
})

test_that("sapwood acclimation is refused under deep crown", {
  ## The sensitivity is measured at a single radiation, which deep-crown's
  ## integrated profit is not a function of. Skipping it would leave the
  ## controller with only its negative cost term and shrink the stem forever,
  ## so this must fail loudly instead.
  s <- TF24_Model()
  s$pars$a_sw <- 1.0
  s$control$shading_model <- "deep-crown"
  expect_error(TF24_Individual(s), "deep-crown")
})
