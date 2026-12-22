# Fitness as a differentiable stand metric on FF16: each species' net
# reproduction ratio and offspring production, with the census's shape,
# refereed the way the census is -- a central difference of runs pinned to the
# recorded steps at a tight seed-height root tolerance (see
# test-ff16-stand-gradient.R and ff16_referee_control() for why both).
#
# The stand reproduces (ff16_stand_parameters()), which is what puts the
# reproduction parameters on the path.

fitness_stand <- function(...) ff16_stand_run(ff16_stand_parameters(...))

# The stand's fitness metrics for a run of `p`.
fitness_of <- function(p) stand_fitness(run(p, NULL, ff16_referee_control())$solver)

test_that("FF16 reports its fitness under the names the gradient uses", {
  solver <- fitness_stand(lma = c(0.0825, 0.2))
  f <- stand_fitness(solver)
  expect_equal(names(f), c("1.net_reproduction_ratio", "1.offspring_production",
                           "2.net_reproduction_ratio", "2.offspring_production"))
  # The same numbers the run has always reported, bit for bit.
  expect_identical(unname(f[c(1, 3)]), solver$patch$net_reproduction_ratios)
  expect_identical(unname(f[c(2, 4)]), solver$patch$offspring_production)
  # The census keeps its own three, and the gradient defaults to all seven.
  expect_equal(names(stand_census(solver)),
               c("leaf_area", "mass_above_ground", "area_stem"))
  g <- stand_gradient(solver, traits = "1.lma", hyperpar = NULL)
  expect_equal(rownames(g$gradient), c(names(stand_census(solver)), names(f)))
  expect_false(any(stand_gradient_refused(g)))
  # S_D reaches the fitness directly, so it is a column now.
  expect_true("1.S_D" %in% colnames(stand_gradient(solver, metrics = "1.offspring_production",
                                                   hyperpar = NULL)$gradient))
  expect_error(stand_gradient(solver, metrics = "3.offspring_production",
                              hyperpar = NULL),
               "Unknown metric")
})

test_that("the fitness gradient is the pinned-step central difference", {
  solver <- fitness_stand()
  expect_gt(stand_fitness(solver)[["1.net_reproduction_ratio"]], 0)
  g <- stand_gradient(solver, metrics = c("1.net_reproduction_ratio",
                                          "1.offspring_production"),
                      hyperpar = NULL)
  expect_false(any(stand_gradient_refused(g)))
  p <- pin_steps(solver)
  # Every route into the fecundity state: the reproduction schedule (hmat,
  # a_f1, a_f2), the per-seed cost (omega, a_f3), survival during dispersal
  # (S_D, a direct term and nothing else), growth and the light field (lma,
  # k_I), mortality (a_dG1, d_I) and establishment (a_d0).
  for (name in c("hmat", "a_f1", "a_f2", "omega", "a_f3", "S_D", "lma", "k_I",
                 "a_dG1", "d_I", "a_d0")) {
    fd <- central_difference(p, 1, name, NULL, fitness_of)
    for (metric in c("1.net_reproduction_ratio", "1.offspring_production")) {
      # Relative to the difference, not absolute: a_dG1's column is ~2.6e-6, so
      # an absolute tolerance of 1e-5 would pass zero or its negative.
      expect_lt(abs(g$gradient[metric, paste0("1.", name)] - fd[[metric]]),
                1e-5 * abs(fd[[metric]]), label = paste(metric, name))
    }
  }
  # With a constant birth rate the offspring production is the net reproduction
  # ratio times that rate, column for column.
  # Every column but the birth rate's own, which carries the ratio itself too
  # (test-ff16-birth-rate-gradient.R has that one).
  b <- solver$parameters$strategies[[1]]$birth_rate_y
  traits <- setdiff(colnames(g$gradient), "1.birth_rate")
  expect_equal(g$gradient["1.offspring_production", traits],
               b * g$gradient["1.net_reproduction_ratio", traits],
               tolerance = 1e-12)
  # S_D multiplies the whole integral, so its column is the value over S_D.
  S_D <- solver$parameters$strategies[[1]]$pars$S_D
  expect_equal(g$gradient["1.net_reproduction_ratio", "1.S_D"],
               g$value[["1.net_reproduction_ratio"]] / S_D, tolerance = 1e-12)
})

test_that("the light reaction norm's and return concavity's columns are the central difference at zero", {
  # a_f4, a_f5 and a_f6 default to zero, where the double path short-circuits
  # to the height-only logistic and the linear return. The active path must
  # not: a branch taken there would give their columns as exactly zero at the
  # point where selection on them is asked about. So each column is refereed at
  # zero, and must not be zero.
  solver <- fitness_stand()
  g <- stand_gradient(solver, metrics = c("1.net_reproduction_ratio",
                                          "1.offspring_production"),
                      traits = c("1.a_f4", "1.a_f5", "1.a_f6"),
                      hyperpar = NULL)
  expect_false(any(stand_gradient_refused(g)))
  p <- pin_steps(solver)
  for (name in c("a_f4", "a_f5", "a_f6")) {
    fd <- central_difference(p, 1, name, NULL, fitness_of, h = 1e-4)
    for (metric in c("1.net_reproduction_ratio", "1.offspring_production")) {
      expect_gt(abs(fd[[metric]]), 0)
      expect_lt(abs(g$gradient[metric, paste0("1.", name)] - fd[[metric]]),
                1e-5 * abs(fd[[metric]]), label = paste(metric, name))
    }
  }
})

test_that("the sensed-cue rule's columns are the central difference at the defaults", {
  # a_f7 (headroom response) and a_f8 (shade response) default to zero, where
  # the double path short-circuits to the height-only logistic. As for a_f4, the
  # active path must not, so each column is refereed at zero and must not be
  # zero there.
  solver <- fitness_stand()
  metrics <- c("1.net_reproduction_ratio", "1.offspring_production")
  g <- stand_gradient(solver, metrics = metrics,
                      traits = c("1.a_f7", "1.a_f8", "1.a_f9"), hyperpar = NULL)
  expect_false(any(stand_gradient_refused(g)))
  p <- pin_steps(solver)
  for (name in c("a_f7", "a_f8")) {
    fd <- central_difference(p, 1, name, NULL, fitness_of, h = 1e-4)
    for (metric in metrics) {
      expect_gt(abs(fd[[metric]]), 0)
      expect_lt(abs(g$gradient[metric, paste0("1.", name)] - fd[[metric]]),
                1e-5 * abs(fd[[metric]]), label = paste(metric, name))
    }
  }
  # The floor, a_f9, is different in kind. At the defaults the effective
  # maturation height is hmat for every plant, and a floor of zero on a
  # quantity equal to one binds nowhere, to every order: the column is exactly
  # zero, and so is the central difference.
  expect_identical(unname(g$gradient[, "1.a_f9"]), c(0, 0))
  fd <- central_difference(p, 1, "a_f9", NULL, fitness_of, h = 1e-4)
  expect_equal(unname(unlist(fd[metrics])), c(0, 0), tolerance = 1e-12)
})

test_that("the marginal-return threshold's column is the central difference under each rule", {
  # Under a_f12 = 1 (local return) and 2 (return with light gain) the
  # threshold a_f11 sets when every cohort matures, so its column is not zero;
  # hmat is not read, so its column is.
  for (rule in c(1, 2)) {
    p0 <- ff16_stand_parameters()
    index <- strategy_parameter_index(p0, 1, "a_f12")
    p0$strategies[[1]][[index]] <- rule
    solver <- ff16_stand_run(p0)
    metrics <- c("1.net_reproduction_ratio", "1.offspring_production")
    g <- stand_gradient(solver, metrics = metrics,
                        traits = c("1.a_f11", "1.a_f13", "1.a_f1", "1.hmat"),
                        hyperpar = NULL)
    expect_false(any(stand_gradient_refused(g)))
    p <- pin_steps(solver)
    for (name in c("a_f11", "a_f13", "a_f1")) {
      fd <- central_difference(p, 1, name, NULL, fitness_of)
      for (metric in metrics) {
        expect_gt(abs(fd[[metric]]), 0)
        expect_lt(abs(g$gradient[metric, paste0("1.", name)] - fd[[metric]]),
                  1e-5 * abs(fd[[metric]]), label = paste(rule, metric, name))
      }
    }
    expect_identical(unname(g$gradient[metrics, "1.hmat"]), c(0, 0))
    expect_error(stand_gradient(solver, traits = "1.a_f12", hyperpar = NULL),
                 "No gradient exists")
  }
})

test_that("the sensed-cue rule's columns are the central difference where the floor binds", {
  # With a strong shade response and a floor above the shaded threshold, the
  # floor sets when shaded cohorts mature, so its column is not zero; and the
  # other two are refereed away from their defaults.
  p0 <- ff16_stand_parameters()
  for (name in c("a_f7", "a_f8", "a_f9")) {
    index <- strategy_parameter_index(p0, 1, name)
    p0$strategies[[1]][[index]] <- c(a_f7 = 0.3, a_f8 = -0.9, a_f9 = 0.3)[[name]]
  }
  solver <- ff16_stand_run(p0)
  metrics <- c("1.net_reproduction_ratio", "1.offspring_production")
  g <- stand_gradient(solver, metrics = metrics,
                      traits = c("1.a_f7", "1.a_f8", "1.a_f9", "1.a_f10",
                                 "1.hmat"),
                      hyperpar = NULL)
  expect_false(any(stand_gradient_refused(g)))
  p <- pin_steps(solver)
  for (name in c("a_f7", "a_f8", "a_f9", "a_f10", "hmat")) {
    fd <- central_difference(p, 1, name, NULL, fitness_of)
    for (metric in metrics) {
      expect_gt(abs(fd[[metric]]), 0)
      expect_lt(abs(g$gradient[metric, paste0("1.", name)] - fd[[metric]]),
                1e-5 * abs(fd[[metric]]), label = paste(metric, name))
    }
  }
})

test_that("one species' fitness responds to the other's traits through the canopy", {
  solver <- fitness_stand(lma = c(0.0825, 0.2))
  g <- stand_gradient(solver, metrics = c("1.net_reproduction_ratio",
                                          "2.net_reproduction_ratio"),
                      traits = c("1.lma", "2.lma", "1.k_I", "2.k_I"),
                      hyperpar = NULL)
  expect_false(any(stand_gradient_refused(g)))
  p <- pin_steps(solver)
  # A finer step than the one-species test: one species' fitness is strongly
  # curved in the other's lma, and at a relative step of 1e-4 the difference's
  # own truncation error is 2e-5 (it falls as the square of the step: 3e-7 at
  # 1e-5), which is not the sweep's.
  for (j in 1:2) for (name in c("lma", "k_I")) {
    fd <- central_difference(p, j, name, NULL, fitness_of, rel = 1e-5)
    for (i in 1:2) {
      metric <- paste0(i, ".net_reproduction_ratio")
      expect_equal(g$gradient[metric, paste0(j, ".", name)], fd[[metric]],
                   tolerance = 1e-5, label = paste(metric, j, name))
    }
  }
  # The cross terms are real: species 2's shading reaches species 1's fitness.
  expect_true(abs(g$gradient["1.net_reproduction_ratio", "2.k_I"]) > 0)
})

test_that("the fitness gradient over a window is the pinned-step central difference", {
  # A window takes the weighted mean over its own cohorts. The weights are the
  # regime's, read at the birth dates, so they carry no derivative and the
  # normalisation divides the gradient as it divides the value.
  solver <- ff16_stand_run(fitness_window(ff16_stand_parameters(), 2, 5))
  g <- stand_gradient(solver, metrics = c("1.net_reproduction_ratio",
                                          "1.offspring_production"),
                      hyperpar = NULL)
  expect_false(any(stand_gradient_refused(g)))
  expect_identical(g$value[["1.net_reproduction_ratio"]],
                   solver$patch$net_reproduction_ratios)
  q <- pin_steps(solver)
  for (name in c("hmat", "lma", "S_D")) {
    fd <- central_difference(q, 1, name, NULL, fitness_of)
    for (metric in c("1.net_reproduction_ratio", "1.offspring_production")) {
      expect_equal(g$gradient[metric, paste0("1.", name)], fd[[metric]],
                   tolerance = 1e-5, label = paste(metric, name))
    }
  }
  traits <- setdiff(colnames(g$gradient), "1.birth_rate")
  expect_equal(g$gradient["1.offspring_production", traits],
               2 * g$gradient["1.net_reproduction_ratio", traits],
               tolerance = 1e-12)
})
