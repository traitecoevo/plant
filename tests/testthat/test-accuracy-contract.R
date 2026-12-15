# The family's accuracy contract (plant-meta, governance/accuracy-contract.md)
# holds a stand's offspring production to about 1% of its converged value, for
# every supported model at the default Control with the node schedule refined.
# Invasion fitness, which changes steeply with the trait, is held in the terms
# an analysis uses it in: each invader's log fitness within 0.01, or an error
# worth less than 0.5% of the trait; and the selection gradient at the
# resident within 1%. This file measures all three: each case is run at the
# default Control and at control_accurate(), both refined, and the first is
# held to the contract against the second.
#
# OPT-IN. Set PLANT_RUN_ACCURACY=1 (and NOT_CRAN=true) to run it; the real-use
# gate does (.github/workflows/real-use-gate.yaml). The references take
# minutes, TF24's most of them. It writes one row per measure to
# PLANT_ACCURACY_OUT, by default accuracy-contract.tsv in the session's
# temporary directory.
#
# The cases are the supported models (support-tiers.md) and, because event
# actions are supported, a harvest and a stand watered by pulses alone. Each
# is invaded by strategies up to a tenth either side of the resident's trait,
# on the resident's refined schedule, as run_mutant() invades.
#
# control_accurate() is a reference and not the limit. Against a run with the
# ODE at 1e-8 and the schedule at 3e-4, it is within 1e-3 on every measure but
# one: TF24's selection gradient, where it is itself 1.2% out, so the 4.1% this
# file reads there is 5.4% against the finer run.

accuracy_enabled <- function() identical(Sys.getenv("PLANT_RUN_ACCURACY"), "1")

# The contract's figures: a stand output's relative error; an invader's error
# in log fitness, or the share of the trait that error is worth; and the
# selection gradient's relative error.
accuracy_budget <- 1e-2
accuracy_trait_budget <- 5e-3

# The invaders, as offsets from the resident's trait. The two at one per cent
# give the selection gradient at the resident, and the spread gives the slope
# an invader's error is divided by.
accuracy_invader_offsets <- c(-0.10, -0.05, -0.02, -0.01, 0, 0.01, 0.02, 0.05,
                              0.10)

# Measures known to miss the contract, each with the ceiling it is held to
# until it meets it, so that the gate still says when one gets worse. TF24's
# selection gradient is about 5% out at the default Control: each invader's fitness
# is within the contract, but the errors of the two either side of the
# resident differ by more than the gradient allows.
accuracy_known_misses <- function() {
  c("tf24 selection_gradient" = 0.05)
}

# Each case: the scenario to run, the trait its invaders differ in, and the
# trade-offs its strategies are built with.
accuracy_cases <- function() {
  ff16 <- function() {
    add_strategies(testing_parameters("FF16"), trait_matrix(0.0825, "lma"))
  }
  tf24 <- function(lifetime) {
    p <- testing_parameters("TF24")
    p$max_patch_lifetime <- lifetime
    add_strategies(p, trait_matrix(0.0825, "lma"),
                   hyperpar = default_hyperpar("TF24"), birth_rate = 1)
  }
  # A metre of rain a year, all of it in fortnightly pulses.
  tf24_pulsed_rain <- function(lifetime = 20) {
    p <- tf24(lifetime)
    env <- Environment("TF24")
    env$extrinsic_drivers_set_constant("rainfall", 0)
    times <- seq_len(26 * lifetime - 1) / 26
    scenario(p, env, events = events(
      node_introductions(p),
      rainfall_pulse(times, rep(1 / 26, length(times)))))
  }
  ff16_harvest <- function() {
    p <- ff16()
    scenario(p, events = events(node_introductions(p),
                                harvest(time = 40, fraction = 0.5)))
  }
  k93 <- function() {
    add_strategies(testing_parameters("K93"), trait_matrix(0.059, "b_0"),
                   birth_rate = 20)
  }
  tf24_hyperpar <- default_hyperpar("TF24")
  list(
    ff16 = list(scenario = function() scenario(ff16()), trait = "lma",
                resident = 0.0825, hyperpar = param_hyperpar(ff16())),
    k93 = list(scenario = function() scenario(k93()), trait = "b_0",
               resident = 0.059, hyperpar = param_hyperpar(k93())),
    tf24 = list(scenario = function() scenario(tf24(105.32)), trait = "lma",
                resident = 0.0825, hyperpar = tf24_hyperpar),
    ff16_harvest = list(scenario = ff16_harvest, trait = "lma",
                        resident = 0.0825, hyperpar = param_hyperpar(ff16())),
    tf24_pulsed_rain = list(scenario = tf24_pulsed_rain, trait = "lma",
                            resident = 0.0825, hyperpar = tf24_hyperpar))
}

# What a case produces under one Control, with its schedule refined: the
# resident's offspring production, and the fitness of each invader in
# accuracy_invader_offsets.
accuracy_outputs <- function(case, control) {
  sc <- case$scenario()
  sc$control <- control
  res <- run(sc, refine_schedule = TRUE)
  invaders <- case$resident * (1 + accuracy_invader_offsets)
  mutants <- add_mutant(res$scenario$p, trait_matrix(invaders, case$trait),
                        hyperpar = case$hyperpar,
                        birth_rate = rep(1, length(invaders)))
  list(offspring_production = res$offspring_production[[1]],
       fitness = run_mutant(res, mutants)$net_reproduction_ratios)
}

# The contract's measures for one case, one row each: the offspring's relative
# error; the selection gradient's, from the invaders at one per cent either
# side; and for each invader its error in log fitness and the share of the
# trait that error is worth, which is the error divided by the reference's
# slope of log fitness in the log trait there. `met` applies the contract.
accuracy_measures <- function(name, default, reference) {
  u <- log1p(accuracy_invader_offsets)
  log_default <- log(default$fitness)
  log_reference <- log(reference$fitness)
  slope <- stats::splinefun(u, log_reference, method = "fmm")(u, deriv = 1)
  log_error <- log_default - log_reference
  trait_share <- abs(log_error) / abs(slope)
  at <- match(c(-0.01, 0.01), accuracy_invader_offsets)
  gradient <- function(l) (l[at[2]] - l[at[1]]) / (u[at[2]] - u[at[1]])
  invader <- sprintf("invader %+g%%", 100 * accuracy_invader_offsets)
  data.frame(
    case = name,
    measure = c("offspring_production", "selection_gradient", invader),
    error = c(default$offspring_production / reference$offspring_production - 1,
              gradient(log_default) / gradient(log_reference) - 1,
              log_error),
    trait_share = c(NA, NA, trait_share),
    met = c(abs(default$offspring_production /
                  reference$offspring_production - 1) <= accuracy_budget,
            abs(gradient(log_default) / gradient(log_reference) - 1) <=
              accuracy_budget,
            abs(log_error) <= accuracy_budget |
              trait_share <= accuracy_trait_budget),
    row.names = NULL)
}

# Every case's measures, its cases run in parallel where the platform forks.
accuracy_table <- function(cases = accuracy_cases()) {
  one <- function(name) {
    started <- proc.time()[["elapsed"]]
    out <- accuracy_measures(name, accuracy_outputs(cases[[name]], Control()),
                             accuracy_outputs(cases[[name]], control_accurate()))
    out$seconds <- round(proc.time()[["elapsed"]] - started)
    out
  }
  n <- plant_test_cores(length(cases))
  rows <- if (.Platform$OS.type == "unix" && n > 1L) {
    parallel::mclapply(names(cases), one, mc.cores = n, mc.preschedule = FALSE)
  } else {
    lapply(names(cases), one)
  }
  failed <- !vapply(rows, is.data.frame, logical(1))
  if (any(failed)) {
    stop("Cases that did not run: ",
         paste(names(cases)[failed], vapply(rows[failed], function(r) {
           paste(as.character(r), collapse = " ")
         }, ""), collapse = "; "))
  }
  do.call(rbind, rows)
}

test_that("supported models meet the accuracy contract at the default Control", {
  skip_if_not(accuracy_enabled(), paste("the accuracy measurement is opt-in:",
                                         "set PLANT_RUN_ACCURACY=1"))
  skip_on_cran()

  res <- accuracy_table()
  key <- paste(res$case, res$measure)
  misses <- accuracy_known_misses()
  expect_true(all(names(misses) %in% key))
  missed <- key %in% names(misses)
  res$held_to <- ifelse(missed, misses[key], NA)

  out <- Sys.getenv("PLANT_ACCURACY_OUT",
                    unset = file.path(tempdir(), "accuracy-contract.tsv"))
  utils::write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
  shown <- res[c("case", "measure", "error", "trait_share", "met")]
  shown$error <- sprintf("%+.2e", res$error)
  shown$trait_share <- ifelse(is.na(res$trait_share), "",
                              sprintf("%.1e", res$trait_share))
  shown$met <- ifelse(missed, sprintf("held to %g", res$held_to), res$met)
  message(paste(utils::capture.output(print(shown, row.names = FALSE)),
                collapse = "\n"))
  message("accuracy against the contract: written to ", out)

  for (i in which(!missed)) {
    expect_true(isTRUE(res$met[[i]]), label = sprintf(
      "%s: error %.2e%s, within the contract", key[[i]], res$error[[i]],
      if (is.na(res$trait_share[[i]])) "" else
        sprintf(", worth %.1e of the trait", res$trait_share[[i]])))
  }
  for (i in which(missed)) {
    expect_lte(abs(res$error[[i]]), res$held_to[[i]],
               label = sprintf("%s, a known miss: error %.2e, which",
                               key[[i]], res$error[[i]]))
  }
  # A known miss that now meets the contract is no longer one.
  expect_false(any(missed & res$met), label = paste(
    "a known miss that meets the contract, so remove it from",
    "accuracy_known_misses():", paste(key[missed & res$met], collapse = ", ")))
})
