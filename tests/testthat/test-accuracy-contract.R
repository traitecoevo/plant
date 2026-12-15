# The family's accuracy contract (plant-meta, governance/accuracy-contract.md)
# holds a stand's offspring production and its invaders' fitness to about 1% of
# their converged values, for every supported model at the default Control
# with the node schedule refined. This file measures that: each case is run at
# the default Control and at control_accurate(), both refined, and the first
# is held to the budget against the second.
#
# OPT-IN. Set PLANT_RUN_ACCURACY=1 (and NOT_CRAN=true) to run it; the real-use
# gate does so each night (.github/workflows/real-use-gate.yaml). The
# references take minutes, TF24's most of them. It writes one row per output
# to PLANT_ACCURACY_OUT, by default accuracy-contract.tsv in the session's
# temporary directory.
#
# The cases are the supported models (support-tiers.md) and, because event
# actions are supported, a harvest and a stand watered by pulses alone. Each
# is invaded by two strategies, a tenth below and a tenth above the resident's
# trait, on the resident's refined schedule, as run_mutant() invades.
#
# control_accurate() is a reference and not the limit. With the schedule
# tightened until the offspring stops moving, FF16's moves a further 2e-3 from
# it, TF24's 2e-4 and K93's 5e-5, so a measured error is good to about 2e-3:
# small beside the budget, and enough to tell whether an output is inside it.

accuracy_enabled <- function() identical(Sys.getenv("PLANT_RUN_ACCURACY"), "1")

# The share of the budget a stand output gets at the default Control.
accuracy_budget <- 1e-2

# Outputs that miss the budget, each with the ceiling it is held to until it
# meets it, so that the gate still says when one gets worse. Each ceiling
# sits a little above the miss it records, which is the same on Linux and
# macOS to three figures. All three are the
# fitness of an invader that differs from the resident. run_mutant() runs an
# invader on the resident's schedule, which refinement resolves for the
# resident alone: these errors fall as the schedule tightens and do not move
# with the ODE tolerance. K93's is still moving by half a per cent on a
# schedule ten times finer; TF24's two are invaders that all but fail, with
# a fitness 1e-5 and 4e-4 of the resident's.
accuracy_known_misses <- function() {
  c("k93 invasion_fitness b_0 = 0.0649" = 0.03,
    "tf24 invasion_fitness lma = 0.0908" = 0.05,
    "tf24_pulsed_rain invasion_fitness lma = 0.0908" = 0.025)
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
# resident's offspring production, then each invader's fitness, named by its
# trait value.
accuracy_outputs <- function(case, control) {
  sc <- case$scenario()
  sc$control <- control
  res <- run(sc, refine_schedule = TRUE)
  invaders <- case$resident * c(0.9, 1.1)
  mutants <- add_mutant(res$scenario$p, trait_matrix(invaders, case$trait),
                        hyperpar = case$hyperpar,
                        birth_rate = rep(1, length(invaders)))
  fitness <- run_mutant(res, mutants)$net_reproduction_ratios
  stats::setNames(
    c(res$offspring_production[[1]], fitness),
    c("offspring_production",
      sprintf("invasion_fitness %s = %s", case$trait, signif(invaders, 3))))
}

# One row per output of every case: its value at the default Control, at the
# reference, and the first's relative error against the second.
accuracy_table <- function(cases = accuracy_cases()) {
  one <- function(name) {
    started <- proc.time()[["elapsed"]]
    default <- accuracy_outputs(cases[[name]], Control())
    reference <- accuracy_outputs(cases[[name]], control_accurate())
    data.frame(case = name, output = names(default), default = default,
               reference = reference, error = default / reference - 1,
               seconds = round(proc.time()[["elapsed"]] - started),
               row.names = NULL)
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

test_that("supported models meet the accuracy budget at the default Control", {
  skip_if_not(accuracy_enabled(), paste("the accuracy measurement is opt-in:",
                                         "set PLANT_RUN_ACCURACY=1"))
  skip_on_cran()

  res <- accuracy_table()
  key <- paste(res$case, res$output)
  misses <- accuracy_known_misses()
  expect_true(all(names(misses) %in% key))
  res$held_to <- ifelse(key %in% names(misses), misses[key], accuracy_budget)

  out <- Sys.getenv("PLANT_ACCURACY_OUT",
                    unset = file.path(tempdir(), "accuracy-contract.tsv"))
  utils::write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
  shown <- res
  shown$error <- sprintf("%+.2e", res$error)
  message(paste(utils::capture.output(print(shown, row.names = FALSE,
                                            digits = 8)), collapse = "\n"))
  message("accuracy against the contract: written to ", out)

  for (i in seq_len(nrow(res))) {
    expect_lte(abs(res$error[[i]]), res$held_to[[i]],
               label = sprintf("%s: relative error %.2e, which", key[[i]],
                               res$error[[i]]))
  }
  # A known miss that now meets the budget is no longer one.
  met <- key %in% names(misses) & abs(res$error) <= accuracy_budget / 2
  expect_false(any(met), label = paste(
    "a known miss well inside the budget, so remove it from",
    "accuracy_known_misses():", paste(key[met], collapse = ", ")))
})
