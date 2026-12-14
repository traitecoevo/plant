## The patches the landscape solvers' tests run.

## One species of `model` at its testing trait, times `scale`, and seed rain
## `birth_rate`, under no fitness weighting, so that a run's offspring
## production is the seed the patch has produced: over `lifetime` years on the
## default schedule for that lifetime, or with an introduction `every` so many
## years.
landscape_parameters <- function(lifetime = NULL, model = "FF16",
                                 birth_rate = 20, every = NULL, scale = 1) {
  p <- testing_parameters(model)
  p$fitness_weighting <- "none"
  if (!is.null(lifetime)) {
    p$max_patch_lifetime <- lifetime
    p$node_schedule_times <- list()
  }
  traits <- switch(model, K93 = trait_matrix(0.059 * scale, "b_0"),
                   trait_matrix(0.0825 * scale, "lma"))
  p <- add_strategies(p, traits, birth_rate = birth_rate)
  if (!is.null(every)) {
    p$node_schedule_times <- list(seq(0, p$max_patch_lifetime - 1e-9,
                                      by = every))
  }
  p
}

## Seed rain prescribed from outside the landscape, at each patch's birth
## rate, with all offspring dispersed. A landscape given no dispersal is
## closed instead: its seed rain is its own dispersed offspring.
prescribed_arrivals <- function() {
  plant:::offspring_dispersal(arrivals = "prescribed")
}

stand_replacing <- function(hazard = plant:::hazard_weibull(30, 2), ...) {
  plant:::transition("stand-replacing", hazard, ...)
}

## A partial disturbance at a constant `rate` that removes `fraction` of the
## stems below 2 m.
partial <- function(rate = 0.1, fraction = 0.999) {
  plant:::transition("partial", rate,
                     harvest(fraction = fraction, size_max = 2))
}

## A scenario of `p` with the transitions given, its cohorts' density carried
## on `coordinate` where one is given.
landscape_scenario <- function(p, ..., coordinate = NULL) {
  ctrl <- control()
  if (!is.null(coordinate)) {
    ctrl$node_density_coordinate <- coordinate
  }
  scenario(p, control = ctrl, events = events(...))
}

## One species at seed rain `birth_rate` over a short lifetime, with a
## constant-rate stand-replacing disturbance.
disturbed_scenario <- function(lifetime = 10, rate = 0.2, model = "FF16",
                               birth_rate = 20, coordinate = NULL) {
  landscape_scenario(landscape_parameters(lifetime, model, birth_rate),
                     stand_replacing(rate), coordinate = coordinate)
}

## A seeder with no seed rain, which returns only when seed is brought in: an
## arrival at `arrival` per year (none at 0), while the seeder is absent,
## brings `seed` per unit area, and a disturbance at `disturbance` per year
## everywhere loses the store. The seeder disperses the share `dispersed` of
## its own seed, in each of `n` patches, and a release, of its store or of
## the seed brought in, arrives over `release_period` years.
arrival_landscape <- function(dispersed, arrival = 0.2, disturbance = 0.3,
                              brought = 2, n = 1, release_period = 0.1) {
  p <- landscape_parameters(20, birth_rate = 0, every = 0.25)
  transitions <- list(plant:::transition("disturbance", disturbance,
                                         store = "lose"))
  if (arrival > 0) {
    transitions <- c(list(plant:::transition(
      "arrival", plant:::hazard_state(function(s) {
        arrival * (s$density_1 == 0)
      }, arrival), plant:::patch_reset(offspring = brought))), transitions)
  }
  landscape(scenario(p, events = do.call(events, transitions)), n = n,
            dispersal = plant:::offspring_dispersal(dispersed = dispersed,
                                         store_lifetime = 10,
                                         release_period = release_period,
                                         arrivals = "prescribed"))
}

## `f()`, computed at the first call and kept for the rest.
once <- function(f) {
  value <- NULL
  function() {
    if (is.null(value)) {
      value <<- f()
    }
    value
  }
}
