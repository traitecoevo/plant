## The landscape patch runner: one patch advanced over a stretch of calendar
## time under a given seed rain. Both of the landscape's solvers run their
## patches and trajectories through it, so that a difference between them is a
## difference in solving.
##
## A patch is a sequence of trajectories, held by a C++ LandscapePatchRunner
## (landscape_patch_runner.h): each trajectory is one deterministic runner on
## calendar time, which the patch runner builds from the trajectory's start
## point, steps and records the census of. R draws each trajectory's transition
## times when it starts, and they enter its schedule, so every stop is exact;
## the patch runner stops at each, and R decides whether the transition occurs.
## When one does, the patch starts on a new trajectory from the start point its
## outcome makes: a reset is bare ground; any other outcome is the state where
## the patch stands, with the outcome put at its instant.
##
## A patch is an environment, because the patch runner inside it is a live
## object that stepping moves: every function here moves the patch it is given,
## and none returns a copy.

## How far apart two times may be and still be one schedule entry: a stop that
## falls this close to an introduction replaces it.
patch_time_tolerance <- 1e-9

## The width, in years, of the ramp by which the seed rain changes where a
## trajectory needs it to step: at the end of a release, and just before the
## start of a trajectory resumed from a state. The rain is read at cohorts'
## birth dates, so each ramp has an introduction at both ends and none inside.
patch_ramp_width <- 1e-6

##' A patch for the landscape's solvers
##'
##' @param scenario The patch's scenario, with or without transitions. Its
##'   fitness weighting must be \code{"none"}, so that the offspring production
##'   a runner reports is the seed the patch has produced; each species' birth
##'   rate is one number, the seed rain prescribed when the dispersal is
##'   not closed.
##' @param dispersal The landscape's \code{offspring_dispersal()}; by default
##'   all offspring dispersed, and the seed rain the birth rate.
##' @param stops Calendar times every trajectory must stop at: the
##'   census times and the end of the run. They enter each trajectory's schedule
##'   as introductions of every species.
##' @param name The patch's name, for messages.
##' @param keep_states Whether the state at every census row is kept, so that a
##'   start point can be made from any of them (\code{start_point_after_transition(step =
##'   )}).
##' @param keep_steps Whether each runner keeps a copy of its patch at every
##'   step, for a result's recorded steps (\code{record = "steps"}).
##' @param threads The threads that rate one patch's cohorts.
##' @return A patch, not yet started: an environment of class
##'   \code{plant_landscape_patch_runner}. Start it with \code{start_trajectory()}.
##' @noRd
landscape_patch_runner <- function(scenario,
                                   dispersal = offspring_dispersal(
                                     arrivals = "prescribed"),
                                   stops = numeric(0), name = "1",
                                   keep_states = FALSE, keep_steps = FALSE,
                                   threads = 1L) {
  if (!inherits(scenario, "plant_scenario")) {
    stop("A patch is run from a scenario", call. = FALSE)
  }
  p <- scenario$p
  refuse <- function(...) stop("Patch \"", name, "\": ", ..., call. = FALSE)
  if (!identical(p$fitness_weighting, "none")) {
    refuse("its fitness weighting must be \"none\", so that its offspring ",
           "production is the seed it has produced; it is \"",
           p$fitness_weighting, "\"")
  }
  variable <- vapply(p$strategies, function(s) isTRUE(s$is_variable_birth_rate),
                     logical(1))
  if (any(variable)) {
    refuse("each species' birth rate must be one number, the seed rain it is ",
           "prescribed; species ", paste(which(variable), collapse = ", "),
           " has a curve")
  }
  if (names_introductions(scenario$events)) {
    refuse("its events name introductions, and a trajectory takes its ",
           "introductions from p$node_schedule_times, in patch age")
  }
  if (!any(lengths(p$node_schedule_times) > 0L)) {
    refuse("no species has an introduction schedule")
  }
  if (!is.numeric(stops) || anyNA(stops) || !all(is.finite(stops))) {
    refuse("`stops` are finite calendar times")
  }
  transitions <- scenario_transitions(scenario)
  check_transitions(transitions)
  n <- length(p$strategies)
  for (tr in transitions) {
    check_outcome_offspring(tr$outcome, n, tr$name)
  }

  lpr <- new.env(parent = emptyenv())
  lpr$name <- name
  lpr$scenario <- scenario
  lpr$transitions <- transitions
  lpr$types <- extract_RcppR6_template_types(p, "Parameters")
  lpr$n_species <- n
  lpr$dispersal <- dispersal_per_species(dispersal, n)
  lpr$max_age <- p$max_patch_lifetime
  lpr$prescribed <- prescribed_birth_rate(p)
  lpr$cpp <- do.call("LandscapePatchRunner", lpr$types)(
    p, live_environment(scenario$env),
    if (is.null(scenario$events)) empty_events() else
      strip_transitions(scenario$events),
    scenario$control, lpr$dispersal$dispersed, lpr$dispersal$store_lifetime,
    lpr$dispersal$release_period, patch_ramp_width, patch_time_tolerance)
  lpr$cpp$stops <- sort(unique(as.numeric(stops)))
  lpr$cpp$keep_states <- isTRUE(keep_states)
  lpr$cpp$keep_steps <- isTRUE(keep_steps)
  lpr$cpp$threads <- check_threads(threads)
  lpr$started <- FALSE
  lpr$trajectory <- 0L
  lpr$log <- empty_transition_log()
  class(lpr) <- "plant_landscape_patch_runner"
  lpr
}

##' Start a trajectory
##'
##' @param lpr A patch, from \code{landscape_patch_runner()}.
##' @param t0 The calendar time the trajectory starts at.
##' @param start Where it starts, from \code{start_point()} or
##'   \code{start_point_after_transition()}; \code{NULL} is bare ground with an empty
##'   store.
##' @param birth_rate The dispersed seed rain over the stretch, per species
##'   (offspring arriving per unit area per year). \code{NULL} keeps the rain
##'   the patch has, or for a patch not yet started the prescribed birth
##'   rates; under a closed seed rain it must be given.
##' @param draw Whether to draw the trajectory's transition times. Without,
##'   no transition occurs and the trajectory runs to its end, as the graph
##'   runs one.
##' @return The patch, invisibly, standing at \code{t0} with one census row.
##' @noRd
start_trajectory <- function(lpr, t0, start = NULL, birth_rate = NULL, draw = TRUE) {
  r <- trajectory_start_arguments(lpr, t0, start, birth_rate, draw)
  ## The trajectory the patch was on, if any, ends here, and its seed joins
  ## the patch's account.
  if (is.null(r$start$from)) {
    lpr$cpp$start(t0, r$store, r$release, r$birth_rate, r$draws$time, r$made_by)
  } else {
    lpr$cpp$start_from(r$start$from$cpp, r$start$from$row, r$outcome,
                       r$store, r$release, r$birth_rate, r$draws$time, r$made_by)
  }
  mark_trajectory_started(lpr, r)
}

## Trajectories started on the patches `lprs`, all of one model, the j-th from
## starts[[j]] at its time, as start_trajectory() starts one without draws. Every
## start point is read before any trajectory begins, so one may be a state
## that another of the patches leaves.
start_trajectories <- function(lprs, starts, birth_rate) {
  r <- Map(function(lpr, start) {
    trajectory_start_arguments(lpr, start$time, start, birth_rate, FALSE)
  }, lprs, starts)
  take <- function(what) lapply(r, `[[`, what)
  from <- lapply(r, function(x) x$start$from)
  lprs[[1L]]$cpp$start_together(
    lapply(lprs, `[[`, "cpp"), lapply(from, `[[`, "cpp"),
    vapply(from, function(f) if (is.null(f)) 0L else as.integer(f$row),
           integer(1)),
    take("outcome"), take("store"), take("release"), take("birth_rate"),
    lapply(r, function(x) x$draws$time),
    vapply(r, `[[`, character(1), "made_by"),
    vapply(starts, `[[`, numeric(1), "time"))
  Map(mark_trajectory_started, lprs, r)
  invisible(lprs)
}

## What start_trajectory() starts a trajectory from, checked: the start point, its
## store and release, the seed rain, the draws, the outcome at its first
## instant and the transition that made it.
trajectory_start_arguments <- function(lpr, t0, start, birth_rate, draw) {
  check_patch_runner(lpr)
  if (!is.numeric(t0) || length(t0) != 1L || !is.finite(t0)) {
    stop("Patch \"", lpr$name, "\": `t0` is one calendar time", call. = FALSE)
  }
  n <- lpr$n_species
  birth_rate <- patch_birth_rate(lpr, birth_rate)
  if (is.null(start)) {
    start <- start_point(t0, store = rep(0, n), release = rep(0, n))
  }
  if (!identical(as.numeric(start$time), as.numeric(t0))) {
    stop("Patch \"", lpr$name, "\": the start point is at t = ",
         format(start$time, digits = 17), ", not at t0 = ",
         format(t0, digits = 17), call. = FALSE)
  }
  list(start = start, store = as.numeric(start$store),
       release = as.numeric(start$release), birth_rate = birth_rate,
       draws = if (draw) draw_transitions(lpr$transitions, t0, t0 + lpr$max_age)
               else empty_draws(),
       outcome = if (is.null(start$from)) empty_events() else
         events(outcome_as_event_rows(start$outcome, t0)),
       made_by = if (is.na(start$transition)) "" else start$transition)
}

## The patch, its trajectory begun from recipe `r`.
mark_trajectory_started <- function(lpr, r) {
  lpr$started <- TRUE
  lpr$trajectory <- lpr$trajectory + 1L
  lpr$start <- r$start
  lpr$birth_rate <- r$birth_rate
  lpr$draws <- r$draws
  invisible(lpr)
}

## The patches `lprs`, all of one model with no transition to draw on the way,
## each stepped to its own time to[[j]] with its census at every entry, one
## after another.
patches_advance <- function(lprs, to) {
  lprs[[1L]]$cpp$advance_each(lapply(lprs, `[[`, "cpp"), as.numeric(to))
  invisible(lprs)
}

##' Advance a patch to a calendar time
##'
##' Steps the patch to \code{to} through any transitions that occur on the
##' way: at an age draw the transition occurs; at a state hazard's proposal it
##' occurs with probability \code{h(state) / max}. A patch at the end of its
##' trajectory, age \code{max_patch_lifetime}, is reset there before it goes
##' on, as the transition \code{"max_patch_lifetime"}.
##'
##' @param lpr A started patch.
##' @param to A calendar time the patch stops at: one of its stops, or an
##'   entry of its trajectory's schedule.
##' @param every_entry Whether the census is recorded at every schedule entry,
##'   or only where the patch stops: at its drawn times, at the end of a
##'   trajectory and at \code{to}.
##' @return Invisibly, what happened on the way: \code{census}, the census rows
##'   recorded, with the \code{trajectory} each belongs to first; and
##'   \code{transitions}, the transitions that occurred, as in
##'   \code{patch_transitions()}.
##' @noRd
patch_advance <- function(lpr, to, every_entry = TRUE) {
  check_patch_runner_started(lpr)
  if (!is.numeric(to) || length(to) != 1L || !is.finite(to)) {
    stop("Patch \"", lpr$name, "\": `to` is one calendar time", call. = FALSE)
  }
  if (to < lpr$cpp$time) {
    stop("Patch \"", lpr$name, "\" stands at t = ", format(lpr$cpp$time),
         ", past `to`", call. = FALSE)
  }
  if (!(to %in% lpr$cpp$stops) && !(to %in% lpr$cpp$entries)) {
    stop("Patch \"", lpr$name, "\" cannot stop at t = ",
         format(to, digits = 17), ": a patch stops exactly only at its stops, ",
         "given to landscape_patch_runner(), and at the entries of its ",
         "trajectory's schedule", call. = FALSE)
  }
  log_before <- nrow(lpr$log)
  rows <- list()
  keep_rows <- function(from) {
    if (lpr$cpp$rows >= from) {
      rows[[length(rows) + 1L]] <<-
        cbind(trajectory = lpr$trajectory,
              lpr$cpp$census[seq.int(from, lpr$cpp$rows), , drop = FALSE])
    }
  }
  first <- lpr$cpp$rows + 1L
  ends <- function(name, outcome, store) {
    keep_rows(first)
    end_trajectory(lpr, name, outcome, store)
    first <<- 1L
  }
  repeat {
    status <- lpr$cpp$advance(to, every_entry)
    if (status == "arrived") {
      break
    }
    if (status == "complete") {
      ends("max_patch_lifetime", patch_reset(), "release")
      next
    }
    k <- due_transition(lpr, lpr$cpp$time)
    if (!is.na(k)) {
      tr <- lpr$transitions[[k]]
      ends(tr$name, tr$outcome, tr$store)
    }
  }
  keep_rows(first)
  census <- if (length(rows) == 0L) NULL else
    as.data.frame(do.call(rbind, rows))
  invisible(list(census = census,
                 transitions = lpr$log[seq_len(nrow(lpr$log)) > log_before, ,
                                       drop = FALSE]))
}

##' Where a trajectory starts
##'
##' @param time The calendar time.
##' @param from Where the trajectory resumes from, as \code{list(cpp, row)}:
##'   census row \code{row} of the C++ patch runner \code{cpp}, the state
##'   there and the seed rain its cohorts were born under; \code{NULL} for
##'   bare ground.
##' @param outcome The outcome applied to that state at \code{time}, an event
##'   constructor's outcome; \code{NULL} for none.
##' @param store The seed store the trajectory starts with, per species.
##' @param release The seed released into the patch over the release period,
##'   per species: its store's release and the seed brought in.
##' @param transition The name of the transition that made the start point.
##' @param brought The part of \code{release} brought in from outside the
##'   patch, per species; \code{NULL} for none.
##' @noRd
start_point <- function(time, from = NULL, outcome = NULL, store, release,
                        transition = NA_character_, brought = NULL) {
  if (!is.null(outcome) && is.null(from)) {
    stop("An outcome other than a reset acts on a state", call. = FALSE)
  }
  if (!is.numeric(store) || !is.numeric(release) || anyNA(store) ||
      anyNA(release) || any(store < 0) || any(release < 0)) {
    stop("A start point's store and release are amounts of seed per unit ",
         "area, zero or more, per species", call. = FALSE)
  }
  list(time = time, from = from, outcome = outcome, store = store,
       release = release, transition = transition,
       brought = if (is.null(brought)) rep(0, length(release)) else brought)
}

##' The start point a transition leads to, from where the patch stands
##'
##' @param lpr A started patch.
##' @param outcome The transition's outcome: \code{patch_reset()} or an event
##'   constructor's outcome. A reset's release adds the seed it brings in.
##' @param store What the transition does to the store: \code{"release"},
##'   \code{"keep"} or \code{"lose"}.
##' @param step With \code{keep_states} on, the census row to start from, rather
##'   than where the patch stands.
##' @param transition The transition's name.
##' @noRd
start_point_after_transition <- function(lpr, outcome, store, step = NULL,
                                         transition = NA_character_) {
  check_patch_runner_started(lpr)
  if (is.null(step)) {
    step <- lpr$cpp$rows
  } else {
    if (!lpr$cpp$keep_states) {
      stop("Patch \"", lpr$name, "\" keeps no states: make it with ",
           "keep_states = TRUE", call. = FALSE)
    }
    if (!is_index(step) || step > lpr$cpp$rows) {
      stop("Patch \"", lpr$name, "\": `step` is a census row, 1 to ",
           lpr$cpp$rows, call. = FALSE)
    }
  }
  row <- lpr$cpp$row(step)
  time <- row[["time"]]
  held <- row[store_columns(lpr)]
  names(held) <- NULL
  split <- store_split(held, store)
  if (identical(outcome$type, "reset")) {
    brought <- check_outcome_offspring(outcome, lpr$n_species, transition)
    return(start_point(time, store = split$carried,
                       release = split$released + brought,
                       transition = transition, brought = brought))
  }
  start_point(time, from = list(cpp = lpr$cpp, row = step),
              outcome = outcome, store = split$carried,
              release = split$released, transition = transition)
}

##' The patch's census on its current trajectory
##'
##' One row per schedule entry reached: \code{time}; \code{age}, the time since
##' the start point; \code{height_max}; the model's census metrics where it
##' declares them; and per species \code{i}, \code{height_max_i},
##' \code{density_i} (individuals per unit area: the trapezium of the density
##' over the coordinate the runner carries it in, the boundary node closing
##' the grid as in the stand census), \code{offspring_i} (seed produced since
##' the start point, per unit area), \code{store_i}, and each census metric
##' of the species alone, \code{<metric>_i} (\code{leaf_area_i},
##' \code{mass_above_ground_i}, ...). A patch's census metric is its
##' species' columns added in species order, so it equals their sum exactly;
##' and since a cohort enters a census metric weighted by its density, a
##' species with no plants reads zero in each, where \code{height_max_i}
##' still reports its cohorts' height. A row
##' is the patch on arrival at its entry, before the actions at that instant,
##' so a trajectory started by an outcome that is not a reset shows the
##' outcome from its second row on.
##' @noRd
patch_census <- function(lpr) {
  check_patch_runner_started(lpr)
  as.data.frame(lpr$cpp$census)
}

##' The transitions a patch has undergone
##'
##' One row per transition: \code{time}, \code{age} (on the trajectory it
##' ended), \code{transition}, \code{outcome}, \code{trajectory}, the
##' count of start points the patch has had, the one this transition made
##' included.
##' @noRd
patch_transitions <- function(lpr) {
  check_patch_runner(lpr)
  lpr$log
}

##' The patch's seed account, where it stands
##'
##' Per species: \code{produced}, the seed the patch has produced since it
##' started; \code{arrived}, the seed that has arrived in it, dispersed rain,
##' releases from its store and seed resets brought in; and \code{store}, what
##' its store holds. All
##' per unit area; a solver differences the first two over an interval.
##' @noRd
patch_seed_account <- function(lpr) {
  check_patch_runner_started(lpr)
  lpr$cpp$seed_account
}

## ---- trajectories ------------------------------------------------------------

## The transition that occurs at entry `e`, if any: the first draw there that
## occurs.
due_transition <- function(lpr, e) {
  due <- lpr$draws[lpr$draws$time == e, , drop = FALSE]
  for (j in seq_len(nrow(due))) {
    tr <- lpr$transitions[[due$transition[[j]]]]
    row <- patch_census_row(lpr)
    if (is_draw_accepted(due[j, , drop = FALSE], tr, row)) {
      return(due$transition[[j]])
    }
  }
  NA_integer_
}

## Whether draws of one transition occur, given the census rows where the patch
## reached them, row for row: an age draw always; a state hazard's proposal
## where its uniform draw falls below h(state) / max.
is_draw_accepted <- function(draws, transition, census) {
  if (!inherits(transition$hazard, "plant_hazard_state")) {
    return(rep(TRUE, nrow(draws)))
  }
  h <- hazard_rate(transition$hazard, census, transition$name)
  draws$u < h / transition$hazard$max
}

## The trajectory the patch is on ends where it stands, by the transition
## named, and the patch starts on the next from the start point the outcome
## makes, under the same seed rain.
end_trajectory <- function(lpr, name, outcome, store) {
  time <- lpr$cpp$time
  start <- start_point_after_transition(lpr, outcome, store, transition = name)
  lpr$log <- rbind(lpr$log, data.frame(
    time = time, age = time - lpr$cpp$t0, transition = name,
    outcome = outcome$type, trajectory = lpr$trajectory + 1L,
    stringsAsFactors = FALSE))
  start_trajectory(lpr, time, start, birth_rate = lpr$birth_rate)
}

empty_transition_log <- function() {
  data.frame(time = numeric(0), age = numeric(0), transition = character(0),
             outcome = character(0), trajectory = integer(0),
             stringsAsFactors = FALSE)
}

## The dispersed seed rain a trajectory is started with, per species.
patch_birth_rate <- function(lpr, birth_rate) {
  n <- lpr$n_species
  if (is.null(birth_rate)) {
    if (lpr$started) {
      return(lpr$birth_rate)
    }
    if (is_closed_seed_rain(lpr$dispersal)) {
      stop("Patch \"", lpr$name, "\": with a closed seed rain its seed rain ",
           "is the landscape's, so give `birth_rate`", call. = FALSE)
    }
    return(lpr$prescribed)
  }
  if (!is.numeric(birth_rate) || length(birth_rate) != n ||
      anyNA(birth_rate) || !all(is.finite(birth_rate)) || any(birth_rate < 0)) {
    stop("Patch \"", lpr$name, "\": `birth_rate` is ", n, " finite ",
         "rate(s), one per species, zero or more", call. = FALSE)
  }
  as.numeric(birth_rate)
}

## ---- the census ----------------------------------------------------------------

store_columns <- function(lpr) {
  species_column("store", seq_len(lpr$n_species))
}

## The census column of a per-species metric for species `i`.
species_column <- function(metric, i) {
  paste0(metric, "_", i)
}

## A census, wide as the patch runner writes it, as a long table: one row per
## census row and metric, a per-species metric named without its species,
## which is given apart, and a patch-level one with species NA. A column is a
## species' when its name ends in `_<i>`, which no patch-level column's does.
## Each row is keyed by `key`, a column named `name`.
census_long <- function(census, name, key) {
  columns <- setdiff(names(census), c("time", "age"))
  parsed <- regmatches(columns, regexec("^(.+)_([0-9]+)$", columns))
  per_species <- lengths(parsed) == 3L
  metric <- columns
  metric[per_species] <- vapply(parsed[per_species], `[[`, character(1), 2L)
  species <- rep(NA_character_, length(columns))
  species[per_species] <- vapply(parsed[per_species], `[[`, character(1), 3L)
  n <- nrow(census)
  out <- data.frame(key = rep(key, n * length(columns)),
                    time = rep(census$time, length(columns)),
                    age = rep(census$age, length(columns)),
                    metric = rep(metric, each = n),
                    species = rep(species, each = n),
                    value = unlist(census[columns], use.names = FALSE),
                    stringsAsFactors = FALSE)
  names(out)[[1L]] <- name
  out
}

## The census row the patch stands at, as a one-row data frame, which is what
## a state hazard reads.
patch_census_row <- function(lpr) {
  as.data.frame(t(lpr$cpp$row(lpr$cpp$rows)))
}

## Each species' seed rain as `p` prescribes it, its birth rate.
prescribed_birth_rate <- function(p) {
  vapply(p$strategies, function(s) s$birth_rate_y[[1L]], numeric(1))
}

## Whether a patch's patch runner is still there: a result read back with
## readRDS() keeps its tables, not its patch_runners.
is_patch_runner_alive <- function(lpr) {
  tryCatch({
    lpr$cpp$time
    TRUE
  }, error = function(e) FALSE)
}

check_patch_runner <- function(lpr) {
  if (!inherits(lpr, "plant_landscape_patch_runner")) {
    stop("This is not a patch from landscape_patch_runner()", call. = FALSE)
  }
}

check_patch_runner_started <- function(lpr) {
  check_patch_runner(lpr)
  if (!lpr$started) {
    stop("Patch \"", lpr$name, "\" has not started: start_trajectory() first",
         call. = FALSE)
  }
}

## ---- the store and the seed brought in -------------------------------------

## What a transition that does `how` to the store ("release", "keep" or
## "lose") leaves of a patch's store `store`, per species: `carried` on to the
## next trajectory and `released` into the patch.
store_split <- function(store, how) {
  none <- rep(0, length(store))
  switch(how,
         release = list(carried = none, released = store),
         keep = list(carried = store, released = none),
         lose = list(carried = none, released = none),
         stop("A transition's `store` is one of ",
              paste0("\"", store_actions, "\"", collapse = ", "),
              call. = FALSE))
}

## The offspring the outcome of transition `transition` (its name) brings into
## a patch of `n` species, per species: a reset's `offspring`, and none for
## any other outcome. This is the one check of an outcome's `offspring`, which
## only a reset carries, one amount per species; landscape_patch_runner() runs
## it on every transition before a patch starts.
check_outcome_offspring <- function(outcome, n, transition) {
  brought <- outcome$offspring
  if (is.null(brought)) {
    return(rep(0, n))
  }
  if (!identical(outcome$type, "reset")) {
    stop("Transition \"", transition, "\": only patch_reset() brings ",
         "offspring in, and its outcome is \"", outcome$type, "\"",
         call. = FALSE)
  }
  if (length(brought) != n) {
    stop("Transition \"", transition, "\" brings ", length(brought),
         " amount(s) in patch_reset(offspring = ), and the patch holds ", n,
         " species: give ", n, ", one per species", call. = FALSE)
  }
  brought
}

## The share of a release over `period` from `t0` that has arrived by time `t`:
## a release arrives evenly over its period, as the patch runner delivers it to
## within its ramp's width, and only while the trajectory it was released into
## runs, so `t` is at most that trajectory's end.
share_of_release_arrived <- function(t, t0, period) {
  pmin(pmax(t - t0, 0), period) / period
}

## The net reproduction ratio with seed held in the patch: the dominant
## eigenvalue of the next-generation matrix over the ways a seed arrives. Its
## columns are the kinds of arrival, the seed that arrived by each being
## `arrived`; its rows are the seed each kind gave that arrives again, in the
## dispersed rain (`dispersed_rows`) or in a release (`release_rows`). A kind by
## which nothing arrived and into which no seed comes, such as a seed rain
## of zero where no seed is dispersed, is left out: with its row zero, it
## adds only a zero eigenvalue. A kind by which nothing arrived and into
## which seed comes has no ratio per seed, nor has the landscape: NA, as it
## is with no kind left.
net_reproduction_ratio_from_arrivals <- function(dispersed_rows, release_rows, arrived) {
  K <- rbind(dispersed_rows, release_rows)
  some <- arrived > 0 | rowSums(K != 0 | is.na(K)) > 0
  if (!all(arrived[some] > 0)) {
    return(NA_real_)
  }
  if (!all(some)) {
    K <- K[some, some, drop = FALSE]
    arrived <- arrived[some]
  }
  if (length(arrived) == 0L) {
    return(NA_real_)
  }
  dominant_eigenvalue(sweep(K, 2L, arrived, `/`))
}

dominant_eigenvalue <- function(K) {
  max(Re(eigen(K, only.values = TRUE)$values))
}
