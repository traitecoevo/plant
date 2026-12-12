## The patch engine: one patch advanced over a stretch of calendar time under a
## given seed rain. Both of the landscape's solvers run their patches and
## trajectories through it, so that a difference between them is a difference
## in solving.
##
## A patch is a sequence of trajectories, held by a C++ PatchEngine
## (patch_engine.h): each trajectory is one deterministic runner on calendar
## time, which the engine builds from the trajectory's start point, steps and
## records the census of. R draws each trajectory's transition times when it
## starts, and they enter its schedule, so every stop is exact; the engine
## stops at each, and R decides whether the transition occurs. When one does,
## the patch starts on a new trajectory from the start point its outcome makes:
## a reset is bare ground; any other outcome is the state where the patch
## stands, with the outcome put at its instant.
##
## A patch is an environment, because the engine inside it is a live object
## that stepping moves: every function here moves the patch it is given, and
## none returns a copy.

## How far apart two times may be and still be one schedule entry: a stop that
## falls this close to an introduction replaces it.
engine_time_tolerance <- 1e-9

## The width, in years, of the ramp by which the seed rain changes where a
## trajectory needs it to step: at the end of a release, and just before the
## start of a trajectory resumed from a state. The rain is read at cohorts'
## birth dates, so each ramp has an introduction at both ends and none inside.
engine_rain_edge <- 1e-6

##' A patch for the landscape's solvers
##'
##' @param scenario The patch's scenario, with or without transitions. Its
##'   fitness weighting must be \code{"none"}, so that the offspring production
##'   a runner reports is the seed the patch has produced; each species' birth
##'   rate is one number, the seed rain prescribed when the seed coupling is
##'   not closed.
##' @param seed The landscape's \code{seed_coupling()}; by default seed all
##'   dispersed, and the seed rain the birth rate.
##' @param stops Calendar times every trajectory must stop at: exchange times,
##'   census times, the end of the run. They enter each trajectory's schedule
##'   as introductions of every species.
##' @param name The patch's name, for messages.
##' @param collect Whether the state at every census row is kept, so that a
##'   start point can be made from any of them (\code{patch_start_point(step =
##'   )}).
##' @param steps Whether each runner keeps a copy of its patch at every step,
##'   for a result's recorded steps (\code{record = "steps"}).
##' @param threads The threads that rate one patch's cohorts.
##' @return A patch, not yet started: an environment of class
##'   \code{plant_patch_engine}. Start it with \code{patch_start()}.
##' @noRd
patch_engine <- function(scenario, seed = seed_coupling(closed = FALSE),
                         stops = numeric(0), name = "1",
                         collect = FALSE, steps = FALSE, threads = 1L) {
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
    outcome_seed(tr$outcome, n, tr$name)
  }

  pe <- new.env(parent = emptyenv())
  pe$name <- name
  pe$scenario <- scenario
  pe$transitions <- transitions
  pe$types <- extract_RcppR6_template_types(p, "Parameters")
  pe$n_species <- n
  pe$seed <- seed_per_species(seed, n)
  pe$max_age <- p$max_patch_lifetime
  pe$prescribed <- prescribed_rain(p)
  pe$engine <- do.call("PatchEngine", pe$types)(
    p, live_environment(scenario$env),
    if (is.null(scenario$events)) empty_events() else
      strip_transitions(scenario$events),
    scenario$control, pe$seed$dispersed, pe$seed$store_lifetime,
    pe$seed$release_period, engine_rain_edge, engine_time_tolerance)
  pe$engine$stops <- sort(unique(as.numeric(stops)))
  pe$engine$collect <- isTRUE(collect)
  pe$engine$steps <- isTRUE(steps)
  pe$engine$threads <- check_threads(threads)
  pe$started <- FALSE
  pe$trajectory <- 0L
  pe$log <- empty_transition_log()
  class(pe) <- "plant_patch_engine"
  pe
}

##' Start a trajectory
##'
##' @param pe A patch, from \code{patch_engine()}.
##' @param t0 The calendar time the trajectory starts at.
##' @param start Where it starts, from \code{start_point()} or
##'   \code{patch_start_point()}; \code{NULL} is bare ground with an empty
##'   store.
##' @param seed_rain The dispersed seed rain over the stretch, per species
##'   (seed per unit area per year). \code{NULL} keeps the rain the patch has,
##'   or for a patch not yet started the prescribed birth rates; with closed
##'   seed coupling it must be given.
##' @param draw Whether to draw the trajectory's transition times. Without,
##'   no transition occurs and the trajectory runs to its end, as the graph
##'   runs one.
##' @return The patch, invisibly, standing at \code{t0} with one census row.
##' @noRd
patch_start <- function(pe, t0, start = NULL, seed_rain = NULL, draw = TRUE) {
  r <- patch_recipe(pe, t0, start, seed_rain, draw)
  if (!is.null(pe$ledger)) {
    ledger_next(pe, r$start)
  }
  ## The trajectory the patch was on, if any, ends here, and its seed joins
  ## the patch's account.
  if (is.null(r$start$from)) {
    pe$engine$start(t0, r$store, r$release, r$rain, r$draws$time, r$made_by)
  } else {
    pe$engine$start_from(r$start$from$engine, r$start$from$row, r$outcome,
                         r$store, r$release, r$rain, r$draws$time, r$made_by)
  }
  patch_seated(pe, r)
}

## Trajectories started on the patches `pes`, all of one model, the j-th from
## starts[[j]] at its time, as patch_start() starts one without draws, and on
## `patch_threads` threads.
patches_start <- function(pes, starts, seed_rain, patch_threads) {
  r <- Map(function(pe, start) {
    patch_recipe(pe, start$time, start, seed_rain, FALSE)
  }, pes, starts)
  take <- function(what) lapply(r, `[[`, what)
  from <- lapply(r, function(x) x$start$from)
  pes[[1L]]$engine$start_together(
    lapply(pes, `[[`, "engine"), lapply(from, `[[`, "engine"),
    vapply(from, function(f) if (is.null(f)) 0L else as.integer(f$row),
           integer(1)),
    take("outcome"), take("store"), take("release"), take("rain"),
    lapply(r, function(x) x$draws$time),
    vapply(r, `[[`, character(1), "made_by"),
    vapply(starts, `[[`, numeric(1), "time"), patch_threads)
  Map(patch_seated, pes, r)
  invisible(pes)
}

## What patch_start() starts a trajectory from, checked: the start point, its
## store and release, the seed rain, the draws, the outcome at its first
## instant and the transition that made it.
patch_recipe <- function(pe, t0, start, seed_rain, draw) {
  check_patch(pe)
  if (!is.numeric(t0) || length(t0) != 1L || !is.finite(t0)) {
    stop("Patch \"", pe$name, "\": `t0` is one calendar time", call. = FALSE)
  }
  n <- pe$n_species
  rain <- patch_seed_rain(pe, seed_rain)
  if (is.null(start)) {
    start <- start_point(t0, store = rep(0, n), release = rep(0, n))
  }
  if (!identical(as.numeric(start$time), as.numeric(t0))) {
    stop("Patch \"", pe$name, "\": the start point is at t = ",
         format(start$time, digits = 17), ", not at t0 = ",
         format(t0, digits = 17), call. = FALSE)
  }
  list(start = start, store = as.numeric(start$store),
       release = as.numeric(start$release), rain = rain,
       draws = if (draw) draw_transitions(pe$transitions, t0, t0 + pe$max_age)
               else empty_draws(),
       outcome = if (is.null(start$from)) empty_events() else
         events(outcome_events(start$outcome, t0)),
       made_by = if (is.na(start$transition)) "" else start$transition)
}

## The patch, its trajectory begun from recipe `r`.
patch_seated <- function(pe, r) {
  pe$started <- TRUE
  pe$trajectory <- pe$trajectory + 1L
  pe$start <- r$start
  pe$rain <- r$rain
  pe$draws <- r$draws
  invisible(pe)
}

## The patches `pes`, all of one model with no transition to draw on the way,
## each stepped to its own time to[[j]] with its census at every entry, on
## `patch_threads` threads.
patches_advance <- function(pes, to, patch_threads) {
  pes[[1L]]$engine$advance_each(lapply(pes, `[[`, "engine"), as.numeric(to),
                                patch_threads)
  invisible(pes)
}

##' Advance a patch to a calendar time
##'
##' Steps the patch to \code{to} through any transitions that occur on the
##' way: at an age draw the transition occurs; at a state hazard's proposal it
##' occurs with probability \code{h(state) / max}. A patch at the end of its
##' trajectory, age \code{max_patch_lifetime}, is reset there before it goes
##' on, as the transition \code{"max_patch_lifetime"}.
##'
##' @param pe A started patch.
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
patch_advance <- function(pe, to, every_entry = TRUE) {
  check_started(pe)
  if (!is.numeric(to) || length(to) != 1L || !is.finite(to)) {
    stop("Patch \"", pe$name, "\": `to` is one calendar time", call. = FALSE)
  }
  if (to < pe$engine$time) {
    stop("Patch \"", pe$name, "\" stands at t = ", format(pe$engine$time),
         ", past `to`", call. = FALSE)
  }
  if (!(to %in% pe$engine$stops) && !(to %in% pe$engine$entries)) {
    stop("Patch \"", pe$name, "\" cannot stop at t = ", format(to, digits = 17),
         ": a patch stops exactly only at its stops, given to patch_engine(), ",
         "and at the entries of its trajectory's schedule", call. = FALSE)
  }
  log_before <- nrow(pe$log)
  rows <- list()
  keep_rows <- function(from) {
    if (pe$engine$rows >= from) {
      rows[[length(rows) + 1L]] <<-
        cbind(trajectory = pe$trajectory,
              pe$engine$census[seq.int(from, pe$engine$rows), , drop = FALSE])
    }
  }
  first <- pe$engine$rows + 1L
  ends <- function(name, outcome, store) {
    keep_rows(first)
    end_trajectory(pe, name, outcome, store)
    first <<- 1L
  }
  repeat {
    status <- pe$engine$advance(to, every_entry)
    if (status == "arrived") {
      break
    }
    if (status == "complete") {
      ends("max_patch_lifetime", reset(), "release")
      next
    }
    k <- due_transition(pe, pe$engine$time)
    if (!is.na(k)) {
      tr <- pe$transitions[[k]]
      ends(tr$name, tr$outcome, tr$store)
    }
  }
  keep_rows(first)
  census <- if (length(rows) == 0L) NULL else
    as.data.frame(do.call(rbind, rows))
  invisible(list(census = census,
                 transitions = pe$log[seq_len(nrow(pe$log)) > log_before, ,
                                      drop = FALSE]))
}

##' Where a trajectory starts
##'
##' @param time The calendar time.
##' @param from Where the trajectory resumes from, as \code{list(engine, row)}:
##'   census row \code{row} of the patch engine \code{engine}, the state there
##'   and the seed rain its cohorts were born under; \code{NULL} for bare
##'   ground.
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
##' @param pe A started patch.
##' @param outcome The transition's outcome: \code{reset()} or an event
##'   constructor's outcome. A reset's release adds the seed it brings in.
##' @param store What the transition does to the store: \code{"release"},
##'   \code{"keep"} or \code{"lose"}.
##' @param step With \code{collect} on, the census row to start from, rather
##'   than where the patch stands.
##' @param transition The transition's name.
##' @noRd
patch_start_point <- function(pe, outcome, store, step = NULL,
                              transition = NA_character_) {
  check_started(pe)
  if (is.null(step)) {
    step <- pe$engine$rows
  } else {
    if (!pe$engine$collect) {
      stop("Patch \"", pe$name, "\" keeps no states: make it with collect = TRUE",
           call. = FALSE)
    }
    if (!is_index(step) || step > pe$engine$rows) {
      stop("Patch \"", pe$name, "\": `step` is a census row, 1 to ",
           pe$engine$rows, call. = FALSE)
    }
  }
  row <- pe$engine$row(step)
  time <- row[["time"]]
  held <- row[store_columns(pe)]
  names(held) <- NULL
  split <- store_split(held, store)
  if (identical(outcome$type, "reset")) {
    brought <- outcome_seed(outcome, pe$n_species, transition)
    return(start_point(time, store = split$carried,
                       release = split$released + brought,
                       transition = transition, brought = brought))
  }
  start_point(time, from = list(engine = pe$engine, row = step),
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
patch_census <- function(pe) {
  check_started(pe)
  as.data.frame(pe$engine$census)
}

##' The transitions a patch has undergone
##'
##' One row per transition: \code{time}, \code{age} (on the trajectory it
##' ended), \code{transition}, \code{outcome}, \code{trajectory}, the
##' count of start points the patch has had, the one this transition made
##' included, and \code{source}: \code{"own"} for a transition of the patch's
##' own, \code{"spread"} for one taken through a transition flow.
##' @noRd
patch_transitions <- function(pe) {
  check_patch(pe)
  pe$log
}

##' The patch's seed account, where it stands
##'
##' Per species: \code{produced}, the seed the patch has produced since it
##' started; \code{arrived}, the seed that has arrived in it, dispersed rain,
##' releases from its store and seed resets brought in; and \code{store}, what
##' its store holds. All
##' per unit area; a solver differences the first two over an interval.
##' @noRd
patch_seed_account <- function(pe) {
  check_started(pe)
  pe$engine$seed_account
}

## ---- trajectories ------------------------------------------------------------

## The transition that occurs at entry `e`, if any: the first draw there that
## occurs.
due_transition <- function(pe, e) {
  due <- pe$draws[pe$draws$time == e, , drop = FALSE]
  for (j in seq_len(nrow(due))) {
    tr <- pe$transitions[[due$transition[[j]]]]
    row <- patch_census_row(pe)
    if (draws_occur(due[j, , drop = FALSE], tr, row)) {
      return(due$transition[[j]])
    }
  }
  NA_integer_
}

## Whether draws of one transition occur, given the census rows where the patch
## reached them, row for row: an age draw always; a state hazard's proposal
## where its uniform draw falls below h(state) / max.
draws_occur <- function(draws, transition, census) {
  if (!inherits(transition$hazard, "plant_hazard_state")) {
    return(rep(TRUE, nrow(draws)))
  }
  h <- hazard_rate(transition$hazard, census, transition$name)
  draws$u < h / transition$hazard$max
}

## The trajectory the patch is on ends where it stands, by the transition
## named, and the patch starts on the next from the start point the outcome
## makes, under the same seed rain. `source` is "own" for a transition of the
## patch's own, "spread" for one it took through a transition flow.
end_trajectory <- function(pe, name, outcome, store, source = "own") {
  time <- pe$engine$time
  start <- patch_start_point(pe, outcome, store, transition = name)
  pe$log <- rbind(pe$log, data.frame(
    time = time, age = time - pe$engine$t0, transition = name,
    outcome = outcome$type, trajectory = pe$trajectory + 1L,
    source = source, stringsAsFactors = FALSE))
  patch_start(pe, time, start, seed_rain = pe$rain)
}

empty_transition_log <- function() {
  data.frame(time = numeric(0), age = numeric(0), transition = character(0),
             outcome = character(0), trajectory = integer(0),
             source = character(0), stringsAsFactors = FALSE)
}

## The dispersed seed rain a trajectory is started with, per species.
patch_seed_rain <- function(pe, seed_rain) {
  n <- pe$n_species
  if (is.null(seed_rain)) {
    if (pe$started) {
      return(pe$rain)
    }
    if (isTRUE(pe$seed$closed)) {
      stop("Patch \"", pe$name, "\": with closed seed coupling its seed rain ",
           "is the landscape's, so give `seed_rain`", call. = FALSE)
    }
    return(pe$prescribed)
  }
  if (!is.numeric(seed_rain) || length(seed_rain) != n || anyNA(seed_rain) ||
      !all(is.finite(seed_rain)) || any(seed_rain < 0)) {
    stop("Patch \"", pe$name, "\": `seed_rain` is ", n, " finite rate(s), one ",
         "per species, zero or more", call. = FALSE)
  }
  as.numeric(seed_rain)
}

## ---- the census ----------------------------------------------------------------

store_columns <- function(pe) {
  species_column("store", seq_len(pe$n_species))
}

## The census column of a per-species metric for species `i`.
species_column <- function(metric, i) {
  paste0(metric, "_", i)
}

## A census, wide as the engine writes it, as a long table: one row per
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
patch_census_row <- function(pe) {
  as.data.frame(t(pe$engine$row(pe$engine$rows)))
}

## Each species' seed rain as `p` prescribes it, its birth rate.
prescribed_rain <- function(p) {
  vapply(p$strategies, function(s) s$birth_rate_y[[1L]], numeric(1))
}

## Whether a patch's engine is still there: a result read back with
## readRDS() keeps its tables, not its engines.
engine_alive <- function(pe) {
  tryCatch({
    pe$engine$time
    TRUE
  }, error = function(e) FALSE)
}

check_patch <- function(pe) {
  if (!inherits(pe, "plant_patch_engine")) {
    stop("This is not a patch from patch_engine()", call. = FALSE)
  }
}

check_started <- function(pe) {
  check_patch(pe)
  if (!pe$started) {
    stop("Patch \"", pe$name, "\" has not started: patch_start() first",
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

## The seed the outcome of transition `transition` (its name) brings into a
## patch of `n` species, per species: a reset's `seed`, and none for any
## other outcome. This is the one check of an outcome's `seed`, which only a
## reset carries, one amount per species; patch_engine() runs it on every
## transition before a patch starts, and the graph's invaders are given none.
outcome_seed <- function(outcome, n, transition) {
  seed <- outcome$seed
  if (is.null(seed)) {
    return(rep(0, n))
  }
  if (!identical(outcome$type, "reset")) {
    stop("Transition \"", transition, "\": only reset() brings seed in, and ",
         "its outcome is \"", outcome$type, "\"", call. = FALSE)
  }
  if (length(seed) != n) {
    stop("Transition \"", transition, "\" brings ", length(seed),
         " amount(s) of seed in reset(seed = ), and the patch holds ", n,
         " species: give ", n, ", one per species", call. = FALSE)
  }
  seed
}

## The share of a release over `period` from `t0` that has arrived by time
## `t`: a release arrives evenly over its period, as the engine delivers it
## to within its ramp's width, and only while the trajectory it was released
## into runs, so `t` is at most that trajectory's end.
release_arrived <- function(t, t0, period) {
  pmin(pmax(t - t0, 0), period) / period
}

## A split of seed output by arrival `A` (columns: the rain, then each release
## in the order the engine gives them) with the share `share[k]` of release
## column k moved to the rain: seed brought in from outside the patch is an
## arrival from outside, as the rain is. A release's column is linear in its
## release rate, and the seed brought in and the store's release share one
## release curve, so the share of the column is exactly the share of the
## output that the seed brought in gave.
attribute_brought <- function(A, share) {
  if (!any(share > 0)) {
    return(A)
  }
  moved <- sweep(A[, -1L, drop = FALSE], 2L, share, `*`)
  A[, 1L] <- A[, 1L] + rowSums(moved)
  A[, -1L] <- A[, -1L, drop = FALSE] - moved
  A
}

## ---- seed by arrival ------------------------------------------------------------

## A trajectory's seed output split by the arrivals that produced it (the
## engine's `attribution` or a ride's `split`), since the trajectory's start,
## checked against its seed output since the start, `produced`.
split_since_start <- function(split, produced, species, t0) {
  A <- sweep(split, 2L, split[1L, ])
  gap <- max(abs(rowSums(A) - produced))
  if (!(gap <= 1e-8 * max(abs(produced), .Machine$double.xmin))) {
    stop("The split of species ", species, "'s seed output on the trajectory ",
         "from t = ", format(t0), " by the arrivals that produced it misses ",
         "its seed output by ", format(gap, digits = 3), " of ",
         format(max(abs(produced)), digits = 3), call. = FALSE)
  }
  A
}

## The net reproduction ratio with seed held in the patch: the dominant
## eigenvalue of the next-generation matrix over the ways a seed arrives. Its
## columns are the kinds of arrival, the seed that arrived by each being
## `arrived`; its rows are the seed each kind gave that arrives again, in the
## dispersed rain (`rain_rows`) or in a release (`release_rows`). A kind by
## which nothing arrived and into which no seed comes, such as a seed rain
## of zero where no seed is dispersed, is left out: with its row zero, it
## adds only a zero eigenvalue. A kind by which nothing arrived and into
## which seed comes has no ratio per seed, nor has the landscape: NA, as it
## is with no kind left.
arrival_ratio <- function(rain_rows, release_rows, arrived) {
  K <- rbind(rain_rows, release_rows)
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
