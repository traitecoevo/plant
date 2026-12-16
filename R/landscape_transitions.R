## Transitions, offspring dispersal and the landscape's solver settings: the
## constructors of one landscape model that two solvers take, finite patches
## and the trajectory graph. A transition is an event with a hazard: when it
## occurs, the patch leaves its trajectory and starts on a new one, from the
## start point its outcome makes. Nothing here names a model.

##' A transition: an event with a hazard
##'
##' A transition sends a patch from its trajectory to a new start point. Its
##' hazard says how readily it occurs; its outcome says what it does to the
##' patch. Every transition, reset or not, starts a new trajectory, so a
##' hazard written in age counts from the patch's last transition of any kind.
##'
##' @param name The transition's name, one string, unique among a scenario's
##'   transitions.
##' @param hazard A number, the constant rate per year; or a hazard from
##'   \code{hazard_weibull()}, \code{hazard_age()}, \code{hazard_state()}
##'   or \code{hazard_gated()}.
##' @param outcome \code{patch_reset()}, which returns the patch to its start
##'   point (bare ground, whatever offspring its store releases and whatever
##'   offspring the reset brings in), or an event constructor given without
##'   its time, as \code{harvest(fraction = 0.999, size_max = 2)}.
##' @param store What the transition does to the patch's seed store, for
##'   every species: \code{"release"} delivers it into the patch over the
##'   release period; \code{"keep"} carries it on to the next trajectory;
##'   \code{"lose"} destroys it, so that nothing is carried and nothing
##'   released. \code{NULL}, the default, releases it on a reset and keeps it
##'   otherwise.
##' @param to,from For a declared graph only (\code{declared_graph()}): the
##'   name of the start point the transition leads to, and the names of the
##'   start points on whose trajectories it can occur (\code{NULL}, every
##'   one). Finite patches and the emergent graph ignore both and make the
##'   start point from the outcome.
##' @return A \code{plant_transition}: a list with \code{name}, \code{hazard},
##'   \code{outcome}, \code{store}, \code{to} and \code{from}.
##' @export
transition <- function(name, hazard, outcome = patch_reset(), store = NULL,
                       to = NULL, from = NULL) {
  if (missing(name) || !is.character(name) || length(name) != 1L ||
      is.na(name) || name == "") {
    stop("A transition's `name` is one string", call. = FALSE)
  }
  if (missing(hazard)) {
    stop("Transition \"", name, "\" needs a `hazard`", call. = FALSE)
  }
  if (is.numeric(hazard) && !inherits(hazard, "plant_hazard")) {
    hazard <- hazard_constant(hazard)
  }
  if (!inherits(hazard, "plant_hazard")) {
    stop("Transition \"", name, "\": `hazard` is a number, the constant rate ",
         "per year, or hazard_weibull(), hazard_age() or hazard_state()",
         call. = FALSE)
  }
  if (!inherits(outcome, "plant_outcome")) {
    stop("Transition \"", name, "\": `outcome` is patch_reset(), or an event ",
         "constructor given without its time, as harvest(fraction = 0.999, ",
         "size_max = 2)", call. = FALSE)
  }
  if (identical(outcome$type, "harvest") && !(outcome$params$fraction < 1)) {
    stop("Transition \"", name, "\": a harvest outcome removes a fraction ",
         "below 1, because the deterministic solver scales each cohort's ",
         "density and a fraction of 1 leaves none to scale. A transition that ",
         "clears the patch is patch_reset()", call. = FALSE)
  }
  if (is.null(store)) {
    store <- if (identical(outcome$type, "reset")) "release" else "keep"
  }
  if (!is.character(store) || length(store) != 1L || is.na(store) ||
      !(store %in% store_actions)) {
    stop("Transition \"", name, "\": `store` is \"release\", \"keep\", ",
         "\"lose\" or NULL", call. = FALSE)
  }
  names_ok <- function(x, n) {
    is.null(x) || (is.character(x) && length(x) %in% n && !anyNA(x) &&
                     all(nzchar(x)))
  }
  if (!names_ok(to, 1L) || !names_ok(from, seq_len(max(1L, length(from))))) {
    stop("Transition \"", name, "\": `to` is one start point's name and ",
         "`from` one or more, or NULL", call. = FALSE)
  }
  structure(list(name = name, hazard = hazard, outcome = outcome,
                 store = store, to = to, from = from),
            class = "plant_transition")
}

## What a transition may do to the patch's seed store.
store_actions <- c("release", "keep", "lose")

##' The outcome that returns a patch to its start point
##'
##' Bare ground, plus whatever offspring the patch's store releases into it
##' and the offspring \code{offspring} brings in from outside the patch. The
##' offspring brought in are delivered over each species' release period, as a
##' release of the store is, and count as an arrival from outside, as the
##' seed rain does.
##' @param offspring Offspring per unit area brought into the patch at the
##'   reset, one amount per species, zero or more; \code{NULL}, the default,
##'   brings none.
##' @return A \code{plant_outcome}.
##' @export
patch_reset <- function(offspring = NULL) {
  if (is.null(offspring)) {
    return(structure(list(type = "reset"), class = "plant_outcome"))
  }
  if (!is.numeric(offspring) || length(offspring) == 0L ||
      anyNA(offspring) || !all(is.finite(offspring)) || any(offspring < 0)) {
    stop("patch_reset()'s `offspring` is the offspring per unit area brought ",
         "into the patch, one finite amount per species, zero or more",
         call. = FALSE)
  }
  structure(list(type = "reset", offspring = as.numeric(offspring)),
            class = "plant_outcome")
}

## An event constructor's outcome: what the constructor would schedule, given
## without its time. Applied by putting the event at the instant the
## transition occurs (outcome_as_event_rows()). `params` are the constructor's
## arguments, by name, in the order its action reads them.
new_event_outcome <- function(type, target, target_index, params) {
  for (name in names(params)) {
    value <- params[[name]]
    if (!is.numeric(value) || length(value) != 1L || is.na(value)) {
      stop("An outcome is one event: `", name, "` is one number", call. = FALSE)
    }
  }
  if (!is_index(target_index) || length(target_index) != 1L) {
    stop("An outcome's `species` is one index, counted from 1", call. = FALSE)
  }
  structure(list(type = type, target = target,
                 target_index = as.integer(target_index),
                 params = lapply(params, as.numeric)),
            class = "plant_outcome")
}

## The event an outcome schedules, at `time`. A reset schedules none: it is a
## new runner.
outcome_as_event_rows <- function(outcome, time) {
  if (identical(outcome$type, "reset")) {
    return(NULL)
  }
  event_rows(outcome$type, time = time, target = outcome$target,
             target_index = outcome$target_index, params = outcome$params)
}

## ---- hazards ---------------------------------------------------------------

## A constant rate per year; transition() makes one from a number.
hazard_constant <- function(rate) {
  if (!is.numeric(rate) || length(rate) != 1L || !is.finite(rate) || rate < 0) {
    stop("A constant hazard is one finite rate per year, zero or more",
         call. = FALSE)
  }
  structure(list(kind = "constant", rate = as.numeric(rate)),
            class = c("plant_hazard_age", "plant_hazard"))
}

##' Hazards for transitions
##'
##' \code{hazard_weibull()} is plant's patch-age regime as a rate in age, its
##' numbers taken from the regime the \code{"patch_age"} weighting uses:
##' \eqn{h(a) = k \lambda a^{k - 1}}{h(a) = k lambda a^(k - 1)}, with
##' \eqn{\lambda = (\Gamma(1 + 1/k) / \mu)^k}{lambda = (gamma(1 + 1/k) / mu)^k}
##' for mean interval \eqn{\mu}{mu} and shape \eqn{k}. \code{hazard_age(f)} is
##' any rate in age, \code{f(age)}, vectorised. \code{hazard_state(f, max)} is
##' a rate that depends on the patch's state: \code{f(state)} takes rows of
##' the patch census and returns one rate per row; \code{max} bounds it, for
##' drawing times by thinning, and a value above it stops the run. A row
##' holds \code{time}, \code{age}, \code{height_max} and the model's census
##' metrics for the patch, and per species \code{i} its \code{height_max_i},
##' \code{density_i}, \code{offspring_i}, \code{store_i} and each census
##' metric of that species alone, such as \code{mass_above_ground_i}, so
##' that a hazard can be gated on one species' share of the stand, as in
##' \code{s$mass_above_ground_1 > 0.5 * s$mass_above_ground}; a ratio of the
##' two is not a number on bare ground, where both are zero. Gate on a species'
##' density or a census metric rather than its \code{height_max_i}, which
##' reports the height of cohorts that hold no plants.
##'
##' @param mean_interval,shape The Weibull regime's mean interval between
##'   transitions (years) and shape.
##' @param f The rate, per year: a function of age (\code{hazard_age}) or of
##'   rows of the patch census (\code{hazard_state}).
##' @param max The largest rate \code{f} returns, per year.
##' @return A \code{plant_hazard}, for \code{\link{transition}()}.
##' @export
hazard_weibull <- function(mean_interval = 30, shape = 2) {
  positive <- function(x) is.finite(x) && x > 0
  structure(list(kind = "weibull",
                 mean_interval = check_scalar(
                   mean_interval, "hazard_weibull()", "mean_interval", positive,
                   "one positive number of years"),
                 shape = check_scalar(shape, "hazard_weibull()", "shape",
                                      positive, "one positive number")),
            class = c("plant_hazard_age", "plant_hazard"))
}

## A Weibull hazard's rate, cumulative hazard or its inverse at `x`.
weibull_at <- function(hazard, what, x) {
  weibull_hazard_cpp(hazard$mean_interval, hazard$shape, what, as.numeric(x))
}

##' @rdname hazard_weibull
##' @export
hazard_age <- function(f) {
  if (!is.function(f)) {
    stop("hazard_age() takes a function of age, f(age), or of age and ",
         "calendar time, f(age, time), vectorised", call. = FALSE)
  }
  ## A function of age and calendar time (an argument named `time`, or a
  ## second argument without a default) reads a regime that changes, such as
  ## disturbance becoming more frequent. It stays a hazard that does not read
  ## the stand, so it can be gated, inverted and integrated exactly as a hazard
  ## of age alone.
  args <- formals(f)
  required <- vapply(args, function(x) identical(x, quote(expr = )), logical(1))
  timed <- "time" %in% names(args) || sum(required) >= 2L
  ## A function that does not give one finite rate per age is refused here,
  ## where it is written, rather than at the first draw.
  ages <- c(0, 1, 10)
  check_rates(tryCatch(if (timed) f(ages, ages) else f(ages),
                       error = function(e) {
    stop("hazard_age()'s function fails at ages 0, 1 and 10: ",
         conditionMessage(e), call. = FALSE)
  }), 3L, "hazard_age()'s function, at ages 0, 1 and 10,")
  structure(list(kind = "age", f = f, timed = timed),
            class = c("plant_hazard_age", "plant_hazard"))
}

## Whether a hazard reads calendar time: a timed hazard_age(), or a gate on
## one. A hazard on the state may read the census's `time` column, and is
## treated as reading it.
is_timed_hazard <- function(hazard) {
  if (!is.null(hazard$gate)) is_timed_hazard(hazard$gate$hazard)
  else identical(hazard$kind, "state") || isTRUE(hazard$timed)
}

## A hazard in age's rate at ages `age`, at calendar times `time` where it
## reads them.
age_hazard_rate <- function(hazard, age, time) {
  if (isTRUE(hazard$timed)) hazard$f(age, time) else hazard$f(age)
}

##' @rdname hazard_weibull
##' @export
hazard_state <- function(f, max) {
  if (!is.function(f)) {
    stop("hazard_state() takes a function of the patch census, f(state), ",
         "returning one rate per row", call. = FALSE)
  }
  if (missing(max) || !is.numeric(max) || length(max) != 1L ||
      !is.finite(max) || max <= 0) {
    stop("hazard_state()'s `max` is one positive, finite rate per year: the ",
         "largest f(state) returns, by which transition times are drawn",
         call. = FALSE)
  }
  structure(list(kind = "state", f = f, max = as.numeric(max)),
            class = c("plant_hazard_state", "plant_hazard"))
}

##' A hazard in age that occurs only on one side of a threshold
##'
##' One branch of a fork: the event's hazard \code{hazard}, a function of age
##' alone, where the census column \code{column} lies below \code{threshold}
##' (\code{side = "below"}) or at or above it (\code{"above"}). Two such
##' hazards with the same event and opposite sides divide it between two
##' destinations. To finite patches and the emergent graph it is a
##' \code{hazard_state()}; a declared graph reads the gate and places the
##' crossing between recorded entries by linear interpolation of the column,
##' so that the hazard's integral is exact on either side of it.
##' @param hazard A number (a constant rate), \code{hazard_weibull()} or
##'   \code{hazard_age()}.
##' @param column A column of the patch census, such as \code{"store_1"}.
##' @param threshold The value of \code{column} at which the gate opens.
##' @param side \code{"below"} or \code{"above"}.
##' @param max The largest rate, per year, as \code{hazard_state()} takes it;
##'   for a constant hazard, the rate by default.
##' @return A \code{plant_hazard}, for \code{\link{transition}()}.
##' @export
hazard_gated <- function(hazard, column, threshold, side = c("below", "above"),
                         max = NULL) {
  side <- match.arg(side)
  if (is.numeric(hazard) && !inherits(hazard, "plant_hazard")) {
    hazard <- hazard_constant(hazard)
  }
  if (!inherits(hazard, "plant_hazard") ||
      !(hazard$kind %in% c("constant", "weibull", "age"))) {
    stop("hazard_gated()'s `hazard` is a hazard in age: a number, ",
         "hazard_weibull() or hazard_age()", call. = FALSE)
  }
  if (!is.character(column) || length(column) != 1L || is.na(column)) {
    stop("hazard_gated()'s `column` is one column of the patch census",
         call. = FALSE)
  }
  threshold <- check_scalar(threshold, "hazard_gated()", "threshold",
                            is.finite, "one finite number")
  if (is.null(max)) {
    if (!identical(hazard$kind, "constant")) {
      stop("hazard_gated() needs `max` for a hazard that is not constant",
           call. = FALSE)
    }
    max <- hazard$rate
  }
  is_open <- function(x) if (side == "below") x < threshold else x >= threshold
  out <- hazard_state(function(s) {
    hazard_rate(hazard, s) * is_open(s[[column]])
  }, max)
  out$gate <- list(hazard = hazard, column = column, threshold = threshold,
                   open = is_open)
  out
}

## Rates as a hazard must give them: `n` finite numbers, zero or more.
check_rates <- function(rates, n, what) {
  if (!is.numeric(rates) || length(rates) != n || anyNA(rates) ||
      !all(is.finite(rates)) || any(rates < 0)) {
    stop(what, " gave ", if (!is.numeric(rates)) "something other than numbers"
         else paste0(length(rates), " value(s), not ", n,
                     " finite rates of zero or more"), call. = FALSE)
  }
  invisible(rates)
}

## The hazard at each row of a patch census, per year. A state hazard above
## its `max` stops, naming where.
hazard_rate <- function(hazard, census, name = "a transition") {
  n <- nrow(census)
  rates <- switch(hazard$kind,
    constant = rep(hazard$rate, n),
    weibull = weibull_at(hazard, "rate", census$age),
    age = check_rates(age_hazard_rate(hazard, census$age, census$time), n,
                      paste0("Transition \"", name, "\"'s hazard")),
    state = check_rates(hazard$f(census), n,
                        paste0("Transition \"", name, "\"'s hazard")))
  if (identical(hazard$kind, "state") && any(rates > hazard$max)) {
    i <- which(rates > hazard$max)[[1L]]
    stop(sprintf(paste0(
      "Transition \"%s\": its hazard is %.6g at t = %.6g (age %.6g), above its ",
      "max of %.6g. Times are drawn at the rate max and accepted with ",
      "probability h / max, so max must bound the hazard"),
      name, rates[[i]], census$time[[i]], census$age[[i]], hazard$max),
      call. = FALSE)
  }
  rates
}

## The cumulative hazard of an age hazard, from age 0 to `age`, for a
## trajectory that began at calendar time `t0`.
hazard_cumulative <- function(hazard, age, t0 = 0) {
  switch(hazard$kind,
    constant = hazard$rate * age,
    weibull = weibull_at(hazard, "cumulative", age),
    age = vapply(age, function(a) {
      if (a <= 0) 0 else integrate_age_hazard(hazard, 0, a, t0)
    }, numeric(1)),
    stop("Only a hazard in age has a cumulative hazard in age", call. = FALSE))
}

## A hazard_age() rate integrated from age `lo` to age `hi`, along a
## trajectory that began at calendar time `t0`.
integrate_age_hazard <- function(hazard, lo, hi, t0 = 0) {
  stats::integrate(function(x) check_rates(age_hazard_rate(hazard, x, t0 + x),
                                           length(x),
                                           "hazard_age()'s function"),
                   lo, hi, rel.tol = 1e-10, subdivisions = 1000L)$value
}

## A timed hazard_age() integrated over each interval [lo, hi] of ages, with
## calendar time `clock(age)`, by five-point Gauss-Legendre on each interval
## (exact for a rate of degree nine in age): one call of the hazard for every
## interval at once, where a march integrates many short intervals for every
## start date. A clock with a kink, as one held at t0 before it, has its kink
## at an interval's end.
gauss_age_hazard <- function(hazard, lo, hi, clock) {
  x <- c(-0.906179845938664, -0.538469310105683, 0, 0.538469310105683,
         0.906179845938664)
  w <- c(0.236926885056189, 0.478628670499366, 0.568888888888889,
         0.478628670499366, 0.236926885056189)
  half <- (hi - lo) / 2
  ages <- outer((lo + hi) / 2, rep(1, 5L)) + outer(half, x)
  rates <- check_rates(
    age_hazard_rate(hazard, as.vector(ages), clock(as.vector(ages))),
    length(ages), "hazard_age()'s function")
  half * as.vector(matrix(rates, length(lo), 5L) %*% w)
}

## The age at which an age hazard's cumulative hazard reaches `e`, or Inf
## where it does not by `horizon`, for a trajectory that began at calendar
## time `t0`.
age_at_cumulative_hazard <- function(hazard, e, horizon, t0 = 0) {
  if (identical(hazard$kind, "constant")) {
    a <- if (hazard$rate > 0) e / hazard$rate else Inf
  } else if (identical(hazard$kind, "weibull")) {
    a <- weibull_at(hazard, "inverse", e)
  } else {
    ## Bracketed by doubling from one year, so that the root is sought over a
    ## span near it rather than over the whole trajectory.
    lo <- 0
    hi <- min(1, horizon)
    while (hazard_cumulative(hazard, hi, t0) < e) {
      if (hi >= horizon) {
        return(Inf)
      }
      lo <- hi
      hi <- min(2 * hi, horizon)
    }
    a <- stats::uniroot(function(x) hazard_cumulative(hazard, x, t0) - e,
                        c(lo, hi), tol = 1e-10 * max(1, hi))$root
  }
  if (a > horizon) Inf else a
}

## Transition times drawn ahead for a trajectory starting at `t0` and lasting
## until `horizon`, in calendar time. An age hazard gives at most one time, by
## inverting its cumulative hazard at an exponential draw. A state hazard gives
## the proposals of a Poisson process at its `max`, each carrying the uniform
## draw that decides it when the patch reaches it: accepted where u < h / max.
## Every random number the trajectory needs is drawn here, transition by
## transition, so the draws do not depend on the state the patch reaches.
draw_transitions <- function(transitions, t0, horizon) {
  rows <- lapply(seq_along(transitions), function(k) {
    tr <- transitions[[k]]
    h <- tr$hazard
    if (inherits(h, "plant_hazard_age")) {
      a <- age_at_cumulative_hazard(h, stats::rexp(1), horizon - t0, t0)
      times <- if (is.finite(a)) t0 + a else numeric(0)
      u <- rep(NA_real_, length(times))
      kind <- rep("age", length(times))
    } else {
      times <- numeric(0)
      t <- t0
      repeat {
        t <- t + stats::rexp(1, h$max)
        if (t >= horizon) break
        times <- c(times, t)
      }
      u <- stats::runif(length(times))
      kind <- rep("proposal", length(times))
    }
    data.frame(time = times, transition = rep(k, length(times)),
               kind = kind, u = u, stringsAsFactors = FALSE)
  })
  draws <- do.call(rbind, c(list(empty_draws()), rows))
  draws <- draws[order(draws$time), , drop = FALSE]
  rownames(draws) <- NULL
  draws
}

empty_draws <- function() {
  data.frame(time = numeric(0), transition = integer(0), kind = character(0),
             u = numeric(0), stringsAsFactors = FALSE)
}

## ---- transitions on events and scenarios ------------------------------------

## The transitions an events list carries beside it, as a list; none for an
## events list without.
event_transitions <- function(ev) {
  if (is.null(ev)) {
    return(list())
  }
  attr(ev, "transitions", exact = TRUE) %||% list()
}

## A scenario's transitions.
scenario_transitions <- function(sc) {
  event_transitions(sc$events)
}

## An events list's own rows, without the transitions beside it.
strip_transitions <- function(ev) {
  attr(ev, "transitions") <- NULL
  ev
}

## A landscape as its solvers take it. A patch weighting fitness by patch age,
## with no transition of its own, carries that regime as one stand-replacing
## transition with the regime's hazard, and weights by nothing, so that
## disturbance is counted once. Any other patch is left as it is, and the
## solvers refuse a weighting other than "none".
patch_age_as_transition <- function(x) {
  for (i in seq_along(x$patches)) {
    sc <- x$patches[[i]]
    if (!inherits(sc, "plant_scenario") ||
        !identical(sc$p$fitness_weighting, "patch_age") ||
        length(scenario_transitions(sc)) > 0L) {
      next
    }
    regime <- weibull_patch_age_cpp(sc$p$max_patch_lifetime)
    sc$events <- events(sc$events, transition(
      "stand-replacing",
      hazard_weibull(regime[["mean_interval"]], regime[["shape"]])))
    sc$p$fitness_weighting <- "none"
    x$patches[[i]] <- sc
  }
  x
}

## Transitions checked as a set: each a transition, each name its own.
check_transitions <- function(transitions) {
  if (!all(vapply(transitions, inherits, logical(1), "plant_transition"))) {
    stop("A transition is what transition() returns", call. = FALSE)
  }
  names <- vapply(transitions, `[[`, character(1), "name")
  if (anyDuplicated(names) > 0L) {
    stop("Two transitions are named \"", names[duplicated(names)][[1L]],
         "\"; each needs a name of its own", call. = FALSE)
  }
  invisible(transitions)
}

## ---- offspring dispersal ----------------------------------------------------

##' How offspring disperse between the patches of a landscape
##'
##' A stand's offspring are split: the share \code{dispersed} joins the
##' landscape's seed rain, and the rest is held in the patch, in its store. The
##' store loses offspring at rate \code{1 / store_lifetime}, and a transition
##' that releases it delivers them into the same patch, arriving over the first
##' \code{release_period} years of the next trajectory; a transition that loses
##' the store destroys them. The offspring a reset brings in
##' (\code{patch_reset(offspring = )}) are delivered over the release period in
##' the same way, whether the reset releases, keeps or loses the store.
##'
##' With \code{arrivals = "closed"} the seed rain is the landscape's own
##' dispersed output, and none comes from outside the landscape: each species'
##' birth rate is only where the solver starts, the first step of the graph's
##' fixed point. With \code{"prescribed"} the seed rain is each patch's birth
##' rate, prescribed from outside, and the store is still the patch's own. The
##' trajectory graph runs a landscape given no dispersal as
##' \code{offspring_dispersal()}, closed and all offspring dispersed; finite
##' patches take a prescribed rain only.
##'
##' A species that holds offspring (\code{dispersed} below 1) has no net
##' reproduction ratio from the graph or from finite patches, \code{NA}: the
##' ratio with a store, over the arrivals that produced the offspring, is not
##' built. The graph's other results, stores settled included, are unaffected.
##'
##' @param dispersed The share of each species' offspring that joins the seed
##'   rain; the rest is held in the patch's store.
##' @param store_lifetime The mean life of offspring in the store, in years;
##'   \code{Inf} keeps them until a transition releases or loses them.
##' @param release_period The years over which a released store, or the
##'   offspring a reset brings in, arrive.
##' @param arrivals \code{"closed"}, the seed rain the landscape's own output,
##'   or \code{"prescribed"}, each patch's birth rate.
##' @return A \code{plant_offspring_dispersal}. \code{dispersed},
##'   \code{store_lifetime} and \code{release_period} may each be one value or
##'   one per species.
##' @export
offspring_dispersal <- function(dispersed = 1, store_lifetime = Inf,
                                release_period = 0.1,
                                arrivals = c("closed", "prescribed")) {
  number <- function(x, what, ok, says) {
    if (!is.numeric(x) || length(x) == 0L || anyNA(x) || !all(ok(x))) {
      stop("offspring_dispersal()'s `", what, "` is ", says, ", one value or ",
           "one per species", call. = FALSE)
    }
    as.numeric(x)
  }
  dispersed <- number(dispersed, "dispersed", function(x) x >= 0 & x <= 1,
                      "a share, between 0 and 1")
  store_lifetime <- number(store_lifetime, "store_lifetime", function(x) x > 0,
                           "a mean life in years, positive (Inf keeps them)")
  release_period <- number(release_period, "release_period",
                           function(x) is.finite(x) & x > 0,
                           "a positive, finite number of years")
  if (!is.character(arrivals) || length(arrivals) == 0L || anyNA(arrivals)) {
    stop("offspring_dispersal()'s `arrivals` is \"closed\" or \"prescribed\"",
         call. = FALSE)
  }
  arrivals <- match.arg(arrivals)
  structure(list(dispersed = dispersed, store_lifetime = store_lifetime,
                 release_period = release_period, arrivals = arrivals),
            class = "plant_offspring_dispersal")
}

## Whether a landscape's dispersal closes its seed rain: the rain is its own
## dispersed output, with none from outside.
is_closed_seed_rain <- function(dispersal) {
  identical(dispersal$arrivals, "closed")
}

## Offspring dispersal as one value per species, for `n` species.
dispersal_per_species <- function(dispersal, n) {
  out <- dispersal
  for (what in dispersal_per_species_fields) {
    x <- dispersal[[what]]
    if (!(length(x) %in% c(1L, n))) {
      stop("offspring_dispersal()'s `", what, "` has ", length(x), " values, ",
           "and the patches hold ", n, " species: give one value, or one per ",
           "species", call. = FALSE)
    }
    out[[what]] <- rep_len(x, n)
  }
  out
}

## The settings of offspring_dispersal() given per species.
dispersal_per_species_fields <- c("dispersed", "store_lifetime",
                                  "release_period")

## Offspring dispersal that invaders can be run under: one value for every
## species, since the invaders are none of the residents' species, and all
## offspring dispersed, since fitness with a store is not built.
check_invader_dispersal <- function(dispersal) {
  values <- dispersal[dispersal_per_species_fields]
  if (any(lengths(values) > 1L)) {
    stop("offspring_dispersal() gives values per species, and the invaders ",
         "have none: give one value for every species to run invaders",
         call. = FALSE)
  }
  if (dispersal$dispersed < 1) {
    stop("Invader fitness when offspring are held in the patch ",
         "(offspring_dispersal(dispersed = ) below 1) is not built",
         call. = FALSE)
  }
  invisible(TRUE)
}

## ---- the landscape's solvers ------------------------------------------------

##' Finite patches: the solver settings
##'
##' The patches of a landscape run side by side on one calendar clock, each
##' with its own history of transitions. Each patch's census and the
##' offspring it produced are recorded every \code{census_interval} years, and
##' these census times enter every patch's introduction schedule.
##' \code{window} is the stretch of calendar time over which the landscape's
##' values are averaged, by default the second half of the run.
##'
##' Finite patches are independent: each patch's seed rain is its birth rate,
##' prescribed, as \code{offspring_dispersal(arrivals = "prescribed")} gives
##' it, and the patches run one at a time. A closed seed rain, which a
##' landscape given no dispersal has, is refused: patches that pass offspring
##' to each other during the run are not built.
##'
##' @param census_interval The years between census times.
##' @param window Two calendar times, the stretch the landscape's values are
##'   averaged over; \code{NULL} for the second half of the run.
##' @param census \code{"interval"}, the census at the census times only, or
##'   \code{"entries"}, at every schedule entry a patch reaches, so that a
##'   time average over patches can be taken exactly with a long census
##'   interval (each census time enters the schedule and moves the patch's
##'   steps).
##' @return Settings for \code{run(land, as = )}, of class
##'   \code{plant_finite_patches}.
##' @export
finite_patches <- function(census_interval = 0.5, window = NULL,
                           census = c("interval", "entries")) {
  census <- match.arg(census)
  census_interval <- check_scalar(census_interval, "finite_patches()",
                                  "census_interval",
                                  function(x) is.finite(x) && x > 0,
                                  "one positive number of years")
  if (!is.null(window) && !is_window(window)) {
    stop("finite_patches()'s `window` is two times, the start and end of the ",
         "stretch averaged over, or NULL for the second half of the run",
         call. = FALSE)
  }
  structure(list(census_interval = census_interval,
                 window = if (is.null(window)) NULL else as.numeric(window),
                 census = census),
            class = c("plant_finite_patches", "plant_landscape_solver"))
}

##' The trajectory graph: the solver settings
##'
##' The stationary landscape of many patches, solved on start points and
##' trajectories. \code{n_fork_ages} start points per transition that does not
##' reset, on each trajectory; start points merge where their census on
##' \code{merge_on} differs by at most \code{merge_tolerance}; a branch whose
##' share falls below \code{prune}, or deeper than \code{max_depth}, joins the
##' nearest start point; under a closed seed rain, which a landscape given
##' none has, the seed rain is found by an outer fixed point to
##' \code{tolerance}, starting from each species' birth rate, and under
##' \code{offspring_dispersal(arrivals = "prescribed")} it is the birth rate,
##' prescribed.
##'
##' A transition's fork ages cut its probability along a trajectory into
##' \code{n_fork_ages} consecutive stretches of equal probability; each
##' occurs at the two recorded entries that bound it, its probability shared
##' between them so that the stretch's mean fork age is kept. A reset that
##' brings no seed in occurs at every age to bare ground, as one arrow, while
##' the trajectory holds no store or the reset loses it; otherwise a reset
##' occurs at fork ages too, since the store it releases or carries, or the
##' seed it brings in, makes its start point. Where an outcome other than a
##' reset can occur, every recorded entry of a trajectory has an introduction
##' just before it, so that a start point made there begins with a cohort that
##' stands for seed arriving after the outcome alone.
##'
##' A start point an outcome makes joins an existing trajectory at the
##' recorded entry nearest its state, where the distance is at most
##' \code{merge_tolerance}: at the start of that trajectory, or partway along
##' it, where it lies on that trajectory, needs no run, and follows it to its
##' end, where it is reset as the transition \code{"max_patch_lifetime"}.
##' Otherwise it is run as a new trajectory, unless it would lie deeper than
##' \code{max_depth} or its weight falls below \code{prune}; then it joins
##' the nearest entry whatever the distance (a forced merge, whose share of
##' the patches is the result's \code{forced_merge_share}).
##'
##' The distance between two states is the largest, over the census columns
##' \code{merge_on} and the seed released into each, of their difference
##' divided by a scale: for a census column, the largest absolute value it
##' takes along the root trajectory (bare ground), or 1 where that is zero;
##' for a release, the larger of the two releases plus the seed the rain
##' brings over the release period. A recorded entry
##' partway along a trajectory carries no release. A start point is read at
##' the first recorded entry after it, where an outcome other than a reset has
##' been applied. \code{merge_on = NULL} compares the model's
##' census metrics for the patch, each species' density and each species'
##' store, and adds \code{height_max} and each \code{height_max_i} for a model
##' that declares no census metrics; a species' own census metrics
##' (\code{mass_above_ground_i}, ...) are compared only when named here.
##' A start point's weight, compared with \code{prune}, is
##' the probability of reaching it from bare ground along the arrows that
##' made it.
##'
##' The graph is experimental, and it is not held to the mean over finite
##' patches. In one measured case, FF16 under a stand-replacing hazard and a
##' partial disturbance that removes the stems below 2 m, the leaf area agreed
##' with 400 finite patches to within their sampling error, but offspring
##' production fell further below theirs as the settings tightened (8\% low
##' at the defaults, 32\% low at \code{n_fork_ages = 32},
##' \code{merge_tolerance = 0.02}, \code{prune = 1e-4}), and the mean
##' \code{height_max} was about 4\% low at every setting. FF16 declares census
##' metrics, so \code{merge_on = NULL} leaves height out and stands of
##' different heights merge; naming \code{height_max} in \code{merge_on}
##' closed most of both gaps at the settings tried. Check a result against
##' \code{run(land, as = finite_patches())} before relying on it.
##'
##' A species whose offspring per seed stay below one and no longer change as
##' its seed rain falls, while every other species has settled, does not
##' persist, and the fixed point stops with an error that says so.
##'
##' @param n_fork_ages The number of fork ages per transition and
##'   trajectory. How fast results converge in it depends on the landscape.
##'   A disturbance that does nothing, beside a constant stand-replacing
##'   hazard, was reproduced to about 1\% at 16 and about 14\% at 4 in one
##'   case; in another, with patches lasting at most 50 years, offspring
##'   production was 52\%, 14\%, 0.6\% and 4.6\% out at 4, 16, 64 and 256.
##' @param merge_on Census columns start points are compared on, or NULL.
##' @param merge_tolerance The largest distance at which a start point joins
##'   an existing trajectory.
##' @param prune The smallest weight a new start point may have.
##' @param max_depth The most transitions from bare ground a new start point
##'   may lie.
##' @param tolerance The largest relative difference between each species'
##'   dispersed output and its seed rain at the fixed point, and the largest
##'   relative change in the seed stores between iterations. A seed rain that
##'   does not reach it in 30 iterations is an error, of class
##'   \code{plant_seed_rain_unconverged}, or of class
##'   \code{plant_graph_unsettled} when the stores have not settled either.
##' @return Settings for \code{run(land, as = )}, of class
##'   \code{plant_graph_settings}.
##' @export
trajectory_graph <- function(n_fork_ages = 16, merge_on = NULL,
                             merge_tolerance = 0.05, prune = 1e-3,
                             max_depth = 3, tolerance = 1e-4) {
  n_fork_ages <- check_count(n_fork_ages, "n_fork_ages")
  if (!is.null(merge_on) &&
      (!is.character(merge_on) || length(merge_on) == 0L || anyNA(merge_on))) {
    stop("trajectory_graph()'s `merge_on` names columns of the patch census, ",
         "or is NULL", call. = FALSE)
  }
  scalar <- function(x, what, ok, says) {
    check_scalar(x, "trajectory_graph()", what, ok, says)
  }
  structure(list(
    n_fork_ages = n_fork_ages,
    merge_on = merge_on,
    merge_tolerance = scalar(merge_tolerance, "merge_tolerance",
                             function(x) is.finite(x) && x >= 0,
                             "one finite number, zero or more"),
    prune = scalar(prune, "prune", function(x) x >= 0 && x < 1,
                   "a share, at least 0 and below 1"),
    max_depth = check_count(max_depth, "max_depth", zero = TRUE),
    tolerance = check_fixed_point_tolerance(tolerance, "trajectory_graph()")),
    class = c("plant_graph_settings", "plant_landscape_solver"))
}

##' The declared trajectory graph: the solver settings
##'
##' A trajectory graph whose start points and transitions are named rather
##' than found. Each start point is bare ground with a declared release of
##' offspring, and has one trajectory; each transition names the start point
##' it leads to (\code{transition(to = )}) and the start points it can occur
##' from (\code{transition(from = )}). Nothing is discovered, merged or
##' pruned. Run without \code{until}, the result is the stationary landscape;
##' with \code{until}, the landscape is marched forward in calendar time from
##' \code{initial}, in steps of \code{time_step} years.
##'
##' @param start_points A named list, one entry per start point, each the
##'   offspring per unit area released into bare ground there, per species.
##' @param end Where the patches still on a trajectory at
##'   \code{max_patch_lifetime} go: a named character vector giving, for a
##'   start point, the start point its survivors go to; by default each
##'   returns to its own.
##' @param tolerance Under a closed seed rain, the largest relative
##'   difference between each species' dispersed output and its seed rain at
##'   the fixed point. A seed rain that does not reach it in 100 iterations is
##'   an error, of class \code{plant_seed_rain_unconverged}. A species whose
##'   offspring per seed stay below one and no longer change as its rain
##'   falls, while every other species has settled, does not persist, and is
##'   an error that says so.
##' @param time_step With \code{until}: the step, in years, by which the
##'   landscape is marched forward in calendar time.
##' @param start_dates With \code{until}, under drivers of growth that
##'   change: the calendar dates at which each start point's trajectory is
##'   run, between which a patch's trajectory is interpolated at fixed age; or
##'   one number, their spacing in years (10 by default). Given under constant
##'   drivers, the trajectories are still run at these dates.
##' @param initial With \code{until}: the landscape at time 0,
##'   \code{"stationary"} (the stationary landscape under the conditions at
##'   time 0) or shares of the landscape at named start points.
##' @return Settings for \code{run(land, as = )}, of class
##'   \code{plant_declared_graph_settings}.
##' @export
declared_graph <- function(start_points, end = NULL, tolerance = 1e-4,
                           time_step = 1, start_dates = NULL,
                           initial = "stationary") {
  ok <- !missing(start_points) && is.list(start_points) &&
    length(start_points) > 0L &&
    !is.null(names(start_points)) && !anyNA(names(start_points)) &&
    all(nzchar(names(start_points))) &&
    !anyDuplicated(names(start_points)) &&
    all(vapply(start_points, function(r) {
      is.numeric(r) && length(r) > 0L && all(is.finite(r)) && all(r >= 0)
    }, logical(1)))
  if (!ok) {
    stop("declared_graph()'s `start_points` is a list of releases, each ",
         "named once and each the offspring per unit area released, zero or ",
         "more, per species", call. = FALSE)
  }
  if (!is.null(end) && (!is.character(end) || is.null(names(end)))) {
    stop("declared_graph()'s `end` is a named character vector: for a ",
         "start point, the start point its trajectory's survivors go to",
         call. = FALSE)
  }
  time_step <- check_scalar(time_step, "declared_graph()", "time_step",
                            function(x) is.finite(x) && x > 0,
                            "one positive number of years")
  if (!is.null(start_dates) && (!is.numeric(start_dates) ||
      anyNA(start_dates) || !all(is.finite(start_dates)) ||
      (length(start_dates) == 1L && !(start_dates > 0)) ||
      (length(start_dates) > 1L && any(diff(start_dates) <= 0)))) {
    stop("declared_graph()'s `start_dates` is increasing calendar dates, ",
         "or one positive spacing in years", call. = FALSE)
  }
  structure(list(
    start_points = start_points, end = end,
    tolerance = check_fixed_point_tolerance(tolerance, "declared_graph()"),
    time_step = time_step, start_dates = start_dates, initial = initial),
    class = c("plant_declared_graph_settings", "plant_graph_settings",
              "plant_landscape_solver"))
}

## Whether graph settings are a declared graph's.
is_declared_graph <- function(settings) {
  inherits(settings, "plant_declared_graph_settings")
}

## A graph's fixed-point tolerance, one positive number.
check_fixed_point_tolerance <- function(tolerance, fn) {
  check_scalar(tolerance, fn, "tolerance", function(x) is.finite(x) && x > 0,
               "one positive number")
}

## `x` as a number, where it is one number for which `ok` holds; otherwise a
## refusal saying that function `fn`'s argument `what` is `says`.
check_scalar <- function(x, fn, what, ok, says) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !ok(x)) {
    stop(fn, "'s `", what, "` is ", says, call. = FALSE)
  }
  as.numeric(x)
}

## Whether `x` is a stretch of time: two finite times, the second later.
is_window <- function(x) {
  is.numeric(x) && length(x) == 2L && !anyNA(x) && all(is.finite(x)) &&
    x[[2L]] > x[[1L]]
}

## A whole number, 1 or more (or 0 or more), as an integer.
check_count <- function(x, what, zero = FALSE) {
  low <- if (zero) 0 else 1
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x) ||
      x < low || x != round(x) || x > .Machine$integer.max) {
    stop("`", what, "` is a whole number, ", low, " or more", call. = FALSE)
  }
  as.integer(x)
}

## The solver `as` names: "patches", "graph", or the settings of either.
landscape_solver <- function(as) {
  if (is.character(as) && length(as) == 1L && !is.na(as)) {
    if (identical(as, "patches")) {
      return(finite_patches())
    }
    if (identical(as, "graph")) {
      return(trajectory_graph())
    }
  }
  if (inherits(as, "plant_landscape_solver")) {
    return(as)
  }
  stop("`as` is \"patches\", \"graph\", finite_patches(), trajectory_graph() ",
       "or declared_graph()", call. = FALSE)
}
