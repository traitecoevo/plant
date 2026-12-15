## Reporting a landscape's result by state class. A state class is a reporting
## choice, not part of the model, so the classifier is given when a result is
## read: `classify` is a function from rows of the patch census, pivoted wide,
## to one class label per row.
##
## On a trajectory graph every quantity here is read off the same pieces: the
## recorded entries of each trajectory cut it into intervals; an interval
## takes the class of the entry it starts at; the patches on it are J_i times
## the trapezium of survival over it, as the graph's own shares are; patches
## cross from one interval to the next at J_i S_i, and leave an interval by a
## transition with J_i times its probability there. Within each trajectory
## and at each start point these flows balance, so any grouping of intervals
## gives a Markov chain whose stationary distribution is the groups' shares,
## the standard construction for lumping a chain into classes.
##
## Finite patches are read off the paths their patches took, over a window of
## calendar time, each patch weighted by its share of the landscape: a census
## row's class holds until the patch's next row. Under finite_patches(census =
## "entries") the rows are every schedule entry a patch reached; under
## "interval", the census times only.

##' The share of the landscape in each state class
##'
##' On a trajectory graph or a declared graph, the stationary shares; on a
##' declared graph's march, the shares at every step. For finite patches, the
##' share of patch-time spent in each class over \code{window}: each census
##' row's class holds until the patch's next row, and each patch counts by its
##' share of the landscape's area.
##'
##' @param res The result of \code{run()} on a landscape: a trajectory graph,
##'   a declared graph or its march, or finite patches.
##' @param classify A function from rows of the patch census to one class
##'   label per row.
##' @param window Finite patches only: the stretch of calendar time, two
##'   times, that the shares are taken over. By default the window the run
##'   averages its values over: \code{finite_patches()}'s \code{window}, or
##'   the second half of the run.
##' @param by_time Finite patches only: \code{TRUE} gives the shares over each
##'   census interval inside \code{window} rather than over the whole of it.
##' @return A data frame with \code{class} and \code{share}; with
##'   \code{by_time}, \code{time} (the end of each interval), \code{class} and
##'   \code{share}, every class seen in the window at every time; for a
##'   march, \code{time}, \code{class} and \code{share} at each step.
##' @export
landscape_class_shares <- function(res, classify, window = NULL,
                                   by_time = FALSE) {
  if (is_finite_patches_run(res)) {
    return(finite_patches_class_shares(res, classify, window, by_time))
  }
  if (inherits(res, "plant_declared_march")) {
    if (!is.null(window)) {
      stop("A march's class shares are given at every step: ",
           "landscape_class_shares() takes no `window` for it", call. = FALSE)
    }
    return(declared_march_class_shares(res, classify))
  }
  if (inherits(res, "plant_declared_graph")) {
    if (!is.null(window) || isTRUE(by_time)) {
      stop("A declared graph is stationary: landscape_class_shares() takes no ",
           "`window` or `by_time` for it", call. = FALSE)
    }
    return(declared_graph_class_shares(res, classify))
  }
  check_trajectory_graph_result(res, "landscape_class_shares", window, by_time)
  iv <- graph_intervals(res, classify)
  shares <- tapply(iv$mass, iv$class, sum)
  data.frame(class = names(shares), share = as.numeric(shares),
             stringsAsFactors = FALSE)
}

##' The distribution of time spent in each state class
##'
##' A spell is a run of one class along a trajectory. It ends where the
##' trajectory develops into another class, or at any transition, which starts
##' the patch on a new trajectory even where that begins in the same class.
##' The weight of a duration is the rate at which spells of that duration end,
##' patches per year per unit of landscape, so that within a class the weights
##' times the durations sum to the class's share. A spell ended by a
##' transition within an interval is counted at the interval's middle.
##'
##' For finite patches the spells are those the patches had: every spell that
##' began at or after the start of \code{window} (the burn-in) and ended by
##' its end. A spell still running at the end of the run is not counted, nor
##' is a class seen only on the row at which a transition occurs, which holds
##' for no time. Each spell weighs its patch's share of the landscape over the
##' window's length, so that the weights are spells ended per year per unit of
##' landscape; the weighted mean duration is the mean residence. Spells
##' longer than the window cannot be counted, so a short window favours short
##' spells.
##'
##' @inheritParams landscape_class_shares
##' @param res The result of \code{run()} on a landscape solved by
##'   \code{trajectory_graph()} or \code{finite_patches()}; a declared graph's
##'   is not taken.
##' @param window Finite patches only: the spells counted are those that began
##'   at or after its start and ended by its end. By default the window the run
##'   averages its values over.
##' @return A data frame with \code{class}, \code{duration} and \code{weight}.
##' @export
landscape_class_residence_times <- function(res, classify, window = NULL) {
  if (is_finite_patches_run(res)) {
    return(finite_patches_class_residence_times(res, classify, window))
  }
  check_trajectory_graph_result(res, "landscape_class_residence_times", window)
  iv <- graph_intervals(res, classify)
  spells <- split(iv, list(iv$start_point, iv$spell), drop = TRUE)
  out <- do.call(rbind, lapply(spells, function(s) {
    s <- s[order(s$interval), , drop = FALSE]
    entered <- s$age_lo[[1L]]
    J <- s$inflow[[1L]]
    m <- nrow(s)
    data.frame(class = s$class[[1L]],
               duration = c((s$age_lo + s$age_hi) / 2 - entered,
                            s$age_hi[[m]] - entered),
               weight = J * c(s$S_lo - s$S_hi, s$S_hi[[m]]),
               stringsAsFactors = FALSE)
  }))
  out <- out[out$weight > 0, , drop = FALSE]
  out <- stats::aggregate(weight ~ class + duration, data = out, FUN = sum)
  out <- out[order(out$class, out$duration), , drop = FALSE]
  rownames(out) <- NULL
  out
}

##' The Markov chain of a landscape's state classes
##'
##' Each state class becomes one state of a continuous-time Markov chain. Its
##' rate of development to another class is the flux of patches developing
##' across the boundary between them divided by the class's share, and its
##' rate of transition to the class of a start point is the flux of patches
##' that the transitions carry there divided by the same share. Its
##' stationary distribution is then the classes' shares, as
##' \code{landscape_class_shares()} gives them, to rounding.
##'
##' With \code{stages = k} each class is split into \code{k} sub-classes in
##' series, labelled \code{"<class>:<stage>"}, by the time since the patch
##' entered the class (along its trajectory, from the start of the run of the
##' class), at the times that cut the class's share into \code{k} equal parts.
##' A patch enters a class at its first stage. The sub-classes' shares sum to
##' the class's.
##'
##' For finite patches the chain is the one their paths estimate over
##' \code{window}: each rate is the moves the patches made from one class to
##' another, by development along a trajectory or by a transition, per unit of
##' time spent in the class, each patch weighted by its share of the
##' landscape. Its stationary distribution approaches
##' \code{landscape_class_shares()} as the landscape settles and the window
##' lengthens, but is not equal to it: the patches' occupancy can drift over
##' the window.
##'
##' @inheritParams landscape_class_shares
##' @param res The result of \code{run()} on a landscape solved by
##'   \code{trajectory_graph()} or \code{finite_patches()}; a declared graph's
##'   is not taken.
##' @param stages The number of sub-classes in series in each class.
##' @param window Finite patches only: the stretch of calendar time the moves
##'   and the time in each class are counted over. By default the window the
##'   run averages its values over.
##' @return A \code{plant_landscape_class_chain}: \code{classes}, the
##'   chain's states; \code{rates}, its generator matrix (development and
##'   transition summed; each row sums to zero); \code{shares}, its stationary
##'   distribution, as \code{class}, \code{share}; and \code{flows}, the
##'   rates by kind, which \code{tidy()} returns.
##' @export
landscape_class_chain <- function(res, classify, stages = 1, window = NULL) {
  if (is_finite_patches_run(res)) {
    return(finite_patches_class_chain(res, classify,
                                      check_count(stages, "stages"), window))
  }
  check_trajectory_graph_result(res, "landscape_class_chain", window)
  stages <- check_count(stages, "stages")
  iv <- graph_intervals(res, classify, stages)
  iv$label <- if (stages == 1L) iv$class else paste0(iv$class, ":", iv$stage)
  label_of <- function(start_point, interval) {
    iv$label[match(paste(start_point, interval),
                   paste(iv$start_point, iv$interval))]
  }
  ## Where patches arriving at a start point are first counted: its first
  ## interval, or, for a start point at the last entry of a trajectory, which
  ## has none and resets its patches at once, wherever that reset leads.
  arrows <- res$arrows
  first_label <- function(start_point) {
    while (!(start_point %in% iv$start_point)) {
      start_point <- arrows$to[arrows$from == start_point & arrows$k == 0L][[1L]]
    }
    label_of(start_point, 1L)
  }
  rows <- list()
  ## Development: from each interval to the next along its trajectory.
  last <- !duplicated(iv$start_point, fromLast = TRUE)
  inner <- which(!last)
  rows[[1L]] <- data.frame(from = iv$label[inner], to = iv$label[inner + 1L],
                           kind = "development",
                           flux = iv$inflow[inner] * iv$S_hi[inner],
                           stringsAsFactors = FALSE)
  ## Transitions: each arrow's probability, interval by interval, into the
  ## first interval of the start point it leads to; and the end of each
  ## trajectory.
  for (r in seq_len(nrow(arrows))) {
    from <- arrows$from[[r]]
    J <- res$start_points$inflow[[from]]
    hz <- res$trajectories[[from]]$hazards
    if (length(hz$S) < 2L) {
      next
    }
    if (arrows$k[[r]] == 0L) {
      m <- length(hz$S) - 1L
      flux <- J * hz$S[[m + 1L]]
    } else {
      m <- arrows$rows[[r]]
      flux <- J * arrows$share[[r]] * hz$pi[m, arrows$k[[r]]]
    }
    rows[[length(rows) + 1L]] <- data.frame(
      from = label_of(from, m), to = first_label(arrows$to[[r]]),
      kind = "transition", flux = flux, stringsAsFactors = FALSE)
  }
  flows <- do.call(rbind, rows)
  mass <- tapply(iv$mass, iv$label, sum)
  mass <- mass[mass > 0]
  flows <- flows[flows$from != flows$to & flows$flux > 0 &
                   flows$from %in% names(mass) & flows$to %in% names(mass), ,
                 drop = FALSE]
  flows <- stats::aggregate(flux ~ from + to + kind, data = flows, FUN = sum)
  flows$rate <- flows$flux / mass[flows$from]
  ## The classes in the order first met along the root trajectory and the
  ## start points after it, then by stage.
  classes <- names(mass)[order(match(names(mass), unique(iv$label)))]
  new_landscape_class_chain(flows, classes, stages)
}

## The chain from its rates by kind (`from`, `to`, `kind`, `rate`, over the
## labels of `classes`, in their order): the generator, its stationary
## distribution, and the rates as tidy() gives them.
new_landscape_class_chain <- function(flows, classes, stages) {
  Q <- matrix(0, length(classes), length(classes),
              dimnames = list(from = classes, to = classes))
  for (r in seq_len(nrow(flows))) {
    Q[flows$from[[r]], flows$to[[r]]] <- Q[flows$from[[r]], flows$to[[r]]] +
      flows$rate[[r]]
  }
  diag(Q) <- -rowSums(Q)
  class_of <- function(label) {
    if (stages == 1L) label else sub(":[0-9]+$", "", label)
  }
  flows <- data.frame(from = flows$from, to = flows$to, kind = flows$kind,
                      rate = as.numeric(flows$rate),
                      from_class = class_of(flows$from),
                      to_class = class_of(flows$to), stringsAsFactors = FALSE)
  flows <- flows[order(match(flows$from, classes), match(flows$to, classes),
                       flows$kind), , drop = FALSE]
  rownames(flows) <- NULL
  structure(list(classes = classes, rates = Q,
                 shares = data.frame(class = classes,
                                     share = markov_stationary(Q),
                                     stringsAsFactors = FALSE),
                 flows = flows, stages = stages),
            class = "plant_landscape_class_chain")
}

##' @export
##' @noRd
tidy.plant_landscape_class_chain <- function(x, ...) {
  x$flows
}

##' @export
##' @noRd
print.plant_landscape_class_chain <- function(x, ...) {
  cat(sprintf("<plant_landscape_class_chain> %d state(s)%s, %d rate(s)\n",
              length(x$classes),
              if (x$stages > 1L) sprintf(", %d stages per class", x$stages)
              else "", nrow(x$flows)))
  print(x$shares, row.names = FALSE)
  invisible(x)
}

## The stationary distribution of a generator matrix: x Q = 0, sum(x) = 1.
markov_stationary <- function(Q) {
  n <- nrow(Q)
  if (n == 1L) {
    return(1)
  }
  A <- t(Q)
  A[n, ] <- 1
  as.numeric(solve(A, c(rep(0, n - 1L), 1)))
}

## A graph's result, read with no setting that only finite patches take.
check_trajectory_graph_result <- function(res, what, window = NULL,
                                          by_time = FALSE) {
  if (!inherits(res, "plant_trajectory_graph")) {
    stop(what, "() takes the result of run() on a landscape solved by ",
         "trajectory_graph()",
         if (what == "landscape_class_shares") {
           ", declared_graph() or finite_patches()"
         } else {
           " or finite_patches(), not by declared_graph()"
         }, call. = FALSE)
  }
  if (!is.null(window) || !isFALSE(by_time)) {
    stop("A trajectory graph is stationary, so ", what, "() takes no ",
         "`window`", if (!isFALSE(by_time)) " or `by_time`", " for it",
         call. = FALSE)
  }
}

## One class label per census row, or a refusal saying what was wrong.
state_class_labels <- function(classify, census) {
  if (!is.function(classify)) {
    stop("`classify` is a function from rows of the patch census to one ",
         "class label per row", call. = FALSE)
  }
  labels <- classify(census)
  if (length(labels) != nrow(census) || anyNA(labels)) {
    stop("`classify` gave ", length(labels), " label(s), ",
         if (anyNA(labels)) "some missing, " else "", "for ", nrow(census),
         " census rows: it must give one label per row", call. = FALSE)
  }
  as.character(labels)
}

## ---- finite patches ------------------------------------------------------------

## The window a finite-patches run's classes are read over: as given, or the
## one the run averages its values over.
state_class_window <- function(res, window) {
  if (is.null(window)) {
    return(finite_patches_window(res$settings, res$time))
  }
  if (!is_window(window)) {
    stop("`window` is two times, the start and end of the stretch read, or ",
         "NULL for the window the run averages over", call. = FALSE)
  }
  if (window[[1L]] < 0 || window[[2L]] > res$time) {
    stop("`window` must lie within the run, from 0 to t = ", format(res$time),
         call. = FALSE)
  }
  as.numeric(window)
}

## A finite-patches run's census rows as the paths its patches took, each row
## classified: `patch`, `time`, `class`, `end` (the patch's next row, or the
## row's own time for its last), `area` (the patch's share of the landscape),
## `trajectory` and `spell` (a run of one class along one trajectory), both
## counted over the whole table, and `last_spell`, whether that spell was
## still going when the run ended.
finite_patches_class_rows <- function(res, classify) {
  wide <- census_wide(res$history$census)
  labels <- state_class_labels(classify, wide)
  n <- nrow(wide)
  same_patch <- c(FALSE, wide$patch[-1L] == wide$patch[-n])
  ahead <- c(same_patch[-1L], FALSE)
  end <- wide$time
  end[ahead] <- wide$time[which(ahead) + 1L]
  ## A transition starts the patch's age again from 0, so the patch stays on
  ## its trajectory only where its age grows by the time between two rows.
  continues <- same_patch &
    abs(c(0, diff(wide$age)) - c(0, diff(wide$time))) <= patch_time_tolerance
  spell <- spell_ids(labels, !continues)
  data.frame(patch = wide$patch, time = wide$time, class = labels, end = end,
             area = unname(patch_area_shares(res$landscape)[wide$patch]),
             trajectory = cumsum(!continues), spell = spell,
             last_spell = spell %in% spell[!ahead], stringsAsFactors = FALSE)
}

## The time each row's class holds inside the window.
time_held_in_window <- function(rows, window) {
  pmax(0, pmin(rows$end, window[[2L]]) - pmax(rows$time, window[[1L]]))
}

## The spells of finite_patches_class_rows(): `patch`, `class`, `trajectory`,
## `start`, `end`, `duration` (its rows' times summed), `area`, and
## `complete`, whether a later row of its patch ended it.
finite_patches_class_spells <- function(rows) {
  first <- !duplicated(rows$spell)
  last <- !duplicated(rows$spell, fromLast = TRUE)
  duration <- tapply(rows$end - rows$time, rows$spell, sum)
  data.frame(patch = rows$patch[first], class = rows$class[first],
             trajectory = rows$trajectory[first], start = rows$time[first],
             end = rows$end[last],
             duration = as.numeric(duration[as.character(rows$spell[first])]),
             area = rows$area[first], complete = !rows$last_spell[first],
             stringsAsFactors = FALSE)
}

finite_patches_class_shares <- function(res, classify, window, by_time) {
  rows <- finite_patches_class_rows(res, classify)
  window <- state_class_window(res, window)
  held <- rows$area * time_held_in_window(rows, window)
  if (!isTRUE(by_time)) {
    shares <- tapply(held, rows$class, sum)
    shares <- shares[shares > 0]
    return(data.frame(class = names(shares),
                      share = as.numeric(shares) / sum(held),
                      stringsAsFactors = FALSE))
  }
  ends <- sort(unique(res$history$offspring$time))
  ends <- ends[ends > window[[1L]] & ends <= window[[2L]]]
  classes <- sort(unique(rows$class[held > 0]))
  out <- lapply(ends, function(t) {
    start <- max(t - res$settings$census_interval, window[[1L]])
    held <- rows$area * time_held_in_window(rows, c(start, t))
    shares <- vapply(classes, function(cl) sum(held[rows$class == cl]),
                     numeric(1))
    data.frame(time = rep(t, length(classes)), class = classes,
               share = unname(shares) / sum(held), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, c(list(data.frame(time = numeric(0),
                                          class = character(0),
                                          share = numeric(0))), out))
  rownames(out) <- NULL
  out
}

finite_patches_class_residence_times <- function(res, classify, window) {
  window <- state_class_window(res, window)
  spells <- finite_patches_class_spells(
    finite_patches_class_rows(res, classify))
  spells <- spells[spells$complete & spells$duration > 0 &
                     spells$start >= window[[1L]] &
                     spells$end <= window[[2L]], , drop = FALSE]
  spells$weight <- spells$area / (window[[2L]] - window[[1L]])
  out <- if (nrow(spells) > 0L) {
    stats::aggregate(weight ~ class + duration, data = spells, FUN = sum)
  } else {
    spells[c("class", "duration", "weight")]
  }
  out <- out[order(out$class, out$duration), , drop = FALSE]
  rownames(out) <- NULL
  out
}

## A move is from one spell that holds for some time to the next such spell
## of its patch, at that spell's start: development along one trajectory,
## else a transition.
finite_patches_class_chain <- function(res, classify, stages, window) {
  rows <- finite_patches_class_rows(res, classify)
  window <- state_class_window(res, window)
  held <- rows$area * time_held_in_window(rows, window)
  if (stages > 1L) {
    since <- rows$time - rows$time[match(rows$spell, rows$spell)]
    rows$class <- paste0(rows$class, ":",
                         state_class_stages(rows$class, since, held, stages))
    rows$spell <- spell_ids(rows$class, c(TRUE, diff(rows$spell) != 0))
  }
  mass <- tapply(held, rows$class, sum)
  mass <- mass[mass > 0]
  spells <- finite_patches_class_spells(rows)
  spells <- spells[spells$duration > 0, , drop = FALSE]
  a <- seq_len(max(0L, nrow(spells) - 1L))
  b <- a + 1L
  moved <- spells$patch[a] == spells$patch[b] &
    spells$class[a] != spells$class[b] &
    spells$start[b] > window[[1L]] & spells$start[b] <= window[[2L]] &
    spells$class[a] %in% names(mass) & spells$class[b] %in% names(mass)
  same_trajectory <- spells$trajectory[a] == spells$trajectory[b]
  moves <- data.frame(from = spells$class[a], to = spells$class[b],
                      kind = ifelse(same_trajectory, "development",
                                    "transition"),
                      flux = spells$area[b], stringsAsFactors = FALSE)[moved, ]
  flows <- if (nrow(moves) > 0L) {
    stats::aggregate(flux ~ from + to + kind, data = moves, FUN = sum)
  } else {
    moves
  }
  flows$rate <- as.numeric(flows$flux / mass[flows$from])
  new_landscape_class_chain(
    flows, unique(rows$class[rows$class %in% names(mass)]), stages)
}

## Runs of equal labels, numbered from 1; `new` starts one regardless.
spell_ids <- function(labels, new = FALSE) {
  n <- length(labels)
  cumsum(new | c(TRUE, labels[-1L] != labels[-n]))
}

## Each row's stage within its class: the class's rows ordered by `since`, the
## time since its spell began, cut where their weights split the class into
## `stages` equal parts.
state_class_stages <- function(class, since, weight, stages) {
  stage <- rep(1L, length(class))
  if (stages == 1L) {
    return(stage)
  }
  for (cl in unique(class)) {
    in_class <- which(class == cl)
    o <- in_class[order(since[in_class])]
    total <- sum(weight[o])
    if (!(total > 0)) {
      next
    }
    cum <- cumsum(weight[o]) / total
    cuts <- vapply(seq_len(stages - 1L) / stages, function(q) {
      since[o][[which(cum >= q)[[1L]]]]
    }, numeric(1))
    stage[in_class] <- 1L + findInterval(since[in_class], cuts[cuts > 0])
  }
  stage
}

## The intervals between recorded entries along every trajectory of a graph:
## `start_point`, `interval` (its index along the trajectory), `age_lo` and
## `age_hi`, survival at each end (`S_lo`, `S_hi`), the trajectory's
## `inflow`, `mass` (the patches on it: the inflow times the trapezium of
## survival), `class` (of the entry it starts at), `spell` (the run of one
## class it belongs to along its trajectory), `spell_age` (the time since that
## run began, at the interval's start) and `stage`.
graph_intervals <- function(res, classify, stages = 1L) {
  wide <- do.call(rbind, lapply(seq_along(res$trajectories), function(i) {
    census <- res$trajectories[[i]]$census
    census$time <- NA_real_
    cbind(start_point = i, census)
  }))
  labels <- state_class_labels(classify, wide)
  iv <- do.call(rbind, lapply(seq_along(res$trajectories), function(i) {
    hz <- res$trajectories[[i]]$hazards
    a <- hz$age
    S <- hz$S
    n <- length(a)
    if (n < 2L) {
      return(NULL)
    }
    cls <- labels[wide$start_point == i]
    J <- res$start_points$inflow[[i]]
    m <- seq_len(n - 1L)
    spell <- spell_ids(cls[m])
    began <- a[m][match(spell, spell)]
    data.frame(start_point = i, interval = m, age_lo = a[m], age_hi = a[m + 1L],
               S_lo = S[m], S_hi = S[m + 1L], inflow = J,
               mass = J * interval_trapezia(a, S), class = cls[m],
               spell = spell, spell_age = a[m] - began,
               stringsAsFactors = FALSE)
  }))
  iv$stage <- state_class_stages(iv$class, iv$spell_age, iv$mass, stages)
  iv
}
