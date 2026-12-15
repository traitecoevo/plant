## The declared trajectory graph: the stationary landscape solved on start
## points and transitions that the user names, as the trajectory-and-transition
## framework states it. Each start point is bare ground with a declared release
## of seed, and has one trajectory, run once by the landscape patch runner. Each
## transition names the start point it leads to. Along trajectory i, with S_i(a)
## = exp(-sum_k H_ik(a)), the probability of leaving by transition k is the drop
## in survival split by each transition's share of the cumulative hazard,
## interval by interval; P_ij sums those that lead to j, the inflows solve J =
## t(P) J, and the share of patches on trajectory i is J_i int S_i.
##
## Nothing is discovered, merged or pruned. A release that varies continuously
## (a store released at a disturbance) is binned by declaring more than one
## start point, and the result reports, beside each declared release, the mean
## release the transitions entering it actually bring, so that the user can see
## what the bin costs. A fork is two transitions sharing an event with opposite
## gates (hazard_gated()); the crossing of a gate is placed between recorded
## entries by interpolation, so the fork's probability does not depend on where
## the schedule's entries fall.

##' Run a landscape as a declared trajectory graph
##'
##' Reached by \code{run(land, as = declared_graph())}.
##' Checked as the emergent graph is, by \code{check_graph_landscape()}.
##' @return A \code{plant_declared_graph}.
##' @noRd
run_declared_graph <- function(x, settings, threads = 1L,
                               max_iterations = 100L) {
  started <- proc.time()[["elapsed"]]
  sc <- x$patches[[1L]]
  n_species <- length(sc$p$strategies)
  dispersal <- dispersal_per_species(x[["dispersal"]], n_species)
  transitions <- scenario_transitions(sc)
  check_declared_graph(transitions, settings$start_points, n_species,
                       settings$end)
  releases <- lapply(settings$start_points, as.numeric)
  run_count <- 0L
  solve_at <- function(birth_rate) {
    census <- lapply(releases, run_declared_trajectory, sc = sc,
                     dispersal = dispersal, birth_rate = birth_rate, threads = threads)
    run_count <<- run_count + length(census)
    g <- declared_graph_solve(census, transitions, settings$end)
    offspring <- species_column("offspring", seq_len(n_species))
    produced <- t(vapply(names(census), function(i) {
      survival_weighted_gain(g$survival[[i]], as.matrix(census[[i]][offspring]))
    }, numeric(n_species)))
    g$produced <- matrix(produced, length(census), n_species)
    g$offspring_production <- as.numeric(g$J %*% g$produced)
    g$dispersed_output <- g$offspring_production * dispersal$dispersed
    g$birth_rate <- birth_rate
    g$census <- census
    g
  }
  if (is_closed_seed_rain(dispersal)) {
    ## The dispersed seed rain at its fixed point, by iteration on its log,
    ## each step at most tenfold; the declared releases do not move. A
    ## species that disperses nothing has a rain of 0. One dying out keeps a
    ## small positive output, and is stopped as the emergent graph's is.
    birth_rate <- prescribed_birth_rate(sc$p)
    table <- NULL
    settled <- function(out, birth_rate) {
      ifelse(out == 0 & birth_rate == 0, TRUE,
             abs(out - birth_rate) <= settings$tolerance * pmax(out, birth_rate))
    }
    converged <- FALSE
    before <- NULL
    for (it in seq_len(max_iterations)) {
      g <- solve_at(birth_rate)
      out <- g$dispersed_output
      table <- rbind(table, c(iteration = it, birth_rate = birth_rate, output = out))
      if (all(settled(out, birth_rate))) {
        converged <- TRUE
        break
      }
      if (!is.null(before)) {
        stop_if_species_not_persisting(birth_rate, out / birth_rate,
                                       before$rain, before$ratio,
                                       settled(out, birth_rate),
                                       settings$tolerance)
      }
      before <- list(rain = birth_rate, ratio = out / birth_rate)
      change <- max(ifelse(out == 0 & birth_rate == 0, 0,
                           abs(out - birth_rate) / pmax(out, birth_rate)))
      birth_rate <- ifelse(out == 0, 0, ifelse(birth_rate == 0, out,
                     birth_rate * pmin(pmax(out / birth_rate, 0.1), 10)))
    }
    if (!converged) {
      stop_seed_rain_unconverged("declared graph", max_iterations, change,
                                 table)
    }
    g$fixed_point <- list(table = table, converged = converged)
  } else {
    g <- solve_at(prescribed_birth_rate(sc$p))
    g$fixed_point <- list(table = NULL, converged = NA)
  }
  g$released <- mean_release_into_start_points(g, transitions, n_species)
  g$landscape <- x
  g$settings <- settings
  g$cost <- list(elapsed = proc.time()[["elapsed"]] - started,
                 trajectories = run_count)
  new_declared_graph(g, releases)
}

## Whether a declared graph hangs together: every transition leads to a
## declared start point, from those it names; `end` names only them; and
## each start point gives a release per species.
check_declared_graph <- function(transitions, start_points, n_species,
                                 end = NULL) {
  points <- names(start_points)
  unknown <- setdiff(c(names(end), end), points)
  if (length(unknown) > 0L) {
    stop("trajectory_graph()'s `end` names ",
         paste0("\"", unknown, "\"", collapse = ", "), ", which is not a ",
         "declared start point", call. = FALSE)
  }
  if (anyDuplicated(names(end))) {
    stop("trajectory_graph()'s `end` names start point \"",
         names(end)[duplicated(names(end))][[1L]], "\" twice", call. = FALSE)
  }
  for (tr in transitions) {
    if (is.null(tr$to)) {
      stop("A declared graph needs each transition to name the start point ",
           "it leads to, and \"", tr$name, "\" names none: give ",
           "transition(..., to = )", call. = FALSE)
    }
    ## Every declared start point is bare ground with its declared release,
    ## so only a reset, which leaves bare ground, can lead to one.
    if (!identical(tr$outcome$type, "reset") || identical(tr$store, "keep")) {
      stop("Transition \"", tr$name, "\" leaves the patch other than as bare ",
           "ground (an outcome other than patch_reset(), or store = ",
           "\"keep\"), and a declared start point is bare ground",
           call. = FALSE)
    }
    if (identical(tr$name, "max_patch_lifetime")) {
      stop("\"max_patch_lifetime\" is the name the graph gives to reaching ",
           "the end of a trajectory: name the transition otherwise",
           call. = FALSE)
    }
    unknown <- setdiff(c(tr$to, tr$from), points)
    if (length(unknown) > 0L) {
      stop("Transition \"", tr$name, "\" names ",
           paste0("\"", unknown, "\"", collapse = ", "), ", which is not a ",
           "declared start point; they are ",
           paste0("\"", points, "\"", collapse = ", "), call. = FALSE)
    }
  }
  bad <- lengths(start_points) != n_species
  if (any(bad)) {
    stop("Start point \"", points[bad][[1L]], "\" gives ",
         lengths(start_points)[bad][[1L]], " release(s), and the patch holds ",
         n_species, " species", call. = FALSE)
  }
  invisible(TRUE)
}

## One trajectory from bare ground releasing `release`, run to its end under
## seed rain `rain`: its census at the entries of its schedule.
run_declared_trajectory <- function(release, sc, dispersal, birth_rate,
                                    threads = 1L, start = 0) {
  n <- length(release)
  lpr <- landscape_patch_runner(sc, dispersal, name = "declared graph",
                                threads = threads)
  if (any(release > 0)) {
    ## As the emergent graph does: the trajectory stops where the release
    ## ramps down, and those stops are not recorded entries.
    lpr$cpp$stops <- sort(unique(c(lpr$cpp$stops,
                                   lpr$cpp$release_ramp_ends(start))))
  }
  bare_ground <- start_point(start, store = rep(0, n), release = release)
  start_trajectories(list(lpr), list(bare_ground), birth_rate)
  patches_advance(list(lpr), lpr$cpp$horizon)
  census <- patch_census(lpr)
  census <- census[!(census$time %in% lpr$cpp$stops), , drop = FALSE]
  rownames(census) <- NULL
  ## The patch runner is kept for a replay of the trajectory.
  attr(census, "patch_runner") <- lpr
  census
}

##' Solve a declared graph on given trajectories
##'
##' The part of the declared graph that knows no model: \code{census} is a
##' named list of data frames, one per start point, each with \code{age} from
##' 0 and whatever columns the hazards read. A trajectory that nothing changes
##' along (a constant row repeated over ages) gives the special cases with no
##' stand model, such as a Markov chain or Levins' metapopulation.
##'
##' Each trajectory is solved on its recorded entries together with the ages
##' at which a gate opens or closes, so that no interval holds a crossing:
##' within an interval the drop in survival is split between transitions by
##' their shares of the cumulative hazard, which is exact where their hazards
##' keep a constant ratio, and a gate flipping inside an interval would break
##' that.
##' @param census Trajectories, named by start point.
##' @param transitions Transitions, each naming \code{to}.
##' @param end Where survivors at a trajectory's last entry go, a named
##'   character vector; by default each returns to its own start point.
##' @return A list: \code{P}, \code{J}, \code{mass} (time on each trajectory),
##'   \code{share}; per start point \code{survival} (at its recorded entries),
##'   \code{grid} (the entries and crossings it was solved on) and
##'   \code{leaving} (the probability of leaving by each transition in each
##'   interval of the grid); and \code{arrows}, one row per start point and
##'   transition.
##' @noRd
declared_graph_solve <- function(census, transitions, end = NULL) {
  points <- names(census)
  n <- length(points)
  to_end <- stats::setNames(points, points)
  to_end[names(end)] <- end
  P <- matrix(0, n, n, dimnames = list(points, points))
  survival <- leaving <- grid <- grid_survival <-
    stats::setNames(vector("list", n), points)
  mass <- stats::setNames(numeric(n), points)
  arrows <- NULL
  for (i in points) {
    d <- census[[i]]
    on <- transitions_from(transitions, i)
    lv <- declared_trajectory_hazards(d, on, name = i)
    a <- lv$age
    S <- lv$S
    pi <- lv$pi
    for (k in seq_along(on)) {
      P[i, on[[k]]$to] <- P[i, on[[k]]$to] + sum(pi[, k])
    }
    P[i, to_end[[i]]] <- P[i, to_end[[i]]] + S[[length(S)]]
    arrows <- rbind(arrows, data.frame(
      from = i, to = c(vapply(on, `[[`, character(1), "to"), to_end[[i]]),
      transition = c(colnames(pi), "max_patch_lifetime"),
      probability = c(colSums(pi), S[[length(S)]]), stringsAsFactors = FALSE))
    survival[[i]] <- S[match(d$age, a)]
    grid[[i]] <- a
    grid_survival[[i]] <- S
    leaving[[i]] <- pi
    mass[[i]] <- utils::tail(cumulative_trapezium(a, S), 1L)
  }
  J <- stats::setNames(graph_inflows(P, mass), points)
  arrows$flux <- J[arrows$from] * arrows$probability
  list(P = P, J = J, mass = mass, share = J * mass, survival = survival,
       grid = grid, grid_survival = grid_survival, leaving = leaving,
       arrows = arrows)
}

##' March a declared graph forward in calendar time
##'
##' The renewal equation of a declared graph under a regime that changes,
##' solved as cohorts of patches: the patches that start during step n of
##' width \code{time_step} are placed at its midpoint, tau_n, and follow the
##' trajectory of their start point from that date, with hazards read at
##' calendar time tau_n + a. A patch leaving cohort n's trajectory during
##' step m joins cohort m, so each step solves a system of size N for the
##' patches that start and leave again within it. Patches are conserved to
##' rounding, and the stationary inflows are an exact fixed point under a
##' regime that holds still.
##'
##' The landscape at \code{t0} is either the stationary one under the
##' conditions of \code{t0} (\code{initial = "stationary"}), carried as
##' cohorts that started before \code{t0} on a clock held at \code{t0} until
##' then, or named shares of the landscape at the start of named start points.
##' @param census Per start point, a data frame of the trajectory's census
##'   (with \code{age}), the same for every start date; or a list of
##'   \code{start_dates} and \code{runs}, one census per start date, between
##'   which a cohort's census is interpolated at fixed age.
##' @param transitions,end As \code{declared_graph_solve()}.
##' @param time_step The step, in years.
##' @param until The calendar time to march to, a whole number of steps from
##'   \code{t0}.
##' @param initial \code{"stationary"}, or a named vector of shares.
##' @param production Census columns whose increase along a trajectory is
##'   reported per step, weighted by survival (seed produced).
##' @return A list: \code{time} (step ends), \code{inflow} (steps by start
##'   points, per year), \code{share} (step ends by start points),
##'   \code{flux} (steps by arrows, per year), \code{arrows}, \code{branches}
##'   (each branch's probability by start date), \code{production},
##'   \code{patch_cohorts} and, per start point, the survival of every cohort at
##'   the ends of the steps it lives through (\code{survival}).
##' @noRd
declared_march_solve <- function(census, transitions, end = NULL, time_step,
                                 until, t0 = 0, initial = "stationary",
                                 production = character(0)) {
  points <- names(census)
  n <- length(points)
  dt <- time_step
  M <- round((until - t0) / dt)
  if (!(M >= 1L) || abs(t0 + M * dt - until) > 1e-9 * max(1, abs(until))) {
    stop("A march's `until` is a whole number of steps of ", dt, " from ",
         t0, call. = FALSE)
  }
  to_end <- stats::setNames(points, points)
  to_end[names(end)] <- end
  on <- lapply(stats::setNames(points, points), transitions_from,
               transitions = transitions)
  timed <- vapply(transitions, function(tr) is_timed_hazard(tr$hazard),
                  logical(1))
  ## The arrows, in the order of each trajectory's leaving table: its
  ## transitions, then the end of the trajectory.
  arrows <- do.call(rbind, lapply(points, function(i) {
    data.frame(from = i,
               to = c(vapply(on[[i]], `[[`, character(1), "to"), to_end[[i]]),
               transition = c(vapply(on[[i]], `[[`, character(1), "name"),
                              "max_patch_lifetime"),
               stringsAsFactors = FALSE)
  }))
  arrow_of <- split(seq_len(nrow(arrows)), arrows$from)[points]
  stepped <- is.list(census[[1L]]) && !is.data.frame(census[[1L]])
  horizon <- vapply(points, function(i) {
    d <- if (stepped) census[[i]]$runs[[1L]] else census[[i]]
    d$age[[nrow(d)]]
  }, numeric(1))

  ## One cohort's table on trajectory i, started at calendar time `tau`:
  ## the step its first band lands in, `s`, and per band (a stretch of age
  ## that falls within one step) the probability of leaving by each arrow,
  ## the survival at the band's start, and what it produces.
  patch_cohort <- function(i, tau) {
    s <- ceiling((tau - t0) / dt - 1e-9)
    A <- horizon[[i]]
    edges <- t0 + (s + seq(0, ceiling((A - (t0 + s * dt - tau)) / dt))) *
      dt - tau
    edges <- c(edges[edges < A], A)
    K <- length(edges) - 1L
    d <- census_at(census[[i]], tau, stepped)
    lv <- declared_trajectory_hazards(d, on[[i]], extra = edges,
                                      clock = function(a) pmax(tau + a, t0),
                                      name = i)
    band <- findInterval(utils::head(lv$age, -1L), edges[seq_len(K)])
    leave <- matrix(0, K + 1L, length(on[[i]]) + 1L)
    if (length(on[[i]]) > 0L) {
      leave[sort(unique(band)) + 1L, seq_along(on[[i]])] <-
        rowsum(lv$pi, band, reorder = TRUE)
    }
    leave[K + 1L, length(on[[i]]) + 1L] <- lv$S[[length(lv$S)]]
    made <- NULL
    if (length(production) > 0L) {
      made <- matrix(0, K + 1L, length(production))
      made[sort(unique(band)) + 1L, ] <- rowsum(vapply(production, function(col) {
        interval_trapezia(stats::approx(d$age, d[[col]], lv$age)$y, lv$S)
      }, numeric(length(lv$age) - 1L)), band, reorder = TRUE)
    }
    list(s = s, tau = tau, leave = leave, made = made,
         alive = lv$S[match(edges[seq_len(K)], lv$age)])
  }
  ## Every cohort shares one table where nothing reads calendar time and
  ## the census does not change with start date; cohorts started at a step's
  ## midpoint share one step pattern, and so one table.
  memo <- new.env()
  table_for <- function(i, tau) {
    if (stepped || any(timed[vapply(transitions, function(tr) {
      is.null(tr$from) || i %in% tr$from }, logical(1))])) {
      return(patch_cohort(i, tau))
    }
    key <- paste(i, format(((tau - t0) / dt) %% 1, digits = 15))
    if (is.null(memo[[key]])) memo[[key]] <- patch_cohort(i, tau)
    out <- memo[[key]]
    out$s <- ceiling((tau - t0) / dt - 1e-9)
    out$tau <- tau
    out
  }
  ## Leaving by arrow summed into the start points the arrows lead to.
  to_points <- function(i, leave) {
    out <- matrix(0, nrow(leave), n, dimnames = list(NULL, points))
    for (k in seq_along(arrow_of[[i]])) {
      j <- arrows$to[arrow_of[[i]][[k]]]
      out[, j] <- out[, j] + leave[, k]
    }
    out
  }

  E <- matrix(0, M, n, dimnames = list(NULL, points))
  share <- matrix(0, M + 1L, n, dimnames = list(NULL, points))
  flux <- matrix(0, M, nrow(arrows))
  made <- matrix(0, M, length(production),
                 dimnames = list(NULL, production))
  survival <- stats::setNames(vector("list", n), points)
  cohorts <- NULL
  branches <- list()
  ## Adds cohort `tb` of size `b` on trajectory i to everything it reaches:
  ## what it sends to the steps from `feed` on, its share at each step end,
  ## its flux and what it produces.
  push <- function(i, tb, b, feed) {
    K <- nrow(tb$leave) - 1L
    steps <- tb$s + seq(0L, K)
    fed <- steps >= feed & steps <= M
    if (any(fed)) {
      E[steps[fed], ] <<- E[steps[fed], , drop = FALSE] +
        b * to_points(i, tb$leave)[fed, , drop = FALSE]
    }
    use <- steps >= 1L & steps <= M
    if (any(use)) {
      flux[steps[use], arrow_of[[i]]] <<- flux[steps[use], arrow_of[[i]],
                                               drop = FALSE] +
        b * tb$leave[use, , drop = FALSE]
      if (length(production) > 0L) {
        made[steps[use], ] <<- made[steps[use], , drop = FALSE] +
          b * tb$made[use, , drop = FALSE]
      }
    }
    snap <- tb$s + seq_len(K) - 1L
    keep <- snap >= 0L & snap <= M
    share[snap[keep] + 1L, i] <<- share[snap[keep] + 1L, i] +
      b * tb$alive[keep]
    survival[[i]][[length(survival[[i]]) + 1L]] <<-
      list(s = tb$s, tau = tb$tau, b = b, alive = tb$alive)
    branches[[length(branches) + 1L]] <<- data.frame(
      start_date = tb$tau, arrows[arrow_of[[i]], ],
      probability = colSums(tb$leave),
      complete = tb$tau + horizon[[i]] <= until + 1e-9,
      stringsAsFactors = FALSE, row.names = NULL)
  }

  if (identical(initial, "stationary")) {
    ## The stationary landscape on the march's own grid, under the conditions
    ## at t0: cohorts that started before t0, each the stationary inflow over
    ## a step. Its P sums each trajectory's leaving over all bands.
    K_max <- max(ceiling(horizon / dt - 0.5))
    early <- t0 + (seq(-K_max, 0) - 0.5) * dt
    held <- lapply(stats::setNames(points, points), function(i) {
      table_for(i, early[[1L]] - ceiling(horizon[[i]] / dt) * dt)
    })
    P <- t(vapply(points, function(i) colSums(to_points(i, held[[i]]$leave)),
                  numeric(n)))
    mass <- vapply(held, function(tb) sum(tb$alive), numeric(1))
    start <- stats::setNames(graph_inflows(P, mass), points)
    for (tau in early) {
      for (i in points) {
        push(i, table_for(i, tau), start[[i]], 1L)
      }
      cohorts <- rbind(cohorts, c(start_date = tau, start))
    }
  } else {
    if (is.null(names(initial)) || !all(names(initial) %in% points) ||
        abs(sum(initial) - 1) > 1e-9 || any(initial < 0)) {
      stop("A march's `initial` is \"stationary\" or shares of the landscape ",
           "on named start points, summing to one", call. = FALSE)
    }
    start <- stats::setNames(numeric(n), points)
    start[names(initial)] <- initial
    for (i in points[start > 0]) {
      push(i, table_for(i, t0), start[[i]], 1L)
    }
    cohorts <- rbind(cohorts, c(start_date = t0, start))
  }
  ## The march: cohort m's size is what arrives in step m, from earlier
  ## cohorts and from itself.
  inflow <- matrix(0, M, n, dimnames = list(NULL, points))
  for (m in seq_len(M)) {
    tau <- t0 + (m - 0.5) * dt
    tables <- lapply(stats::setNames(points, points), table_for, tau = tau)
    L0 <- t(vapply(points, function(i) to_points(i, tables[[i]]$leave)[1L, ],
                   numeric(n)))
    b <- zero_negative_rounding_error(solve(diag(n) - t(L0), E[m, ]))
    b <- stats::setNames(b, points)
    for (i in points) {
      ## Its own first band arrives in step m and is already in `b`.
      push(i, tables[[i]], b[[i]], m + 1L)
    }
    inflow[m, ] <- b / dt
    cohorts <- rbind(cohorts, c(start_date = tau, b))
  }
  list(time = t0 + seq(0, M) * dt, inflow = inflow, share = share,
       flux = flux / dt, arrows = arrows,
       branches = do.call(rbind, branches),
       production = made / dt, patch_cohorts = cohorts, survival = survival,
       t0 = t0, time_step = dt)
}

##' Run a landscape as a declared graph marched forward in time
##'
##' Reached by \code{run(land, as = declared_graph(),
##' until = )}. Where the drivers of growth hold still, each start point's
##' trajectory is run once, and only the hazards are evaluated again for each
##' start date. Where they change (or \code{start_dates} is given), each start
##' point's trajectory is run from each of a set of start dates, and a
##' patch's trajectory is interpolated between the two either side of its
##' start date, at fixed age. The seed rain is prescribed.
##' @return A \code{plant_declared_march}.
##' @noRd
run_declared_march <- function(x, settings, until, threads = 1L) {
  started <- proc.time()[["elapsed"]]
  sc <- x$patches[[1L]]
  n_species <- length(sc$p$strategies)
  dispersal <- dispersal_per_species(x[["dispersal"]], n_species)
  if (is_closed_seed_rain(dispersal)) {
    stop("A declared graph is marched under a prescribed seed rain: give ",
         "offspring_dispersal(arrivals = \"prescribed\"). Under a closed rain ",
         "the rain is a driver the march itself makes, which is not built",
         call. = FALSE)
  }
  transitions <- scenario_transitions(sc)
  check_declared_graph(transitions, settings$start_points, n_species,
                       settings$end)
  releases <- lapply(settings$start_points, as.numeric)
  birth_rate <- prescribed_birth_rate(sc$p)
  recipe <- environment_recipe(sc$env)
  varying <- any(vapply(recipe$drivers[series_drivers(recipe)], function(d) {
    length(unique(d$y)) > 1L
  }, logical(1)))
  stepped <- varying || !is.null(settings$start_dates)
  runs <- 0L
  if (!stepped) {
    census <- lapply(releases, run_declared_trajectory, sc = sc,
                     dispersal = dispersal, birth_rate = birth_rate, threads = threads)
    runs <- length(census)
  } else {
    dates <- declared_march_start_dates(settings, until, sc)
    ## The patch runner runs from time zero on, so every run is made on a
    ## calendar moved on by `shift`, with the drivers' series moved with it.
    shift <- max(0, -min(dates))
    moved <- scenario_with_drivers_shifted(sc, shift, min(dates), max(dates) +
                                sc$p$max_patch_lifetime + settings$time_step)
    census <- lapply(releases, function(release) {
      list(start_dates = dates, runs = lapply(dates, function(tau) {
        d <- run_declared_trajectory(release, moved, dispersal, birth_rate,
                                     threads, start = tau + shift)
        d$time <- d$time - shift
        d
      }))
    })
    runs <- length(census) * length(dates)
  }
  offspring <- species_column("offspring", seq_len(n_species))
  m <- declared_march_solve(census, transitions, settings$end,
                            settings$time_step, until,
                            initial = settings$initial,
                            production = offspring)
  colnames(m$production) <- NULL
  structure(c(m, list(
    landscape = x, settings = settings, run_at_start_dates = stepped,
    census = census, birth_rate = birth_rate,
    offspring_production = m$production,
    dispersed_output = sweep(m$production, 2L, dispersal$dispersed, `*`),
    cost = list(elapsed = proc.time()[["elapsed"]] - started,
                trajectories = runs))),
    class = "plant_declared_march")
}

## The dates at which a stepped march runs each trajectory: as given, or
## evenly spaced, so that every start date the march needs, from a
## trajectory's length before time 0 to `until`, lies between two of them.
declared_march_start_dates <- function(settings, until, sc) {
  dates <- settings$start_dates
  lifetime <- sc$p$max_patch_lifetime
  first <- -lifetime - settings$time_step
  if (is.null(dates) || length(dates) == 1L) {
    by <- if (is.null(dates)) 10 else dates
    dates <- seq(floor(first / by) * by, ceiling(until / by) * by, by = by)
  }
  if (min(dates) > first || max(dates) < until) {
    stop("A march's `start_dates` must run from ", first, " (a trajectory's ",
         "length and a step before time 0) to ", until, call. = FALSE)
  }
  dates
}

## Scenario `sc` with its drivers' series moved on in time by `shift`, after
## checking that each series covers the calendar times a march reads, from
## `first` to `last`, and holds one value up to time 0, the conditions of the
## landscape the march starts from.
scenario_with_drivers_shifted <- function(sc, shift, first, last) {
  recipe <- environment_recipe(sc$env)
  for (name in series_drivers(recipe)) {
    d <- recipe$drivers[[name]]
    if (min(d$x) > first || max(d$x) < last) {
      stop("A march under changing drivers runs trajectories from ", first,
           " (a trajectory's length and a step before time 0) to ", last,
           " (a trajectory's length and a step after the last start date), ",
           "and driver \"", name,
           "\" is given from ", min(d$x), " to ", max(d$x), call. = FALSE)
    }
    before <- d$y[d$x <= 0]
    if (!any(d$x == 0) || any(before != before[[1L]])) {
      stop("A march starts from the landscape under the conditions at time ",
           "0, so driver \"", name, "\" must hold one value up to time 0, ",
           "with a point at 0", call. = FALSE)
    }
    recipe$drivers[[name]]$x <- d$x + shift
  }
  sc$env <- recipe
  sc
}

## The share of the landscape in each state class at each step end of a
## march: each cohort's survivors at that time, in the class of its
## trajectory at the age it has reached (the class of the recorded entry the
## age falls at or after, as for the stationary graph).
declared_march_class_shares <- function(res, classify) {
  rows <- list()
  for (i in names(res$survival)) {
    stepped <- !is.data.frame(res$census[[i]])
    labels <- NULL
    for (co in res$survival[[i]]) {
      if (length(co$alive) == 0L || co$b == 0) next
      d <- census_at(res$census[[i]], co$tau, stepped)
      if (is.null(labels) || stepped) labels <- state_class_labels(classify, d)
      k <- seq_along(co$alive) - 1L
      step <- co$s + k
      keep <- step >= 0L & step < length(res$time)
      age <- res$t0 + step[keep] * res$time_step - co$tau
      rows[[length(rows) + 1L]] <- data.frame(
        step = step[keep], class = labels[findInterval(age, d$age)],
        mass = co$b * co$alive[keep], stringsAsFactors = FALSE)
    }
  }
  rows <- do.call(rbind, rows)
  shares <- stats::aggregate(mass ~ step + class, rows, sum)
  data.frame(time = res$time[shares$step + 1L], class = shares$class,
             share = shares$mass, stringsAsFactors = FALSE)[
               order(shares$step, shares$class), ]
}

##' @export
##' @noRd
print.plant_declared_march <- function(x, ...) {
  cat(sprintf(paste0("<plant_declared_march> from t = %g to %g in steps of ",
                     "%g: %d trajectory run(s)%s, %.1f s\n"),
              x$time[[1L]], x$time[[length(x$time)]], x$time_step,
              x$cost$trajectories,
              if (x$run_at_start_dates) " at start dates" else "",
              x$cost$elapsed))
  print(cbind(time = x$time, x$share)[unique(round(seq(1, length(x$time),
                                                       length.out = 6))), ],
        digits = 4)
  invisible(x)
}

## The census of a cohort that started at `tau`: the one trajectory, or the
## runs at the start dates either side of `tau`, interpolated at fixed age.
census_at <- function(census, tau, stepped) {
  if (!stepped) {
    return(census)
  }
  dates <- census$start_dates
  g <- findInterval(tau, dates, all.inside = TRUE)
  w <- min(max((tau - dates[[g]]) / (dates[[g + 1L]] - dates[[g]]), 0), 1)
  lo <- census$runs[[g]]
  hi <- census$runs[[g + 1L]]
  if (nrow(lo) != nrow(hi) || max(abs(lo$age - hi$age)) > 1e-9) {
    stop("The runs at start dates ", dates[[g]], " and ", dates[[g + 1L]],
         " are recorded at different ages", call. = FALSE)
  }
  num <- vapply(lo, is.numeric, logical(1))
  out <- lo
  out[num] <- Map(function(x, y) (1 - w) * x + w * y, lo[num], hi[num])
  out$age <- lo$age
  out
}

## The transitions that can leave trajectory `i`.
transitions_from <- function(transitions, i) {
  Filter(function(tr) is.null(tr$from) || i %in% tr$from, transitions)
}

## One trajectory's hazards, survival and leaving: the part of a declared
## solve that a march through time repeats for every start date. The
## trajectory is solved on its recorded entries, its gates' crossings and any
## `extra` ages (a march's step ends), so that no interval holds a crossing.
## `clock` gives the calendar time at
## each age, which hazards that read time are evaluated at; NULL holds it at
## 0, the conditions of the stationary landscape.
declared_trajectory_hazards <- function(d, on, extra = numeric(0), clock = NULL,
                                        name = "") {
  if (nrow(d) < 2L) {
    stop("Trajectory \"", name, "\" has ", nrow(d), " recorded entry; it ",
         "needs two or more", call. = FALSE)
  }
  if (is.null(clock)) {
    clock <- function(a) rep(0, length(a))
  }
  d$time <- clock(d$age)
  a <- sort(unique(c(d$age, gate_crossings(d, on)$age,
                     extra[extra > 0 & extra <= d$age[[nrow(d)]]])))
  H <- matrix(vapply(on, transition_cumulative_hazard, numeric(length(a)),
                     census = d, at = a, clock = clock), length(a), length(on))
  leaving <- survival_and_leaving(H)
  colnames(leaving$pi) <- vapply(on, `[[`, character(1), "name")
  list(age = a, H = H, S = leaving$S, pi = leaving$pi, census = d)
}

## The crossings of every gate along trajectory census `d`, where a gated
## column crosses its threshold between two entries, placed by linear
## interpolation: the age, the gated column, the entry m before it and the
## fraction u of the way to m + 1, and the column's slope there. A fork's two
## branches share their crossings. NULL where no gate is crossed.
gate_crossings <- function(d, on) {
  out <- NULL
  for (tr in on) {
    gate <- tr$hazard$gate
    if (is.null(gate)) next
    x <- d[[gate$column]]
    if (is.null(x)) {
      stop("Transition \"", tr$name, "\" is gated on \"", gate$column,
           "\", which the census does not have", call. = FALSE)
    }
    a <- d$age
    open <- gate$open(x)
    m <- which(utils::head(open, -1L) != utils::tail(open, -1L))
    if (length(m) == 0L) next
    u <- (gate$threshold - x[m]) / (x[m + 1L] - x[m])
    out <- rbind(out, data.frame(
      age = a[m] + u * (a[m + 1L] - a[m]), column = gate$column, m = m, u = u,
      slope = (x[m + 1L] - x[m]) / (a[m + 1L] - a[m]),
      stringsAsFactors = FALSE))
  }
  if (is.null(out)) out else unique(out)
}

## A transition's cumulative hazard along trajectory `census`, at ages `at`
## (its entries and any crossings): exact for a hazard in age, gated or not,
## and for any other hazard on the state by the trapezium over the entries,
## interpolated linearly between them.
transition_cumulative_hazard <- function(tr, census, at = census$age,
                                         clock = NULL) {
  hazard <- tr$hazard
  gate <- hazard$gate
  ## A timed hazard in age is integrated with the calendar time `clock`
  ## gives at each age, interval by interval.
  timed <- function(h, lo, hi) {
    if (is.null(clock)) clock <- function(a) rep(0, length(a))
    gauss_age_hazard(h, lo, hi, clock)
  }
  if (is.null(gate)) {
    if (isTRUE(hazard$timed)) {
      return(c(0, cumsum(timed(hazard, utils::head(at, -1L),
                               utils::tail(at, -1L)))))
    }
    h <- if (hazard$kind %in% c("constant", "weibull", "age")) NULL else
      hazard_rate(hazard, census, tr$name)
    return(cumulative_hazard_at_ages(hazard, census, h, at))
  }
  base <- function(lo, hi) {
    if (!(hi > lo)) 0 else if (identical(gate$hazard$kind, "age"))
      integrate_age_hazard(gate$hazard, lo, hi) else
        diff(hazard_cumulative(gate$hazard, c(lo, hi)))
  }
  ## With every crossing among `at`, the gate is either open or shut over
  ## each interval of `at`, as it is at the interval's midpoint.
  x <- stats::approx(census$age, census[[gate$column]], midpoints(at))$y
  open <- gate$open(x)
  pieces <- if (isTRUE(gate$hazard$timed)) {
    timed(gate$hazard, utils::head(at, -1L), utils::tail(at, -1L)) * open
  } else {
    vapply(seq_along(open), function(m) {
      if (open[[m]]) base(at[[m]], at[[m + 1L]]) else 0
    }, numeric(1))
  }
  c(0, cumsum(pieces))
}

## For each start point and species, the mean seed released into it by the
## resets entering it: a released store (the trajectory's store at the
## middle of each interval of its grid) and the seed a reset brings in. NA
## where a species has no store column, or where nothing enters.
mean_release_into_start_points <- function(g, transitions, n_species) {
  points <- names(g$census)
  arrived <- matrix(0, length(points), n_species,
                    dimnames = list(points, NULL))
  by_name <- stats::setNames(transitions,
                             vapply(transitions, `[[`, character(1), "name"))
  stores <- species_column("store", seq_len(n_species))
  for (i in points) {
    d <- g$census[[i]]
    if (!all(stores %in% names(d))) return(arrived * NA)
    a <- g$grid[[i]]
    mid <- vapply(stores, function(s) {
      stats::approx(d$age, d[[s]], midpoints(a))$y
    }, numeric(length(a) - 1L))
    mid <- matrix(mid, length(a) - 1L, n_species)
    pi <- g$leaving[[i]]
    for (name in colnames(pi)) {
      tr <- by_name[[name]]
      brought <- check_outcome_offspring(tr$outcome, n_species, name)
      held <- if (identical(tr$store, "release")) colSums(pi[, name] * mid)
              else 0
      arrived[tr$to, ] <- arrived[tr$to, ] +
        g$J[[i]] * (held + sum(pi[, name]) * brought)
    }
    end <- g$arrows$to[g$arrows$from == i &
                         g$arrows$transition == "max_patch_lifetime"]
    S <- g$survival[[i]]
    arrived[end, ] <- arrived[end, ] +
      g$J[[i]] * S[[length(S)]] * as.numeric(d[nrow(d), stores])
  }
  out <- arrived / g$J
  out[g$J == 0, ] <- NA
  out
}

new_declared_graph <- function(g, releases) {
  n_species <- length(g$birth_rate)
  declared <- do.call(rbind, releases)
  colnames(declared) <- species_column("release", seq_len(n_species))
  released <- g$released
  colnames(released) <- species_column("released", seq_len(n_species))
  start_points <- data.frame(start_point = names(g$J), inflow = g$J,
                             share = g$share, residence = g$mass,
                             declared, released, row.names = NULL,
                             stringsAsFactors = FALSE)
  end <- g$arrows$transition == "max_patch_lifetime"
  structure(list(
    landscape = g$landscape, settings = g$settings,
    start_points = start_points, transitions = g$arrows, P = g$P,
    census = g$census, survival = g$survival, grid = g$grid,
    grid_survival = g$grid_survival, leaving = g$leaving,
    offspring_production = g$offspring_production,
    dispersed_output = g$dispersed_output, birth_rate = g$birth_rate,
    fixed_point = g$fixed_point,
    max_patch_lifetime_share = sum(g$arrows$flux[end]) / sum(g$J),
    cost = g$cost), class = "plant_declared_graph")
}

## The share of the landscape in each state class: each interval of a
## trajectory's grid takes the class of the recorded entry it starts after,
## and holds J_i times the trapezium of survival over it, so the classes'
## shares sum to the graph's.
declared_graph_class_shares <- function(res, classify) {
  rows <- do.call(rbind, lapply(names(res$census), function(i) {
    d <- res$census[[i]]
    a <- res$grid[[i]]
    labels <- state_class_labels(classify, d)
    entry <- findInterval(utils::head(a, -1L), d$age)
    data.frame(class = labels[entry],
               mass = res$start_points$inflow[res$start_points$start_point == i] *
                 interval_trapezia(a, res$grid_survival[[i]]),
               stringsAsFactors = FALSE)
  }))
  shares <- tapply(rows$mass, rows$class, sum)
  data.frame(class = names(shares), share = as.numeric(shares),
             stringsAsFactors = FALSE)
}

##' @export
##' @noRd
print.plant_declared_graph <- function(x, ...) {
  cat(sprintf(paste0("<plant_declared_graph> %d start point(s): %d ",
                     "trajectory run(s), %.1f s\n"),
              nrow(x$start_points), x$cost$trajectories, x$cost$elapsed))
  print(x$start_points, digits = 4, row.names = FALSE)
  cat("Share reaching max_patch_lifetime:",
      signif(x$max_patch_lifetime_share, 3), "\n")
  invisible(x)
}
