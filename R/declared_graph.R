## The declared trajectory graph: the stationary landscape solved on start
## points and transitions that the user names, as the trajectory-and-transition
## framework states it. Each start point is bare ground with a declared
## release of seed, and has one trajectory, run once by the patch engine. Each
## transition names the start point it leads to. Along trajectory i, with
## S_i(a) = exp(-sum_k H_ik(a)), the probability of leaving by transition k is
## the drop in survival split by each transition's share of the cumulative
## hazard, interval by interval; P_ij sums those that lead to j, the inflows
## solve J = t(P) J, and the share of patches on trajectory i is J_i int S_i.
##
## Nothing is discovered, merged or pruned. A release that varies continuously
## (a store released at a fire) is binned by declaring more than one start
## point, and the result reports, beside each declared release, the mean
## release the transitions entering it actually bring, so that the user can
## see what the bin costs. A fork is two transitions sharing an event with
## opposite gates (hazard_gated()); the crossing of a gate is placed between
## recorded entries by interpolation, so the fork's probability does not
## depend on where the schedule's entries fall.

##' Run a landscape as a declared trajectory graph
##'
##' Reached by \code{run(land, as = trajectory_graph(start_points = ))}.
##' Checked as the emergent graph is, by \code{check_graph_landscape()}.
##' @return A \code{plant_declared_graph}.
##' @noRd
run_declared_graph <- function(x, settings, threads = 1L) {
  started <- proc.time()[["elapsed"]]
  sc <- x$patches[[1L]]
  n_species <- length(sc$p$strategies)
  seed <- seed_per_species(x[["seed"]], n_species)
  transitions <- scenario_transitions(sc)
  releases <- check_declared(transitions, settings$start_points, n_species,
                             settings$end)
  run_count <- 0L
  solve_at <- function(rain) {
    census <- lapply(releases, declared_trajectory, sc = sc, seed = seed,
                     rain = rain, threads = threads)
    run_count <<- run_count + length(census)
    g <- declared_solve(census, transitions, settings$end)
    offspring <- species_column("offspring", seq_len(n_species))
    produced <- t(vapply(names(census), function(i) {
      survival_weighted(g$survival[[i]], as.matrix(census[[i]][offspring]))
    }, numeric(n_species)))
    g$produced <- matrix(produced, length(census), n_species)
    g$offspring_production <- as.numeric(g$J %*% g$produced)
    g$dispersed_output <- g$offspring_production * seed$dispersed
    g$rain <- rain
    g$census <- census
    g
  }
  if (isTRUE(seed$closed)) {
    ## The dispersed seed rain at its fixed point, by iteration on its log,
    ## each step at most tenfold; the declared releases do not move. A
    ## species that disperses nothing, or has died out, has a rain of 0.
    rain <- prescribed_rain(sc$p)
    table <- NULL
    settled <- function(out, rain) {
      all(ifelse(out == 0 & rain == 0, TRUE,
                 abs(out - rain) <= settings$tolerance * pmax(out, rain)))
    }
    for (it in seq_len(100L)) {
      g <- solve_at(rain)
      out <- g$dispersed_output
      table <- rbind(table, c(iteration = it, rain = rain, output = out))
      if (settled(out, rain)) break
      rain <- ifelse(out == 0, 0, ifelse(rain == 0, out,
                     rain * pmin(pmax(out / rain, 0.1), 10)))
    }
    converged <- settled(out, rain)
    if (!converged) {
      warning("The declared graph's seed rain did not settle in 100 steps; ",
              "the result is at the last", call. = FALSE)
    }
    g$fixed_point <- list(table = table, converged = converged)
  } else {
    g <- solve_at(prescribed_rain(sc$p))
    g$fixed_point <- list(table = NULL, converged = NA)
  }
  g$released <- declared_released(g, transitions, n_species)
  g$landscape <- x
  g$settings <- settings
  g$cost <- list(elapsed = proc.time()[["elapsed"]] - started,
                 trajectories = run_count)
  new_declared_graph(g, releases)
}

## The declared start points' releases, after checking that every transition
## leads to one of them, from those it names, and that `end` names only them.
check_declared <- function(transitions, start_points, n_species, end = NULL) {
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
           "ground (an outcome other than reset(), or store = \"keep\"), ",
           "and a declared start point is bare ground", call. = FALSE)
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
  lapply(start_points, as.numeric)
}

## One trajectory from bare ground releasing `release`, run to its end under
## seed rain `rain`: its census at the entries of its schedule.
declared_trajectory <- function(release, sc, seed, rain, threads = 1L) {
  n <- length(release)
  pe <- patch_engine(sc, seed, name = "declared graph", threads = threads)
  if (any(release > 0)) {
    ## As the emergent graph does: the trajectory stops where the release
    ## ramps down, and those stops are not recorded entries.
    pe$engine$stops <- sort(unique(c(pe$engine$stops,
                                     pe$engine$release_ramp_ends(0))))
  }
  patches_start(list(pe), list(start_point(0, store = rep(0, n),
                                           release = release)), rain, 1L)
  patches_advance(list(pe), pe$engine$horizon, 1L)
  census <- patch_census(pe)
  census <- census[!(census$time %in% pe$engine$stops), , drop = FALSE]
  rownames(census) <- NULL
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
declared_solve <- function(census, transitions, end = NULL) {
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
    if (nrow(d) < 2L) {
      stop("Trajectory \"", i, "\" has ", nrow(d), " recorded entry; it ",
           "needs two or more", call. = FALSE)
    }
    on <- Filter(function(tr) is.null(tr$from) || i %in% tr$from, transitions)
    a <- sort(unique(c(d$age, unlist(lapply(on, gate_crossings, census = d)))))
    H <- matrix(vapply(on, declared_cumulative, numeric(length(a)),
                       census = d, at = a), length(a), length(on))
    S <- exp(-rowSums(H))
    dH <- matrix(diff(H), length(a) - 1L, length(on))
    total <- rowSums(dH)
    pi <- -diff(S) * dH / ifelse(total > 0, total, 1)
    colnames(pi) <- vapply(on, `[[`, character(1), "name")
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

## The ages along trajectory `census` at which transition `tr`'s gate opens
## or closes: where its column crosses the threshold between two entries,
## by linear interpolation. None for a transition without a gate.
gate_crossings <- function(tr, census) {
  gate <- tr$hazard$gate
  if (is.null(gate)) {
    return(numeric(0))
  }
  x <- census[[gate$column]]
  if (is.null(x)) {
    stop("Transition \"", tr$name, "\" is gated on \"", gate$column,
         "\", which the census does not have", call. = FALSE)
  }
  a <- census$age
  open <- gate$open(x)
  m <- which(utils::head(open, -1L) != utils::tail(open, -1L))
  a[m] + (gate$threshold - x[m]) / (x[m + 1L] - x[m]) * (a[m + 1L] - a[m])
}

## A transition's cumulative hazard along trajectory `census`, at ages `at`
## (its entries and any crossings): exact for a hazard in age, gated or not,
## and for any other hazard on the state by the trapezium over the entries,
## interpolated linearly between them.
declared_cumulative <- function(tr, census, at = census$age) {
  hazard <- tr$hazard
  gate <- hazard$gate
  if (is.null(gate)) {
    return(switch(hazard$kind,
      constant = , weibull = hazard_cumulative(hazard, at),
      age = cumulative_by_interval(hazard, at),
      stats::approx(census$age, cumulative_trapezium(
        census$age, hazard_rate(hazard, census, tr$name)), at)$y))
  }
  base <- function(lo, hi) {
    if (!(hi > lo)) 0 else if (identical(gate$hazard$kind, "age"))
      integrate_age_hazard(gate$hazard, lo, hi) else
        diff(hazard_cumulative(gate$hazard, c(lo, hi)))
  }
  ## With every crossing among `at`, the gate is either open or shut over
  ## each interval of `at`, as it is at the interval's midpoint.
  x <- stats::approx(census$age, census[[gate$column]],
                     (utils::head(at, -1L) + utils::tail(at, -1L)) / 2)$y
  open <- gate$open(x)
  pieces <- vapply(seq_along(open), function(m) {
    if (open[[m]]) base(at[[m]], at[[m + 1L]]) else 0
  }, numeric(1))
  c(0, cumsum(pieces))
}

## For each start point and species, the mean seed released into it by the
## resets entering it: a released store (the trajectory's store at the
## middle of each interval of its grid) and the seed a reset brings in. NA
## where a species has no store column, or where nothing enters.
declared_released <- function(g, transitions, n_species) {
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
      stats::approx(d$age, d[[s]], (utils::head(a, -1L) + utils::tail(a, -1L)) / 2)$y
    }, numeric(length(a) - 1L))
    mid <- matrix(mid, length(a) - 1L, n_species)
    pi <- g$leaving[[i]]
    for (name in colnames(pi)) {
      tr <- by_name[[name]]
      brought <- outcome_seed(tr$outcome, n_species, name)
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
  n_species <- length(g$rain)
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
    dispersed_output = g$dispersed_output, seed_rain = g$rain,
    fixed_point = g$fixed_point,
    max_patch_lifetime_share = sum(g$arrows$flux[end]) / sum(g$J),
    cost = g$cost), class = "plant_declared_graph")
}

## The share of the landscape in each state class: each interval of a
## trajectory's grid takes the class of the recorded entry it starts after,
## and holds J_i times the trapezium of survival over it, so the classes'
## shares sum to the graph's.
declared_class_shares <- function(res, classify) {
  rows <- do.call(rbind, lapply(names(res$census), function(i) {
    d <- res$census[[i]]
    a <- res$grid[[i]]
    labels <- class_labels(classify, d)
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
  cat("A declared trajectory graph:", nrow(x$start_points), "start points,",
      x$cost$trajectories, "trajectories run in",
      round(x$cost$elapsed, 1), "s\n")
  print(x$start_points, digits = 4, row.names = FALSE)
  cat("Share reaching max_patch_lifetime:",
      signif(x$max_patch_lifetime_share, 3), "\n")
  invisible(x)
}
