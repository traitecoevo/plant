## The trajectory graph: the stationary landscape of many patches, solved on
## start points and the trajectories that leave them.
##
## Each start point i has one trajectory, run once by the landscape patch runner
## from that start point to max_patch_lifetime under the landscape's seed rain,
## its patch census recorded at every schedule entry. Each transition's hazard
## h_ik(a) is evaluated along that census. With S_i(a) = exp(-sum_k int_0^a
## h_ik), the stationary density of patches on the trajectory is J_i S_i(a): the
## age-structured transport equation of patch-age models, applied to each
## trajectory. The inflows solve J_j = sum_i J_i P_ij, where P_ij is the
## probability that a patch on trajectory i leaves it for start point j,
## normalised so that the shares of patches, J_i int S_i, sum to one. This is a
## multi-type renewal process, and its mathematics is standard.
##
## The probabilities are taken interval by interval between recorded entries: a
## patch leaves in an interval with the probability by which survival drops over
## it, split between the transitions by their shares of the cumulative hazard
## there, so that a row of P sums to one by construction. What survives to
## max_patch_lifetime is reset there, as the transition "max_patch_lifetime".
## Seed output is scored from the census: the landscape produces sum_i J_i int
## S_i dC_i per unit area per year, with C_i the seed a stand on trajectory i
## has produced since its start point.
##
## Four rules keep the set of start points finite. A reset that brings no seed
## in, along a trajectory that holds no store or by a transition that loses it,
## leads to bare ground whatever came before, so it is one arrow to the root,
## pooled over every age. Any other transition, and any other reset, occurs at a
## few weighted ages: its probability along the trajectory is cut into
## `n_fork_ages` consecutive stretches of equal probability, and each stretch
## occurs at the two recorded entries that bound it, its probability shared
## between them so that its mean fork age is kept. The start point an outcome
## makes there joins an existing trajectory where its state lies within
## `merge_tolerance` of a recorded entry: at the trajectory's start (merging
## with its start point), or partway along, where it is a start point lying on
## that trajectory, which needs no run of its own and follows it to its end.
## Otherwise it is run as a new trajectory, unless it would lie deeper than
## `max_depth` or weigh less than `prune`, when it joins the nearest entry
## whatever the distance: a forced merge, whose share of the patches the result
## reports.
##
## Nothing here names a model.

## The width of a seed rain's step in the graph's fixed point is decided in
## log seed rain, and a step longer than this is cut to plain iteration.
graph_max_log_step <- log(10)

##' Run a landscape as a trajectory graph
##'
##' Reached by \code{run(land, as = "graph")} or \code{run(land, as =
##' trajectory_graph(...))}. Every patch must run the same scenario; its
##' transitions are independent between patches; seed is spread evenly over
##' the landscape or held in the patch. Under a closed seed rain, which
##' \code{run()} gives a landscape that has none, the seed rain is found by an
##' outer fixed point that starts from each species' birth rate, to
##' \code{settings$tolerance} in each species' ratio of dispersed output to
##' seed rain; under \code{offspring_dispersal(arrivals = "prescribed")} the
##' seed rain is the birth rates, prescribed. The structure of the
##' graph (which start points, which arrows, which recorded entries they occur
##' at) is chosen afresh at each step of the fixed point until the seed rain
##' changes by less than the square root of the tolerance, and held from there
##' on, so that the iteration converges on a graph that does not change under
##' it.
##' @return A \code{plant_trajectory_graph}.
##' @noRd
run_trajectory_graph <- function(x, settings, until = NULL, from = NULL,
                                 record = character(0),
                                 refine_schedule = FALSE,
                                 method = "deterministic", threads = 1L) {
  started <- proc.time()[["elapsed"]]
  check_graph_landscape(x, settings, until, from, record, refine_schedule,
                        method)
  if (is_declared_graph(settings)) {
    if (length(record) > 0L) {
      stop("A declared graph keeps each trajectory's census, not its ",
           "steps: it takes no `record`", call. = FALSE)
    }
    if (!is.null(until)) {
      return(run_declared_march(x, settings, until, threads))
    }
    return(run_declared_graph(x, settings, threads))
  }
  sc <- x$patches[[1L]]
  dispersal <- x[["dispersal"]]
  prescribed <- prescribed_birth_rate(sc$p)
  if (!is_closed_seed_rain(dispersal)) {
    solve_graph <- function(structure, starts) {
      graph_solve(sc, dispersal, settings, prescribed, structure, threads,
                  starts, record)
    }
    g <- iterate_stores_to_fixed_point(solve_graph, solve_graph(NULL, NULL),
                                       settings$tolerance)
    fixed_point <- list(
      table = seed_rain_fixed_point_rows(
        1L, prescribed, g, rep(NA_real_, length(prescribed))),
      converged = NA, arrivals = "prescribed")
    cost <- g$counts
  } else {
    fp <- solve_seed_rain_fixed_point(sc, dispersal, settings, prescribed,
                                      threads, record)
    g <- fp$graph
    fixed_point <- list(table = fp$table, converged = fp$converged,
                        arrivals = "closed")
    cost <- fp$counts
  }
  cost <- list(elapsed = proc.time()[["elapsed"]] - started,
               trajectories = cost[["trajectories"]],
               restarts = cost[["restarts"]])
  new_trajectory_graph(x, settings, g, fixed_point, cost, record = record)
}

## What the graph takes, checked as the landscape's other solvers check it,
## and what it refuses, each by name.
check_graph_landscape <- function(x, settings, until, from, record,
                                  refine_schedule, method) {
  check_landscape_model(x, method)
  ## A declared graph is marched forward in calendar time to `until`; the
  ## emergent graph solves only the stationary landscape.
  marching <- is_declared_graph(settings) && !is.null(until)
  if (!is.null(until) && !marching) {
    stop("The emergent graph solves the stationary landscape, which has no ",
         "time to stop at: it cannot take `until`. A declared graph ",
         "(declared_graph()) is marched to it",
         call. = FALSE)
  }
  if (!is.null(from)) {
    stop("The graph solves the stationary landscape, which has no state to ",
         "continue from: it cannot take `from` (continuation)", call. = FALSE)
  }
  if (isTRUE(refine_schedule)) {
    stop("The graph runs each trajectory on its scenario's schedule; ",
         "refine_schedule = TRUE is not built for it", call. = FALSE)
  }
  if (length(setdiff(record, "steps")) > 0L) {
    stop("The graph keeps every step of every trajectory; `record` takes ",
         "\"steps\" or nothing", call. = FALSE)
  }
  if (nrow(x$flows) > 0L) {
    kinds <- unique(x$flows$type)
    named <- c(offspring = paste0(
                 "offspring flows: its seed is spread evenly over the ",
                 "landscape or held in the patch"))
    says <- ifelse(kinds %in% names(named), named[kinds],
                   paste0("\"", kinds, "\" flows: its patches are not ",
                          "linked"))
    stop("The graph refuses ", paste(says, collapse = "; and "),
         call. = FALSE)
  }
  same <- vapply(x$patches, identical, logical(1), x$patches[[1L]])
  if (!all(same)) {
    stop("The graph needs every patch to run the same scenario, and patches ",
         paste(names(x$patches)[!same], collapse = ", "), " run another ",
         "than patch ", names(x$patches)[[1L]], call. = FALSE)
  }
  sc <- x$patches[[1L]]
  if (!identical(sc$p$fitness_weighting, "none")) {
    stop("The graph carries disturbance by its transitions, so the ",
         "scenario's fitness weighting must be \"none\", and it is \"",
         sc$p$fitness_weighting, "\": set p$fitness_weighting <- \"none\"",
         call. = FALSE)
  }
  fixed <- if (is.null(sc$events)) numeric(0) else
    strip_transitions(sc$events)$time
  if (length(fixed) > 0L) {
    stop("The graph solves a stationary landscape, and the scenario has ",
         "events at fixed times (t = ", paste(format(fixed), collapse = ", "),
         "): give them as transitions with a hazard", call. = FALSE)
  }
  recipe <- environment_recipe(sc$env)
  drivers <- recipe$drivers[series_drivers(recipe)]
  varying <- Filter(function(d) length(unique(d$y)) > 1L, drivers)
  if (!is_declared_graph(settings)) {
    timed <- Filter(function(tr) isTRUE(tr$hazard$timed) ||
                      isTRUE(tr$hazard$gate$hazard$timed),
                    scenario_transitions(sc))
    if (length(timed) > 0L) {
      stop("The emergent graph solves a stationary landscape, and transition ",
           "\"", timed[[1L]]$name, "\" has a hazard in calendar time: run a ",
           "declared graph, which holds the clock at time 0 or marches with ",
           "`until`", call. = FALSE)
    }
  }
  if (length(varying) > 0L && !marching) {
    says <- vapply(names(varying), function(name) {
      d <- varying[[name]]
      sprintf("\"%s\" runs from %s to %s over t = %s to %s", name,
              format(min(d$y)), format(max(d$y)), format(min(d$x)),
              format(max(d$x)))
    }, character(1))
    stop("The graph solves a stationary landscape, and starts each ",
         "trajectory at the calendar time its parent reached, so the ",
         "environment's drivers must be constant in time; ",
         paste(says, collapse = ", and "), ". Set each as a constant, or run ",
         "the landscape as finite patches", call. = FALSE)
  }
  invisible(TRUE)
}

## ---- the graph at one seed rain --------------------------------------------------

##' Solve the graph at one seed rain
##'
##' @param sc The scenario every patch runs.
##' @param dispersal The landscape's offspring_dispersal().
##' @param settings \code{trajectory_graph()}'s settings.
##' @param rain The dispersed seed rain, per species.
##' @param structure A graph's structure, from an earlier solve: the start
##'   points (each made from its parent at a recorded entry) and the arrows
##'   between them, held while the trajectories are run again. NULL chooses
##'   them afresh.
##' @param threads The threads that rate one trajectory's cohorts.
##' @param starts With \code{structure}, each start point's store and release
##'   (\code{store}, \code{release}: a row per start point), NA where the
##'   structure's own stands; NULL for the structure's.
##' @param record With \code{"steps"}, each trajectory's runner keeps a copy of
##'   its patch at every step, for the result's recorded steps.
##' @param residents The species whose tallest plant is the patch's, where the
##'   hazards read it; \code{NULL} for every species.
##' @return A list: \code{nodes} (one per start point, with its patch runner,
##'   census and hazards), \code{arrows}, \code{P}, \code{J}, \code{mass}
##'   (the time a patch spends on each trajectory), \code{produced} and
##'   \code{dispersed} (each trajectory's seed output, per species, weighted
##'   by survival), \code{offspring_production}, \code{dispersed_output},
##'   \code{birth_rate}, \code{structure} and \code{counts}.
##' @noRd
graph_solve <- function(sc, dispersal, settings, birth_rate, structure = NULL,
                        threads = 1L, starts = NULL, record = character(0),
                        residents = NULL) {
  transitions <- scenario_transitions(sc)
  n_species <- length(sc$p$strategies)
  per_species <- dispersal_per_species(dispersal, n_species)
  kept <- any(per_species$dispersed < 1)
  ## Seed a reset brings in is released into the start point it makes, as a
  ## store is, so a start point receives a release where either occurs.
  brings <- any(vapply(transitions, function(tr) {
    any(check_outcome_offspring(tr$outcome, n_species, tr$name) > 0)
  }, logical(1)))
  releasing <- kept || brings
  counts <- c(trajectories = 0L, restarts = 0L)
  ## Where an outcome other than a reset can fork a trajectory at a recorded
  ## entry, each entry has an introduction just before it, so that the first
  ## cohort of the start point made there stands for seed arriving after the
  ## outcome alone: a cohort's lifetime output can jump at the outcome (the
  ## first arrivals in a stand all but cleared do far better than the seeds
  ## before them, which it killed), and the trapezium over birth dates would
  ## otherwise spread the jump over the gap since the cohort before.
  forks <- any(vapply(transitions, function(tr) {
    !identical(tr$outcome$type, "reset")
  }, logical(1)))
  ages <- sort(unique(unlist(validate(sc$p)$node_schedule_times)))
  before <- if (forks) ages[ages > 2 * patch_ramp_width] - patch_ramp_width else
    numeric(0)
  ## The trajectories begun at `starts`, together: each stopped at the first
  ## entry after its start point, where an outcome other than a reset has
  ## been applied, which is what the merging distance reads.
  start_runners <- function(starts) {
    lprs <- lapply(starts, function(start) {
      lpr <- landscape_patch_runner(sc, dispersal,
                                    stops = start$time + before,
                                    name = "trajectory graph",
                                    keep_states = TRUE,
                                    keep_steps = "steps" %in% record,
                                    threads = threads)
      if (releasing) {
        ## Every trajectory stops where a release ramps down, so that its
        ## recorded entries do not depend on the release it receives.
        lpr$cpp$stops <- sort(unique(c(
          lpr$cpp$stops, lpr$cpp$release_ramp_ends(start$time))))
      }
      lpr
    })
    start_trajectories(lprs, starts, birth_rate)
    counts[["restarts"]] <<- counts[["restarts"]] + length(lprs)
    second <- vapply(lprs, function(lpr) {
      entries <- lpr$cpp$entries
      if (length(entries) >= 2L) entries[[2L]] else NA_real_
    }, numeric(1))
    on <- !is.na(second)
    if (any(on)) {
      patches_advance(lprs[on], second[on])
    }
    lprs
  }
  ## Trajectories as the graph reads them, run to their ends together: each
  ## one's census at its schedule's entries, leaving out the introductions
  ## just before them, with `rows` the runner's recorded steps those entries
  ## are.
  finish <- function(nodes) {
    lprs <- lapply(nodes, `[[`, "lpr")
    patches_advance(lprs, vapply(lprs, function(lpr) lpr$cpp$horizon,
                                numeric(1)))
    counts[["trajectories"]] <<- counts[["trajectories"]] + length(nodes)
    lapply(nodes, function(node) {
      census <- patch_census(node$lpr)
      if (!is.null(residents)) {
        census$height_max <- do.call(pmax, unname(
          census[species_column("height_max", residents)]))
      }
      node$rows <- which(!(census$time %in% node$lpr$cpp$stops))
      node$census <- census[node$rows, , drop = FALSE]
      rownames(node$census) <- NULL
      node$hazards <- trajectory_hazards(node$census, transitions)
      node
    })
  }
  root <- start_point(0, store = rep(0, n_species),
                      release = rep(0, n_species))

  if (is.null(structure)) {
    built <- graph_build(start_runners, finish, root, transitions, settings,
                         kept)
  } else {
    built <- graph_rebuild(start_runners, finish, root, transitions, structure,
                           starts)
  }
  nodes <- built$nodes
  arrows <- built$arrows
  n <- length(nodes)

  ## Each arrow's probability, from the hazards along its trajectory.
  arrows$probability <- vapply(seq_len(nrow(arrows)), function(r) {
    hz <- nodes[[arrows$from[[r]]]]$hazards
    if (arrows$k[[r]] == 0L) {
      return(hz$S[[length(hz$S)]])
    }
    arrows$share[[r]] * sum(hz$pi[arrows$rows[[r]], arrows$k[[r]]])
  }, numeric(1))
  P <- matrix(0, n, n, dimnames = list(seq_len(n), seq_len(n)))
  for (r in seq_len(nrow(arrows))) {
    P[arrows$from[[r]], arrows$to[[r]]] <-
      P[arrows$from[[r]], arrows$to[[r]]] + arrows$probability[[r]]
  }
  mass <- vapply(nodes, function(nd) {
    utils::tail(cumulative_trapezium(nd$census$age, nd$hazards$S), 1L)
  }, numeric(1))
  J <- graph_inflows(P, mass)

  offspring <- species_column("offspring", seq_len(n_species))
  produced <- t(vapply(nodes, function(nd) {
    survival_weighted_gain(nd$hazards$S, as.matrix(nd$census[offspring]))
  }, numeric(n_species)))
  produced <- matrix(produced, n, n_species)
  dispersed <- sweep(produced, 2L, per_species$dispersed, `*`)

  ## What each arrow's transition does to the store, and the seed it brings
  ## in, per species.
  releases <- vapply(arrows$k, function(k) {
    if (k == 0L) "release" else transitions[[k]]$store
  }, character(1))
  arrow_seed <- matrix(unlist(lapply(arrows$k, function(k) {
    if (k == 0L) rep(0, n_species) else
      check_outcome_offspring(transitions[[k]]$outcome, n_species,
                              transitions[[k]]$name)
  })), nrow(arrows), n_species, byrow = TRUE)
  g <- list(nodes = nodes, arrows = arrows, P = P, J = J, mass = mass,
            produced = produced, dispersed = dispersed,
            offspring_production = as.numeric(J %*% produced),
            dispersed_output = as.numeric(J %*% dispersed),
            birth_rate = birth_rate, kept = kept, releasing = releasing,
            dispersed_share = per_species$dispersed,
            store_lifetime = per_species$store_lifetime,
            release_period = per_species$release_period, releases = releases,
            arrow_seed = arrow_seed,
            structure = graph_structure(nodes, arrows, built$merge),
            counts = counts, store_change = 0)
  if (releasing) {
    g$store_rule <- stores_implied_by_inflow(g)
    g$store_change <- store_relative_gap(g$structure$starts, g$store_rule)
  }
  g
}

## The gain in each column of `C`, cumulative along a trajectory, with each
## interval weighted by the survival at its midpoint.
survival_weighted_gain <- function(S, C) {
  apply(C, 2L, function(c) sum(interval_trapezia(c, S)))
}

midpoints <- function(x) {
  (utils::head(x, -1L) + utils::tail(x, -1L)) / 2
}

## The graph built breadth first from the root. Each start point that has a
## trajectory of its own is run; each start point that lies on another's
## trajectory reads that trajectory from where it joins. Along each, the
## hazards are evaluated and each transition occurs: to the root where that
## is exact, else at the recorded entries that bound its fork stretches,
## each leading to the start point its outcome makes there. That start point
## joins an existing trajectory at the recorded entry nearest its state
## (its start, or partway along) where that lies within merge_tolerance; is
## run as a new trajectory where it does not and is allowed one; and joins
## the nearest otherwise, which is a forced merge.
graph_build <- function(start_runners, finish, root, transitions, settings,
                        kept) {
  nodes <- list(graph_node(parent = NA_integer_, k = NA_integer_,
                           source = NA_integer_, source_row = NA_integer_,
                           on = 1L, entry = 1L, transition = NA_character_,
                           fork_age = NA_real_, depth = 0L, weight = 1,
                           start = root,
                           lpr = start_runners(list(root))[[1L]]))
  arrows <- list()
  merge <- NULL
  points <- NULL     # recorded entries of the trajectories run, to join
  joined <- list()   # "trajectory:row" -> the start point lying there
  probes <- list()   # "trajectory:row:transition" -> where it leads
  i <- 1L
  while (i <= length(nodes)) {
    node <- nodes[[i]]
    own <- node$on == i
    if (own) {
      if (is.null(node$census)) {
        ## Every trajectory made and not yet run is run now, together.
        later <- seq.int(i, length(nodes))
        pending <- later[vapply(later, function(j) {
          nodes[[j]]$on == j && is.null(nodes[[j]]$census)
        }, logical(1))]
        nodes[pending] <- finish(nodes[pending])
        node <- nodes[[i]]
      }
      if (i == 1L) {
        merge <- graph_merge_scales(node$lpr, node$census, settings$merge_on)
        node$descriptor <- merge_descriptor(node$lpr, root, merge)
      }
      points <- graph_points_add(points, graph_points(node, i, merge))
    } else {
      node <- graph_join_census(node, nodes[[node$on]], transitions)
    }
    nodes[[i]] <- node
    census <- node$census
    hz <- node$hazards
    host <- nodes[[node$on]]
    held <- any(as.matrix(census[species_column("store", seq_along(root$store))]) > 0)

    ## The transitions that occur along it, in order: each a list of the
    ## transition `k`, its name, outcome and store, the intervals `rows` it
    ## carries, its `share` of them, the recorded entry `step` it occurs at
    ## and its probability. A transition that leads to bare ground whatever
    ## the age occurs to the root, at no entry.
    occurrences <- list()
    occur <- function(k, tr, rows, share, step, probability) {
      occurrences[[length(occurrences) + 1L]] <<- list(
        k = k, name = tr$name, outcome = tr$outcome,
        store = tr$store, rows = rows, share = share,
        step = step, probability = probability,
        to_root = is_reset_to_bare_ground(tr, held, length(root$store)))
    }
    for (k in seq_along(transitions)) {
      tr <- transitions[[k]]
      pik <- hz$pi[, k]
      if (!(sum(pik) > 0)) {
        next
      }
      if (is_reset_to_bare_ground(tr, held, length(root$store))) {
        occur(k, tr, seq_along(pik), 1, NA_integer_, sum(pik))
        next
      }
      for (g in fork_groups(pik, settings$n_fork_ages, census$age)) {
        for (e in seq_along(g$steps)) {
          occur(k, tr, g$rows, g$shares[[e]], g$steps[[e]],
                g$mass * g$shares[[e]])
        }
      }
    }
    end <- hz$S[[length(hz$S)]]
    if (end > 0) {
      occur(0L, list(name = "max_patch_lifetime", outcome = patch_reset(),
                     store = "release"),
            integer(0), 1, nrow(census), end)
    }

    ## The start points those not yet probed make, begun together.
    key <- function(o) paste(node$on, node$entry + o$step - 1L, o$k, sep = ":")
    fresh <- Filter(function(o) !o$to_root, occurrences)
    fresh <- fresh[!duplicated(vapply(fresh, key, character(1)))]
    fresh <- Filter(function(o) is.null(probes[[key(o)]]), fresh)
    starts <- lapply(fresh, function(o) {
      start_point_after_transition(host$lpr, o$outcome, o$store,
                                   step = host$rows[[node$entry + o$step - 1L]],
                                   transition = o$name)
    })
    children <- if (length(fresh) > 0L) {
      start_runners(starts)
    }
    made <- stats::setNames(Map(function(start, lpr) {
      list(start = start, lpr = lpr)
    }, starts, children), vapply(fresh, key, character(1)))

    ## Where a start point made at recorded entry `row` of trajectory `on`
    ## leads: a start point within tolerance, a new trajectory, or the
    ## nearest (a forced merge), and how far that lies from its state.
    place <- function(o, row, weight) {
      at_key <- key(o)
      if (!is.null(probes[[at_key]])) {
        return(probes[[at_key]])
      }
      start <- made[[at_key]]$start
      child <- made[[at_key]]$lpr
      d <- merge_descriptor(child, start, merge)
      real <- which(vapply(nodes, function(nd) nd$on, integer(1)) ==
                      seq_along(nodes))
      ## How far it lies from each start point that has a trajectory.
      at_start <- graph_distances(
        do.call(rbind, lapply(nodes[real], `[[`, "descriptor")), d,
        merge$scale, merge$release_floor)
      best <- list(on = real[[which.min(at_start)]], row = 1L,
                   distance = min(at_start))
      if (all(start$release == 0) &&
          !(kept && identical(o$store, "release")) &&
          !is.null(points)) {
        along <- graph_distances(points$values, d, merge$scale,
                                 merge$release_floor)
        if (min(along) < best$distance) {
          b <- which.min(along)
          best <- list(on = points$on[[b]], row = points$row[[b]],
                       distance = along[[b]])
        }
      }
      if (!(best$distance <= settings$merge_tolerance) &&
          node$depth < settings$max_depth && weight >= settings$prune) {
        to <- length(nodes) + 1L
        nodes[[to]] <<- graph_node(
          parent = i, k = o$k, source = node$on, source_row = row, on = to,
          entry = 1L, transition = o$name,
          fork_age = host$census$age[[row]], depth = node$depth + 1L,
          weight = weight, start = start, lpr = child, descriptor = d)
        out <- list(to = to, distance = 0)
      } else if (best$row == 1L) {
        child$cpp$discard()
        out <- list(to = best$on, distance = best$distance)
      } else {
        child$cpp$discard()
        at <- paste(best$on, best$row, sep = ":")
        if (is.null(joined[[at]])) {
          on <- nodes[[best$on]]
          to <- length(nodes) + 1L
          nodes[[to]] <<- graph_node(
            parent = i, k = o$k, source = best$on, source_row = best$row,
            on = best$on, entry = best$row, transition = o$name,
            fork_age = host$census$age[[row]], depth = on$depth,
            weight = weight,
            start = start_point(on$census$time[[best$row]],
                                store = graph_store_at(on, best$row),
                                release = rep(0, length(root$store)),
                                transition = o$name))
          joined[[at]] <<- to
        }
        out <- list(to = joined[[at]], distance = best$distance)
      }
      probes[[at_key]] <<- out
      out
    }
    for (o in occurrences) {
      if (o$to_root) {
        arrows[[length(arrows) + 1L]] <- list(
          from = i, to = 1L, transition = o$name, fork_age = NA_real_,
          k = o$k, step = NA_integer_, rows = o$rows, share = 1, distance = 0)
        next
      }
      row <- node$entry + o$step - 1L
      went <- place(o, row, node$weight * o$probability)
      arrows[[length(arrows) + 1L]] <- list(
        from = i, to = went$to, transition = o$name,
        fork_age = census$age[[o$step]], k = o$k, step = o$step,
        rows = o$rows, share = o$share, distance = went$distance)
    }
    i <- i + 1L
  }
  list(nodes = nodes, arrows = graph_arrows(arrows), merge = merge)
}

## Whether transition `tr` leads to bare ground whatever the age at which it
## occurs, along a trajectory that holds a store (`held`) or not, in a patch
## of `n` species: a reset that brings no seed in, where the store is empty
## or the transition loses it.
is_reset_to_bare_ground <- function(tr, held, n) {
  identical(tr$outcome$type, "reset") &&
    !any(check_outcome_offspring(tr$outcome, n, tr$name) > 0) &&
    (!held || identical(tr$store, "lose"))
}

## A start point. `on` is the start point whose trajectory it follows (itself
## where it has its own) and `entry` the recorded entry of that trajectory
## where it joins (1, its start, where it has its own). A start point with a
## trajectory of its own is made from the state at recorded entry
## `source_row` of trajectory `source`.
graph_node <- function(parent, k, source, source_row, on, entry, transition,
                       fork_age, depth, weight, start, lpr = NULL,
                       descriptor = NULL) {
  list(parent = as.integer(parent), k = as.integer(k),
       source = as.integer(source), source_row = as.integer(source_row),
       on = as.integer(on), entry = as.integer(entry), transition = transition,
       fork_age = fork_age, depth = as.integer(depth), weight = weight,
       start = start, lpr = lpr, descriptor = descriptor)
}

## A start point lying on another's trajectory: that trajectory's census from
## the entry where it joins, its ages counted from there, and the hazards
## along it, so that a hazard in age reads the time since the patch's own last
## transition.
graph_join_census <- function(node, host, transitions) {
  rows <- seq.int(node$entry, nrow(host$census))
  census <- host$census[rows, , drop = FALSE]
  census$age <- census$age - census$age[[1L]]
  rownames(census) <- NULL
  store <- species_column("store", seq_along(node$start$store))
  shift <- node$start$store - unlist(census[1L, store], use.names = FALSE)
  if (any(shift != 0)) {
    census[store] <- as.matrix(census[store]) + sweep(
      store_decay(census$time, host$lpr$dispersal$store_lifetime), 2L, shift,
      `*`)
  }
  node$census <- census
  node$hazards <- trajectory_hazards(census, transitions)
  node$lpr <- host$lpr
  node$rows <- host$rows[rows]
  node
}

graph_store_at <- function(node, row) {
  store <- species_column("store", seq_along(node$start$store))
  as.numeric(node$census[row, store])
}

## The recorded entries of a trajectory that a start point may join partway
## along: every entry after the first two (which stand for its start point),
## and, on a trajectory whose start point received a release, those after the
## release has arrived. Each is read as a start point is, on the merging
## columns, with no release. A patch that joins a trajectory follows it to its
## end and is reset there, as the transition "max_patch_lifetime"; one that
## joins at the last entry is reset at once.
graph_points <- function(node, index, merge) {
  census <- node$census
  ok <- seq_len(nrow(census)) > 2L
  if (any(node$start$release > 0)) {
    ok <- ok &
      census$age > max(node$lpr$dispersal$release_period) + patch_ramp_width
  }
  rows <- which(ok)
  if (length(rows) == 0L) {
    return(NULL)
  }
  values <- as.matrix(census[rows, merge$columns, drop = FALSE])
  values <- cbind(values, matrix(0, length(rows), length(node$start$release)))
  list(on = rep(index, length(rows)), row = rows, values = values)
}

graph_points_add <- function(a, b) {
  if (is.null(a) || is.null(b)) {
    return(if (is.null(a)) b else a)
  }
  list(on = c(a$on, b$on), row = c(a$row, b$row),
       values = rbind(a$values, b$values))
}

## The graph's trajectories run again on a structure held from an earlier
## solve: each start point with a trajectory of its own made from the same
## recorded entry of the same trajectory, each start point on another's
## trajectory read from the same entry, each arrow joining the same start
## points over the same intervals.
graph_rebuild <- function(start_runners, finish, root, transitions, structure,
                          starts = NULL) {
  sp <- structure$nodes
  n <- nrow(sp)
  nodes <- vector("list", n)
  ## A start point's store and release as `starts` gives them, where it does.
  seat <- function(start, j) {
    for (what in names(starts)) {
      given <- starts[[what]][j, ]
      start[[what]] <- ifelse(is.na(given), start[[what]], given)
    }
    start
  }
  node_at <- function(j, start) {
    graph_node(parent = sp$parent[[j]], k = sp$k[[j]],
               source = sp$source[[j]], source_row = sp$source_row[[j]],
               on = sp$on[[j]], entry = sp$entry[[j]],
               transition = sp$transition[[j]],
               fork_age = sp$fork_age[[j]], depth = sp$depth[[j]],
               weight = sp$weight[[j]], start = seat(start, j))
  }
  ## The start points with trajectories of their own are run in waves, each
  ## of those whose source has been run, together.
  own <- which(sp$on == seq_len(n))
  done <- logical(n)
  source_done <- function() done[pmax(sp$source[own], 1L, na.rm = TRUE)]
  while (!all(done[own])) {
    wave <- own[!done[own] & (own == 1L | source_done())]
    begun <- lapply(seq_along(wave), function(w) {
      j <- wave[[w]]
      if (j == 1L) {
        return(root)
      }
      k <- sp$k[[j]]
      tr <- if (k == 0L) list(outcome = patch_reset(), store = "release") else
        transitions[[k]]
      source <- nodes[[sp$source[[j]]]]
      start_point_after_transition(source$lpr, tr$outcome, tr$store,
                                   step = source$rows[[sp$source_row[[j]]]],
                                   transition = sp$transition[[j]])
    })
    made <- Map(node_at, wave, begun)
    lprs <- start_runners(lapply(made, `[[`, "start"))
    for (w in seq_along(wave)) {
      made[[w]]$lpr <- lprs[[w]]
    }
    made <- finish(made)
    for (w in seq_along(wave)) {
      j <- wave[[w]]
      ages <- made[[w]]$census$age
      if (length(ages) != length(structure$ages[[j]]) ||
          max(abs(ages - structure$ages[[j]])) > patch_time_tolerance) {
        stop("The graph's structure does not fit start point ", j, " at this ",
             "seed rain: its trajectory stops at other ages", call. = FALSE)
      }
      nodes[[j]] <- made[[w]]
    }
    done[wave] <- TRUE
  }
  for (j in setdiff(seq_len(n), own)) {
    host <- nodes[[sp$on[[j]]]]
    node <- node_at(j, start_point(host$census$time[[sp$entry[[j]]]],
                                   store = graph_store_at(host, sp$entry[[j]]),
                                   release = rep(0, length(root$store)),
                                   transition = sp$transition[[j]]))
    nodes[[j]] <- graph_join_census(node, host, transitions)
  }
  list(nodes = nodes, arrows = structure$arrows, merge = structure$merge)
}

## The arrows, one row each from the lists `arrows`: from start point `from`
## to `to`, by transition `k` (0 for the end of the trajectory), occurring at
## recorded entry `step` of `from`'s trajectory (NA where pooled over every
## age), carrying the share `share` of the probability of the intervals
## `rows`. `distance` is how far the state it leads to lies from where it
## arrives: zero for a new start point or a reset to bare ground.
graph_arrows <- function(arrows) {
  column <- function(what) unlist(lapply(arrows, `[[`, what))
  out <- data.frame(from = column("from"), to = column("to"),
                    transition = column("transition"),
                    fork_age = column("fork_age"), k = column("k"),
                    step = column("step"), share = column("share"),
                    distance = column("distance"), stringsAsFactors = FALSE)
  out$rows <- lapply(arrows, `[[`, "rows")
  out
}

## What a solve keeps to be run again: each start point's parent, transition,
## the trajectory it follows and where it joins it, and where a start point
## with its own trajectory was made; the arrows; the ages each trajectory run
## stopped at; and the merging columns and scales.
graph_structure <- function(nodes, arrows, merge) {
  field <- function(name, type) vapply(nodes, `[[`, type, name)
  list(nodes = data.frame(parent = field("parent", integer(1)),
                          k = field("k", integer(1)),
                          source = field("source", integer(1)),
                          source_row = field("source_row", integer(1)),
                          on = field("on", integer(1)),
                          entry = field("entry", integer(1)),
                          transition = field("transition", character(1)),
                          fork_age = field("fork_age", numeric(1)),
                          depth = field("depth", integer(1)),
                          weight = field("weight", numeric(1)),
                          stringsAsFactors = FALSE),
       arrows = arrows[c("from", "to", "transition", "fork_age", "k", "step",
                         "share", "distance", "rows")],
       ages = lapply(nodes, function(nd) nd$census$age), merge = merge,
       starts = graph_starts(nodes))
}

## Each start point's store, release and the part of the release brought in,
## one row per start point and one column per species.
graph_starts <- function(nodes) {
  take <- function(what) {
    do.call(rbind, lapply(nodes, function(nd) nd$start[[what]]))
  }
  list(store = take("store"), release = take("release"),
       brought = take("brought"))
}

## Hazards along a trajectory's census: each transition's rate `h` at each
## recorded entry, its cumulative hazard `H` (exact for a hazard in age, by
## the trapezium on the entries for a hazard on the state), survival `S`, and
## `pi`, the probability of leaving by each transition in each interval
## between entries.
trajectory_hazards <- function(census, transitions) {
  a <- census$age
  n <- length(a)
  K <- length(transitions)
  names <- vapply(transitions, `[[`, character(1), "name")
  h <- matrix(0, n, K, dimnames = list(NULL, names))
  H <- matrix(0, n, K, dimnames = list(NULL, names))
  for (k in seq_len(K)) {
    hazard <- transitions[[k]]$hazard
    h[, k] <- hazard_rate(hazard, census, names[[k]])
    H[, k] <- cumulative_hazard_at_ages(hazard, census, h[, k])
  }
  leaving <- survival_and_leaving(H)
  dimnames(leaving$pi) <- list(NULL, names)
  list(age = a, h = h, H = H, S = leaving$S, pi = leaving$pi)
}

## Survival along a trajectory, `S`, and `pi`, the probability of leaving it
## by each transition in each interval, from the cumulative hazards `H` (a
## row per age, a column per transition): the drop in survival over the
## interval, split by each transition's share of the cumulative hazard over
## it.
survival_and_leaving <- function(H) {
  S <- exp(-rowSums(H))
  dH <- matrix(diff(H), nrow(H) - 1L, ncol(H))
  total <- rowSums(dH)
  list(S = S, pi = -diff(S) * (dH / ifelse(total > 0, total, 1)))
}

## An ungated hazard's cumulative hazard, given its rate `h` at the census
## entries: exact for a constant, Weibull or age hazard, and the trapezium on
## the entries for a hazard on the state. At ages `at` other than the entries
## the state case is interpolated linearly between them.
cumulative_hazard_at_ages <- function(hazard, census, h, at = NULL) {
  a <- if (is.null(at)) census$age else at
  switch(hazard$kind,
    constant = ,
    weibull = hazard_cumulative(hazard, a),
    age = cumulative_age_hazard(hazard, a),
    {
      cum <- cumulative_trapezium(census$age, h)
      if (is.null(at)) cum else stats::approx(census$age, cum, at)$y
    })
}

## A hazard in age's cumulative hazard at each of `a`, integrated interval by
## interval.
cumulative_age_hazard <- function(hazard, a) {
  pieces <- vapply(seq_len(length(a) - 1L), function(m) {
    if (!(a[[m + 1L]] > a[[m]])) {
      return(0)
    }
    integrate_age_hazard(hazard, a[[m]], a[[m + 1L]])
  }, numeric(1))
  c(0, cumsum(pieces))
}

## The area under `y` over each interval of `x` by the trapezium rule, with
## none for a single entry.
interval_trapezia <- function(x, y) {
  if (length(x) < 2L) numeric(0) else trapezium_vector(x, y)
}

cumulative_trapezium <- function(x, y) {
  c(0, cumsum(interval_trapezia(x, y)))
}

## A transition's fork ages along a trajectory: its probability in each
## interval, `pik`, cut into `K` consecutive stretches of equal probability.
## Each stretch occurs at the two recorded entries that bound the intervals
## in it holding probability (never the start point itself, so the first
## stretch is bounded below by the first entry after it), its probability
## shared between them so that the mean age at which it occurs is kept: the
## share at the upper entry is how far the stretch's mean fork age lies
## between the two. The intervals where the transition cannot occur, before
## its hazard starts or after it stops, fall into the first and last
## stretches but do not bound them: an entry there would place the
## transition where it has no hazard, and the start point it makes would be
## that of a stand at the wrong age. A stretch holding no probability is
## dropped.
fork_groups <- function(pik, K, age) {
  total <- sum(pik)
  middle <- cumsum(pik) - pik / 2
  group <- pmin(K, floor(middle / (total / K)) + 1L)
  mid_age <- midpoints(age)
  groups <- lapply(split(seq_along(pik), group), function(rows) {
    mass <- sum(pik[rows])
    if (!(mass > 0)) {
      return(NULL)
    }
    held <- rows[pik[rows] > 0]
    lo <- max(held[[1L]], 2L)
    hi <- held[[length(held)]] + 1L
    if (hi == lo) {
      return(list(rows = rows, mass = mass, steps = hi, shares = 1))
    }
    mean_age <- sum(pik[rows] * mid_age[rows]) / mass
    upper <- min(max((mean_age - age[[lo]]) / (age[[hi]] - age[[lo]]), 0), 1)
    shares <- c(1 - upper, upper)
    keep <- shares > 0
    list(rows = rows, mass = mass, steps = c(lo, hi)[keep],
         shares = shares[keep])
  })
  Filter(Negate(is.null), groups)
}

## ---- merging ---------------------------------------------------------------------

## The census columns two start points are compared on, and the scale of
## each: the largest absolute value the column takes along the root
## trajectory (bare ground), or 1 where that is zero; and, per species, the
## seed the rain brings over the release period, which a release is compared
## beside. By default the columns are the model's census metrics, each species'
## density and its store: quantities summed over the stand, so that a stand
## all but cleared lies near bare ground. A model that declares no census
## metrics adds the tallest plant's height, overall and per species, which
## does not fall as a stand thins.
graph_merge_scales <- function(lpr, census, merge_on) {
  n <- lpr$n_species
  i <- seq_len(n)
  if (is.null(merge_on)) {
    merge_on <- c(lpr$cpp$metrics, species_column("density", i),
                  species_column("store", i))
    if (length(lpr$cpp$metrics) == 0L) {
      merge_on <- c("height_max", species_column("height_max", i), merge_on)
    }
  }
  unknown <- setdiff(merge_on, names(census))
  if (length(unknown) > 0L) {
    stop("trajectory_graph()'s `merge_on` names ",
         paste0("\"", unknown, "\"", collapse = ", "), ", which the patch ",
         "census does not have; it has ",
         paste0("\"", names(census), "\"", collapse = ", "), call. = FALSE)
  }
  largest <- function(x) {
    m <- max(abs(x))
    if (m > 0) m else 1
  }
  list(columns = merge_on,
       scale = vapply(census[merge_on], largest, numeric(1)),
       release_floor = lpr$birth_rate * lpr$dispersal$release_period)
}

## A start point as the merging distance reads it: its census at the first
## entry after it, on the merging columns, and the seed released into it.
merge_descriptor <- function(lpr, start, merge) {
  row <- lpr$cpp$row(min(2L, lpr$cpp$rows))
  c(row[merge$columns], start$release)
}

## The stationary inflows: J = t(P) J, scaled so that the shares of patches
## on the trajectories, J * mass, sum to one.
graph_inflows <- function(P, mass) {
  n <- nrow(P)
  if (n == 1L) {
    return(1 / mass)
  }
  A <- t(P) - diag(n)
  A[n, ] <- mass
  J <- tryCatch(solve(A, c(rep(0, n - 1L), 1)), error = function(e) {
    stop("The graph's inflows have no unique solution: ", conditionMessage(e),
         call. = FALSE)
  })
  zero_negative_rounding_error(J)
}

## Negative values within rounding of zero, of quantities that cannot be
## negative, set to zero.
zero_negative_rounding_error <- function(x) {
  x[x < 0 & x > -1e-12 * max(abs(x))] <- 0
  x
}

## ---- seed held in the patch ----------------------------------------------------

## Each start point's store along its census had it started with none, and
## what a seed held at its start keeps there. `own(j, decay)` gives the first
## for a start point with a trajectory of its own; a start point on another's
## trajectory reads that trajectory from where it joins.
store_base_and_decay_by_node <- function(nodes, own, lifetime) {
  decay <- lapply(nodes, function(nd) {
    store_decay(nd$census$time, lifetime)[, 1L]
  })
  base <- vector("list", length(nodes))
  for (n in seq_along(nodes)) {
    nd <- nodes[[n]]
    if (nd$on == n) {
      base[[n]] <- own(n, decay[[n]])
    } else {
      host <- base[[nd$on]][seq.int(nd$entry, nrow(base[[nd$on]])), ,
                            drop = FALSE]
      base[[n]] <- host - outer(decay[[n]], host[1L, ])
    }
  }
  list(base = base, decay = decay)
}

## The store the patches entering each start point bring, per column of
## `columns$base`. A patch leaving over a fork stretch brings the store
## along it weighted as the stretch's probability is; one reaching the end of
## its trajectory, the store there. A start point's carried store and release
## are the means over its inflow, by the transitions that keep the store and
## those that release it; a transition that loses the store brings none. A
## carried store passes on along the trajectory it starts, so the carried
## stores solve a linear system.
graph_store_inflow <- function(g, columns) {
  n <- length(g$nodes)
  width <- ncol(columns$base[[1L]])
  carry <- list(matrix(0, n, n), matrix(0, n, n))
  inflow <- list(matrix(0, n, width), matrix(0, n, width))
  arrows <- g$arrows
  for (r in seq_len(nrow(arrows))) {
    from <- arrows$from[[r]]
    flux <- g$J[[from]] * arrows$probability[[r]]
    if (!(flux > 0) || identical(g$releases[[r]], "lose")) {
      next
    }
    v <- graph_leaving_weights(g$nodes[[from]], arrows$k[[r]],
                               arrows$rows[[r]])
    kind <- if (identical(g$releases[[r]], "release")) 2L else 1L
    to <- arrows$to[[r]]
    inflow[[kind]][to, ] <- inflow[[kind]][to, ] +
      flux * colSums(v * columns$base[[from]])
    carry[[kind]][to, from] <- carry[[kind]][to, from] +
      flux * sum(v * columns$decay[[from]])
  }
  J <- ifelse(g$J > 0, g$J, 1)
  carried <- zero_negative_rounding_error(
    solve(diag(n) - carry[[1L]] / J, inflow[[1L]] / J))
  list(carried = carried,
       released = zero_negative_rounding_error(
         (inflow[[2L]] + carry[[2L]] %*% carried) / J))
}

## Where the patches an arrow carries leave their trajectory, as weights on
## its census rows: over a stretch, each interval's share of the stretch's
## probability split between the interval's ends; at the trajectory's end,
## the last row.
graph_leaving_weights <- function(node, k, rows) {
  v <- numeric(nrow(node$census))
  if (k == 0L) {
    v[[length(v)]] <- 1
    return(v)
  }
  pik <- node$hazards$pi[rows, k]
  w <- pik / sum(pik) / 2
  v[rows] <- v[rows] + w
  v[rows + 1L] <- v[rows + 1L] + w
  v
}

## The seed brought into each start point from outside the patch, per patch
## entering it, one row per start point and one column per species: the mean
## over its inflow of what the arrows into it bring.
seed_brought_into_start_points <- function(g) {
  n <- length(g$nodes)
  into <- matrix(0, n, ncol(g$arrow_seed))
  for (r in which(rowSums(g$arrow_seed) > 0)) {
    to <- g$arrows$to[[r]]
    into[to, ] <- into[to, ] +
      g$J[[g$arrows$from[[r]]]] * g$arrows$probability[[r]] * g$arrow_seed[r, ]
  }
  into / ifelse(g$J > 0, g$J, 1)
}

## The part of `brought`, the seed brought into each start point per patch
## entering it (a row per start point, a column per species), that arrives:
## a release arrives evenly over the release period, as the patch runner
## delivers it to within its ramp's width, and only into the patches still
## on the start point's trajectory, so it is weighted by survival as the
## graph weights what a trajectory gains, over the recorded entries and the
## release's end, where the cumulative hazard is read between the entries
## either side.
seed_brought_that_arrives <- function(g, brought) {
  for (j in which(rowSums(brought) > 0)) {
    hz <- g$nodes[[j]]$hazards
    H <- rowSums(hz$H)
    brought[j, ] <- brought[j, ] * vapply(g$release_period, function(period) {
      age <- sort(unique(c(hz$age, period)))
      S <- exp(-stats::approx(hz$age, H, age)$y)
      survival_weighted_gain(S, cbind(pmin(age, period) / period))
    }, numeric(1))
  }
  brought
}

## Each start point's store and release as its inflow brings them, one row per
## start point and one column per species, the release with the seed brought
## in, which is also given alone.
stores_implied_by_inflow <- function(g) {
  nodes <- g$nodes
  n <- length(nodes)
  by_species <- lapply(seq_along(g$birth_rate), function(i) {
    own <- function(j, decay) {
      nd <- nodes[[j]]
      as.matrix(nd$census[[species_column("store", i)]] - nd$start$store[[i]] * decay)
    }
    graph_store_inflow(g, store_base_and_decay_by_node(nodes, own,
                                                       g$store_lifetime[[i]]))
  })
  take <- function(what) {
    matrix(vapply(by_species, function(x) x[[what]][, 1L], numeric(n)), n)
  }
  brought <- seed_brought_into_start_points(g)
  list(store = take("carried"), release = take("released") + brought,
       brought = brought)
}

## How far the start points' stores and releases lie from what their inflow
## brings, each relative to itself, down to a millionth of its species'
## largest. A release is measured by its store's part, on the stores' scale,
## and by the seed brought in, on its own, so that a store's release small
## beside the seed brought in with it settles to the tolerance too.
store_relative_gap <- function(used, rule) {
  ## The parts the stores settle on: the store, the store's part of the
  ## release (the release less the seed brought in) and the seed brought in.
  parts <- function(s) {
    list(store = s$store, stored = s$release - s$brought, brought = s$brought)
  }
  a <- parts(used)
  b <- parts(rule)
  relative <- function(what, scale) {
    largest <- apply(do.call(pmax, c(a[scale], b[scale])), 2L, max)
    floor <- matrix(1e-6 * largest, nrow(a$store), length(largest),
                    byrow = TRUE)
    abs(b[[what]] - a[[what]]) /
      pmax(abs(b[[what]]), abs(a[[what]]), floor, .Machine$double.xmin)
  }
  stores <- c("store", "stored")
  max(0, relative("store", stores), relative("stored", stores),
      relative("brought", "brought"))
}

## The graph run again on its structure, with each start point's store and
## release set from what its inflow brought, until they agree to `tolerance`.
## A start point's release feeds the stores leaving its trajectory, so the
## stores are settled by plain iteration of that rule.
iterate_stores_to_fixed_point <- function(solve_graph, g, tolerance,
                                          max_iterations = 30L) {
  used <- list()
  for (it in seq_len(max_iterations)) {
    if (!(g$store_change >= tolerance)) {
      return(g)
    }
    used <- utils::tail(c(used, list(g$structure$starts)), 4L)
    counts <- g$counts
    g <- solve_graph(g$structure, g$store_rule)
    g$counts <- g$counts + counts
  }
  if (g$store_change >= tolerance) {
    stop_stores_unsettled(g, c(used, list(g$structure$starts)), max_iterations)
  }
  g
}

## A graph whose stores did not settle is no answer: an error of class
## "plant_graph_unsettled" naming the start point and species furthest from
## what its inflow brings and the values it took over the last runs, with
## the last run as the condition's `graph`.
stop_stores_unsettled <- function(g, used, runs) {
  rule <- g$store_rule
  last <- used[[length(used)]]
  gap <- function(a, b) abs(a - b) / pmax(abs(a), abs(b), .Machine$double.xmin)
  what <- if (max(gap(rule$release, last$release)) >=
              max(gap(rule$store, last$store))) "release" else "store"
  worst <- arrayInd(which.max(gap(rule[[what]], last[[what]])),
                    dim(last[[what]]))
  taken <- vapply(used, function(s) s[[what]][worst], numeric(1))
  stop(structure(class = c("plant_graph_unsettled", "error", "condition"),
    list(message = paste0(
      "The graph's seed stores did not settle in ", runs, " runs: start ",
      "point ", worst[[1L]], "'s ", what, " of species ", worst[[2L]],
      " is ", format(taken[[length(taken)]], digits = 4), " where the ",
      "patches entering it bring ", format(rule[[what]][worst], digits = 4),
      ", and over the last runs it was ",
      paste(format(taken, digits = 4), collapse = ", "), ". The stores are ",
      "not a fixed point the graph reaches; the last run is the condition's ",
      "`graph`"),
      call = NULL, graph = g)))
}

## Each species' net reproduction ratio: its seed output over the seed
## arriving from outside, its seed rain and the seed resets bring in that
## arrives. Each start point's release and seed brought in are those its
## trajectory was run with. A species that holds seed in the patch (dispersing
## less than all of it) has no ratio here, NA: a seed then arrives in the rain
## or in a release of the store, and the ratio of a store is the dominant
## eigenvalue of the next-generation matrix over those arrivals, which is not
## built.
graph_net_reproduction_ratios <- function(g) {
  starts <- graph_starts(g$nodes)
  arrived <- seed_brought_that_arrives(g, starts$brought)
  arriving <- g$birth_rate + colSums(g$J * arrived)
  plain <- vapply(seq_along(arriving), function(i) {
    net_reproduction_ratio_from_arrivals(g$offspring_production[[i]], NULL,
                                         arriving[[i]])
  }, numeric(1))
  ifelse(g$dispersed_share < 1, NA_real_, plain)
}

## ---- the seed rain's fixed point ---------------------------------------------------

## The outer fixed point in the seed rain, per species: the rain at which the
## landscape's dispersed output equals it. Steps are taken in log seed rain,
## by the secant through the last two solves where that is a sound step, and
## otherwise by plain iteration (the rain set to the output).
solve_seed_rain_fixed_point <- function(sc, dispersal, settings, birth_rate,
                                        threads, record = character(0),
                                        max_iterations = 30L) {
  tolerance <- settings$tolerance
  rows <- list()
  structure <- NULL
  starts <- NULL
  used <- list()
  held <- FALSE
  change <- Inf
  counts <- c(trajectories = 0L, restarts = 0L)
  before <- NULL
  converged <- FALSE
  for (it in seq_len(max_iterations)) {
    ## Once held, a structure whose stores are settling stays held.
    hold <- !is.null(structure) &&
      (max(change) < sqrt(tolerance) || (held && !is.null(starts)))
    g <- if (hold) {
      tryCatch(graph_solve(sc, dispersal, settings, birth_rate, structure, threads,
                           starts, record),
               error = function(e) {
                 if (grepl("structure does not fit", conditionMessage(e))) NULL
                 else stop(e)
               })
    } else {
      NULL
    }
    held <- !is.null(g)
    if (!held) {
      g <- graph_solve(sc, dispersal, settings, birth_rate, threads = threads,
                       record = record)
    }
    counts <- counts + g$counts
    out <- g$dispersed_output
    if (any(!(out > 0))) {
      stop("Species ", paste(which(!(out > 0)), collapse = ", "), " disperse ",
           "no seed at a seed rain of ", paste(format(birth_rate), collapse = ", "),
           ": they do not persist in this landscape", call. = FALSE)
    }
    change <- abs(out / birth_rate - 1)
    rows[[it]] <- seed_rain_fixed_point_rows(it, birth_rate, g, change)
    structure <- g$structure
    starts <- g$store_rule
    used <- utils::tail(c(if (held) used, list(g$structure$starts)), 4L)
    if (max(change) < tolerance && g$store_change < tolerance) {
      converged <- TRUE
      break
    }
    x <- log(birth_rate)
    f <- log(out) - x
    if (!is.null(before)) {
      stop_if_species_not_persisting(birth_rate, exp(f), exp(before$x),
                                     exp(before$f), change < tolerance,
                                     tolerance)
    }
    step <- f
    if (!is.null(before)) {
      slope <- (f - before$f) / (x - before$x)
      secant <- -f / slope
      ok <- is.finite(secant) & slope < 0 &
        abs(secant) <= graph_max_log_step
      step[ok] <- secant[ok]
    }
    step <- pmax(pmin(step, graph_max_log_step), -graph_max_log_step)
    before <- list(x = x, f = f)
    birth_rate <- exp(x + step)
  }
  if (!converged && g$store_change >= tolerance) {
    stop_stores_unsettled(g, used, max_iterations)
  }
  table <- do.call(rbind, rows)
  if (!converged) {
    stop_seed_rain_unconverged("graph", max_iterations, max(change), table)
  }
  list(graph = g, table = table, converged = converged, counts = counts)
}

## Raises a condition of class "plant_seed_rain_unconverged" when a graph's
## seed rain has not reached its fixed point: a result at the last iterate
## would carry an error in every output that the settings do not bound. The
## iterates are the condition's `table`.
stop_seed_rain_unconverged <- function(graph, iterations, change, table) {
  stop(structure(class = c("plant_seed_rain_unconverged", "error", "condition"),
    list(message = paste0(
      "The ", graph, "'s seed rain did not converge in ", iterations,
      if (iterations == 1) " iteration: " else " iterations: ",
      "each species' dispersed output and its seed rain still ",
      "differ by up to ", format(change, digits = 3), " relative. The ",
      "iterates are the condition's `table`"),
      call = NULL, table = table)))
}

## Stops when the species whose seed rain fell, bringing back fewer than one
## offspring a seed, are the only ones not settled, and each one's offspring
## per seed moved by at most `tolerance` per unit fall in log rain. Offspring
## per seed that the rain's falling does not move carry no density dependence,
## so they are the species' net reproduction at a vanishing rain: below one,
## its rain falls for ever, and without this stop the iteration would end
## reporting an unconverged rain. Requiring every other species to be settled
## keeps a species shaded by one still far from its fixed point from being
## read as dying. A ratio that is not a number (no rain, or no output) is not
## read as one below one.
stop_if_species_not_persisting <- function(birth_rate, ratio, before_rain,
                                           before_ratio, settled, tolerance) {
  fall <- log(before_rain / birth_rate)
  lost <- fall > 0 & ratio < 1 &
    abs(log(ratio / before_ratio)) <= tolerance * fall
  lost[is.na(lost)] <- FALSE
  if (any(lost) && all(lost | settled)) {
    stop("Species ", paste(which(lost), collapse = ", "),
         if (sum(lost) == 1L) " does" else " do",
         " not persist in this landscape: at a vanishing seed rain each seed ",
         "brings back ", paste(format(ratio[lost], digits = 3), collapse = ", "),
         " dispersed seeds, fewer than one", call. = FALSE)
  }
  invisible(NULL)
}

seed_rain_fixed_point_rows <- function(iteration, birth_rate, g, change) {
  n <- length(birth_rate)
  data.frame(iteration = rep(as.integer(iteration), n),
             species = as.character(seq_len(n)), birth_rate = birth_rate,
             offspring_production = g$offspring_production, change = change,
             stringsAsFactors = FALSE)
}

## ---- the result ------------------------------------------------------------------

new_trajectory_graph <- function(landscape, settings, g, fixed_point, cost,
                                 record = character(0)) {
  nodes <- g$nodes
  n <- length(nodes)
  n_species <- length(g$birth_rate)
  made <- g$structure$nodes
  store <- t(vapply(nodes, function(nd) as.numeric(nd$start$store),
                    numeric(n_species)))
  store <- matrix(store, n, n_species,
                  dimnames = list(NULL, species_column("store", seq_len(n_species))))
  start_points <- data.frame(
    start_point = seq_len(n), parent = made$parent,
    transition = made$transition, fork_age = made$fork_age,
    depth = made$depth, inflow = g$J, share = g$J * g$mass,
    residence = g$mass, trajectory = made$on,
    entry_age = vapply(nodes, function(nd) {
      nodes[[nd$on]]$census$age[[nd$entry]]
    }, numeric(1)), stringsAsFactors = FALSE)
  start_points <- cbind(start_points, as.data.frame(store))
  arrows <- g$arrows
  transitions <- data.frame(from = arrows$from, to = arrows$to,
                            transition = arrows$transition,
                            fork_age = arrows$fork_age,
                            probability = arrows$probability,
                            flux = g$J[arrows$from] * arrows$probability,
                            stringsAsFactors = FALSE)
  end <- arrows$k == 0L
  ## Patches sent to the nearest start point though further than the merging
  ## tolerance from it, because a new one would lie too deep or weigh too
  ## little.
  forced <- arrows$distance > settings$merge_tolerance
  runs <- lapply(seq_len(n), function(i) {
    if (nodes[[i]]$on != i) {
      return(NULL)
    }
    patch_runner_plant_run(nodes[[i]]$lpr, record)
  })
  trajectories <- lapply(nodes, function(nd) {
    list(run = runs[[nd$on]], census = nd$census, hazards = nd$hazards,
         start = nd$start, trajectory = nd$on)
  })
  structure(list(
    landscape = landscape, settings = settings, start_points = start_points,
    trajectories = trajectories, transitions = transitions, P = g$P,
    offspring_production = g$offspring_production,
    net_reproduction_ratios = graph_net_reproduction_ratios(g),
    birth_rate = g$birth_rate,
    fixed_point = fixed_point,
    max_patch_lifetime_share = sum(transitions$flux[end]) / sum(g$J),
    forced_merge_share = sum(transitions$flux[forced]) / sum(g$J),
    method = "deterministic", cost = cost, record = record,
    arrows = arrows, structure = g$structure, kept = g$kept,
    releasing = g$releasing),
    class = "plant_trajectory_graph")
}

##' @export
##' @noRd
print.plant_trajectory_graph <- function(x, ...) {
  sc <- x$landscape$patches[[1L]]
  model <- extract_RcppR6_template_types(sc$p, "Parameters")[[1L]]
  n_species <- length(x$birth_rate)
  cat(sprintf(paste0("<plant_trajectory_graph> %s, %d species%s: %d start ",
                     "point(s), %d arrow(s), %d trajectory run(s)\n"),
              model, n_species,
              if (is.null(x$mutants)) "" else " with invaders",
              nrow(x$start_points), nrow(x$transitions),
              x$cost$trajectories))
  fp <- x$fixed_point
  arrivals <- if (identical(fp$arrivals, "closed")) {
    sprintf("closed, converged after %d iteration(s)",
            max(fp$table$iteration))
  } else {
    "prescribed"
  }
  cat("  birth_rate (", arrivals, "): ", format(x$birth_rate, digits = 4), "\n",
      sep = "")
  cat("  offspring_production:", format(x$offspring_production, digits = 4),
      "\n")
  cat("  net_reproduction_ratios:", format(x$net_reproduction_ratios,
                                           digits = 4), "\n")
  cat("  share of patches reaching max_patch_lifetime:",
      format(x$max_patch_lifetime_share, digits = 3), "\n")
  invisible(x)
}

##' Tidy a trajectory graph
##'
##' @return A named list of data frames:
##'   \code{census}, \code{density}, \code{hazards}, \code{start_points},
##'   \code{transitions}, \code{landscape}, \code{fixed_point} and
##'   \code{cost}.
##' @export
##' @noRd
tidy.plant_trajectory_graph <- function(x, ...) {
  J <- x$start_points$inflow
  census <- do.call(rbind, lapply(seq_along(x$trajectories), function(i) {
    census <- x$trajectories[[i]]$census
    census$time <- NA_real_
    census_long(census, "start_point", i)
  }))
  density <- do.call(rbind, lapply(seq_along(x$trajectories), function(i) {
    hz <- x$trajectories[[i]]$hazards
    data.frame(start_point = i, age = hz$age, survival = hz$S,
               hazard = rowSums(hz$h), density = J[[i]] * hz$S)
  }))
  hazards <- do.call(rbind, lapply(seq_along(x$trajectories), function(i) {
    hz <- x$trajectories[[i]]$hazards
    n <- length(hz$age)
    data.frame(start_point = rep(i, n * ncol(hz$h)),
               age = rep(hz$age, ncol(hz$h)),
               transition = rep(colnames(hz$h), each = n),
               hazard = as.vector(hz$h), stringsAsFactors = FALSE)
  }))
  n_species <- length(x$birth_rate)
  landscape <- data.frame(time = NA_real_,
                          species = as.character(seq_len(n_species)),
                          birth_rate = x$birth_rate,
                          offspring_production = x$offspring_production,
                          stringsAsFactors = FALSE)
  cost <- data.frame(solver = "graph", elapsed = x$cost$elapsed,
                     trajectories = x$cost$trajectories,
                     restarts = x$cost$restarts, stringsAsFactors = FALSE)
  list(census = census, density = density, hazards = hazards,
       start_points = x$start_points, transitions = x$transitions,
       landscape = landscape, fixed_point = x$fixed_point$table, cost = cost)
}

##' @export
##' @noRd
run.plant_trajectory_graph <- function(x, ...) {
  stop("A trajectory graph is the stationary landscape, which has no time ",
       "to continue to: run its landscape again to change anything",
       call. = FALSE)
}

## ---- invaders --------------------------------------------------------------------

## The share of the residents' seed rain at which invaders are carried: small
## enough that they move the residents by a negligible amount, and halved
## once to check it.
graph_invader_share <- 1e-6

## Invaders across a trajectory graph. They are carried as residents at a
## vanishing seed rain in every trajectory of the residents' graph, on its
## structure and at its seed rain, so that cohorts alive at a transition that
## does not reset cross it with the residents. Their fitness is their net
## reproduction ratio, seed produced over seed arriving. It is computed again
## at half that rain, and `mutants$halved` is the relative change, which
## should be negligible. An invader's tallest plant does not shrink with its
## density, so the hazards read the residents' tallest plant as the patch's;
## the light field still spans the invaders' height, which moves the
## residents' light only within the spline's tolerance.
run_mutant_graph <- function(resident, p, constant = FALSE) {
  if (!is.null(resident$mutants)) {
    stop("`resident` must be the residents' graph, as run() returns it",
         call. = FALSE)
  }
  if (isTRUE(constant)) {
    stop("A graph's invaders are carried with the residents along every ",
         "trajectory; `constant` has no meaning for it", call. = FALSE)
  }
  sc <- resident$landscape$patches[[1L]]
  if (!inherits(p, "Parameters") || !identical(class(p), class(sc$p))) {
    stop("The invaders are Parameters of the residents' model, as ",
         "add_mutant() builds them", call. = FALSE)
  }
  dispersal <- resident$landscape[["dispersal"]] %||% offspring_dispersal()
  check_invader_dispersal(dispersal)
  n_residents <- length(sc$p$strategies)
  n_invaders <- length(p$strategies)
  carried <- sc
  carried$p$strategies <- c(sc$p$strategies, p$strategies)
  times <- unique(sort(unlist(sc$p$node_schedule_times)))
  carried$p$node_schedule_times <- c(sc$p$node_schedule_times,
                                     rep(list(times), n_invaders))
  base <- graph_invader_share * mean(resident$birth_rate)
  invaders <- n_residents + seq_len(n_invaders)
  ## A reset that brings the residents offspring brings the invaders none.
  transitions <- scenario_transitions(sc)
  if (any(vapply(transitions, function(tr) !is.null(tr$outcome$offspring),
                 logical(1)))) {
    attr(carried$events, "transitions") <- lapply(transitions, function(tr) {
      if (!is.null(tr$outcome$offspring)) {
        tr$outcome$offspring <- c(tr$outcome$offspring, rep(0, n_invaders))
      }
      tr
    })
  }
  starts <- if (isTRUE(resident$releasing)) {
    lapply(resident$structure$starts, function(x) {
      cbind(x, matrix(NA_real_, nrow(x), n_invaders))
    })
  }
  solve_at <- function(rate) {
    solve_graph <- function(structure, starts) {
      graph_solve(carried, dispersal, resident$settings,
                  c(resident$birth_rate, rep(rate, n_invaders)), structure,
                  starts = starts, residents = seq_len(n_residents))
    }
    iterate_stores_to_fixed_point(solve_graph,
                                  solve_graph(resident$structure, starts),
                                  resident$settings$tolerance)
  }
  started <- proc.time()[["elapsed"]]
  g <- solve_at(base)
  half <- solve_at(base / 2)
  fitness <- graph_net_reproduction_ratios(g)[invaders]
  fitness_half <- graph_net_reproduction_ratios(half)[invaders]
  res <- new_trajectory_graph(
    resident$landscape, resident$settings, g, resident$fixed_point,
    list(elapsed = proc.time()[["elapsed"]] - started,
         trajectories = g$counts[["trajectories"]] +
           half$counts[["trajectories"]],
         restarts = g$counts[["restarts"]] + half$counts[["restarts"]]),
    record = resident$record)
  res$offspring_production <- g$offspring_production[invaders]
  res$net_reproduction_ratios <- fitness
  res$birth_rate <- rep(base, n_invaders)
  res$mutants <- list(p = p, birth_rate = base,
                      halved = fitness_half / fitness - 1)
  res$residents <- list(birth_rate = resident$birth_rate,
                        offspring_production =
                          g$offspring_production[seq_len(n_residents)])
  res
}
