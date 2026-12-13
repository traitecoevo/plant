## The trajectory graph: the stationary landscape of many patches, solved on
## start points and the trajectories that leave them.
##
## Each start point i has one trajectory, run once by the patch engine from
## that start point to max_patch_lifetime under the landscape's seed rain, its
## patch census recorded at every schedule entry. Each transition's hazard
## h_ik(a) is evaluated along that census. With S_i(a) = exp(-sum_k int_0^a
## h_ik), the stationary density of patches on the trajectory is J_i S_i(a):
## the age-structured transport equation of patch-age models, applied to each
## trajectory. The inflows solve J_j = sum_i J_i P_ij, where P_ij is the
## probability that a patch on trajectory i leaves it for start point j,
## normalised so that the shares of patches, J_i int S_i, sum to one. This is
## a multi-type renewal process, and its mathematics is standard.
##
## The probabilities are taken interval by interval between recorded entries:
## a patch leaves in an interval with the probability by which survival drops
## over it, split between the transitions by their shares of the cumulative
## hazard there, so that a row of P sums to one by construction. What survives
## to max_patch_lifetime is reset there, as the transition
## "max_patch_lifetime". Seed output is scored from the census: the landscape
## produces sum_i J_i int S_i dC_i per unit area per year, with C_i the seed a
## stand on trajectory i has produced since its start point.
##
## Four rules keep the set of start points finite. A reset that brings no
## seed in, along a trajectory that holds no store or by a transition that
## loses it, leads to bare ground whatever came before, so it is one arrow to
## the root, pooled over every age. Any other transition, and any other
## reset, occurs at a few weighted ages: its probability along
## the trajectory is cut into `firing_ages` consecutive stretches of equal
## probability, and each stretch occurs at the two recorded entries that bound
## it, its probability shared between them so that its mean firing age is
## kept. The start point an outcome makes there joins an existing trajectory
## where its state lies within `merge_tolerance` of a recorded entry: at the
## trajectory's start (merging with its start point), or partway along, where
## it is a start point lying on that trajectory, which needs no run of its own
## and follows it to its end. Otherwise it is run as a new trajectory, unless
## it would lie deeper than `max_depth` or weigh less than `prune`, when it
## joins the nearest entry whatever the distance: a forced merge, whose share
## of the patches the result reports.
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
##' the landscape or held in the patch. Under closed seed coupling, which
##' \code{run()} gives a landscape that has none, the seed rain is found by an
##' outer fixed point that starts from each species' birth rate, to
##' \code{settings$tolerance} in each species' ratio of dispersed output to
##' seed rain; under \code{seed_coupling(closed = FALSE)} the seed rain is the
##' birth rates, prescribed. The structure of the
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
  if (!is.null(settings$start_points)) {
    if (length(record) > 0L) {
      stop("A declared graph keeps each trajectory's census, not its ",
           "steps: it takes no `record`", call. = FALSE)
    }
    return(run_declared_graph(x, settings, threads))
  }
  sc <- x$patches[[1L]]
  seed <- x[["seed"]]
  prescribed <- prescribed_rain(sc$p)
  if (!isTRUE(seed$closed)) {
    solve <- function(structure, starts) {
      graph_solve(sc, seed, settings, prescribed, structure, threads, starts,
                  record)
    }
    g <- graph_settle(solve, solve(NULL, NULL), settings$tolerance)
    fixed_point <- list(
      table = graph_fixed_point_rows(1L, prescribed, g, rep(NA_real_,
                                                            length(prescribed))),
      converged = NA, closed = FALSE)
    cost <- g$counts
  } else {
    fp <- graph_fixed_point(sc, seed, settings, prescribed, threads, record)
    g <- fp$graph
    fixed_point <- list(table = fp$table, converged = fp$converged,
                        closed = TRUE)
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
  if (!is.null(until)) {
    stop("The graph solves the stationary landscape, which has no time to ",
         "stop at: it cannot take `until`", call. = FALSE)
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
  if ("steps" %in% record && settings$patch_threads > 1L) {
    stop("With record = \"steps\" each trajectory keeps a copy of its patch at ",
         "every step, which a trajectory run off R's thread cannot do: give ",
         "patch_threads = 1", call. = FALSE)
  }
  if (nrow(x$flows) > 0L) {
    kinds <- unique(x$flows$type)
    named <- c(offspring = paste0(
                 "offspring flows: its seed is spread evenly over the ",
                 "landscape or held in the patch"),
               transition = paste0(
                 "transition flows: its transitions are independent between ",
                 "patches"))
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
  if (length(varying) > 0L) {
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
##' @param seed The landscape's seed coupling.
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
##' @return A list: \code{nodes} (one per start point, with its engine,
##'   census and hazards), \code{arrows}, \code{P}, \code{J}, \code{mass}
##'   (the time a patch spends on each trajectory), \code{produced} and
##'   \code{dispersed} (each trajectory's seed output, per species, weighted
##'   by survival), \code{offspring_production}, \code{dispersed_output},
##'   \code{rain}, \code{structure} and \code{counts}.
##' @noRd
graph_solve <- function(sc, seed, settings, rain, structure = NULL,
                        threads = 1L, starts = NULL, record = character(0)) {
  transitions <- scenario_transitions(sc)
  n_species <- length(sc$p$strategies)
  coupling <- seed_per_species(seed, n_species)
  kept <- any(coupling$dispersed < 1)
  ## Seed a reset brings in is released into the start point it makes, as a
  ## store is, so a start point receives a release where either occurs.
  brings <- any(vapply(transitions, function(tr) {
    any(outcome_seed(tr$outcome, n_species, tr$name) > 0)
  }, logical(1)))
  releasing <- kept || brings
  if (kept && sc$control$absorb_epsilon > 0) {
    stop("With seed held in the patch the graph splits each cohort's seed ",
         "output by the arrival it came from, and the absorbing top layer ",
         "(control$absorb_epsilon = ", format(sc$control$absorb_epsilon),
         ") pools cohorts' output: set it to 0", call. = FALSE)
  }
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
  before <- if (forks) ages[ages > 2 * engine_rain_edge] - engine_rain_edge else
    numeric(0)
  patch_threads <- settings$patch_threads
  ## The trajectories begun at `starts`, together: each stopped at the first
  ## entry after its start point, where an outcome other than a reset has
  ## been applied, which is what the merging distance reads. froms[[j]] is
  ## the start point whose trajectory starts[[j]] was made from, or NULL.
  engines <- function(starts, froms = vector("list", length(starts))) {
    pes <- Map(function(start, from) {
      pe <- patch_engine(sc, seed, stops = start$time + before,
                         name = "trajectory graph", collect = TRUE,
                         steps = "steps" %in% record, threads = threads)
      if (releasing) {
        ## Every trajectory stops where a release ramps down, so that its
        ## recorded entries do not depend on the release it receives.
        pe$engine$stops <- sort(unique(c(
          pe$engine$stops, pe$engine$release_ramp_ends(start$time))))
      }
      if (kept) {
        ## Output is split by arrival only for a species that holds seed,
        ## since only its ratio reads the split.
        graph_attribute(pe, graph_lineage(start, from))
      }
      pe
    }, starts, froms)
    patches_start(pes, starts, rain, patch_threads)
    counts[["restarts"]] <<- counts[["restarts"]] + length(pes)
    second <- vapply(pes, function(pe) {
      entries <- pe$engine$entries
      if (length(entries) >= 2L) entries[[2L]] else NA_real_
    }, numeric(1))
    on <- !is.na(second)
    if (any(on)) {
      patches_advance(pes[on], second[on], patch_threads)
    }
    pes
  }
  ## Trajectories as the graph reads them, run to their ends together: each
  ## one's census at its schedule's entries, leaving out the introductions
  ## just before them, with `rows` the runner's recorded steps those entries
  ## are.
  finish <- function(nodes) {
    pes <- lapply(nodes, `[[`, "pe")
    patches_advance(pes, vapply(pes, function(pe) pe$engine$horizon,
                                numeric(1)), patch_threads)
    counts[["trajectories"]] <<- counts[["trajectories"]] + length(nodes)
    lapply(nodes, function(node) {
      census <- patch_census(node$pe)
      node$rows <- which(!(census$time %in% node$pe$engine$stops))
      node$census <- census[node$rows, , drop = FALSE]
      rownames(node$census) <- NULL
      node$hazards <- trajectory_hazards(node$census, transitions)
      node
    })
  }
  root <- start_point(0, store = rep(0, n_species),
                      release = rep(0, n_species))

  if (is.null(structure)) {
    built <- graph_build(engines, finish, root, transitions, settings, kept)
  } else {
    built <- graph_rebuild(engines, finish, root, transitions, structure,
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
    survival_weighted(nd$hazards$S, as.matrix(nd$census[offspring]))
  }, numeric(n_species)))
  produced <- matrix(produced, n, n_species)
  dispersed <- sweep(produced, 2L, coupling$dispersed, `*`)

  ## What each arrow's transition does to the store, and the seed it brings
  ## in, per species.
  releases <- vapply(arrows$k, function(k) {
    if (k == 0L) "release" else transitions[[k]]$store
  }, character(1))
  arrow_seed <- matrix(unlist(lapply(arrows$k, function(k) {
    if (k == 0L) rep(0, n_species) else
      outcome_seed(transitions[[k]]$outcome, n_species,
                   transitions[[k]]$name)
  })), nrow(arrows), n_species, byrow = TRUE)
  g <- list(nodes = nodes, arrows = arrows, P = P, J = J, mass = mass,
            produced = produced, dispersed = dispersed,
            offspring_production = as.numeric(J %*% produced),
            dispersed_output = as.numeric(J %*% dispersed),
            rain = rain, kept = kept, releasing = releasing,
            dispersed_share = coupling$dispersed,
            store_lifetime = coupling$store_lifetime,
            release_period = coupling$release_period, releases = releases,
            arrow_seed = arrow_seed,
            structure = graph_structure(nodes, arrows, built$merge),
            counts = counts, store_change = 0)
  if (releasing) {
    g$store_rule <- graph_store_rule(g)
    g$store_change <- graph_store_change(g$structure$starts, g$store_rule)
  }
  g
}

## The gain in each column of `C`, cumulative along a trajectory, with each
## interval weighted by the survival at its midpoint.
survival_weighted <- function(S, C) {
  apply(C, 2L, function(c) sum(interval_trapezia(c, S)))
}

midpoints <- function(x) {
  (utils::head(x, -1L) + utils::tail(x, -1L)) / 2
}

## The graph built breadth first from the root. Each start point that has a
## trajectory of its own is run; each start point that lies on another's
## trajectory reads that trajectory from where it joins. Along each, the
## hazards are evaluated and each transition occurs: to the root where that
## is exact, else at the recorded entries that bound its firing stretches,
## each leading to the start point its outcome makes there. That start point
## joins an existing trajectory at the recorded entry nearest its state
## (its start, or partway along) where that lies within merge_tolerance; is
## run as a new trajectory where it does not and is allowed one; and joins
## the nearest otherwise, which is a forced merge.
graph_build <- function(engines, finish, root, transitions, settings, kept) {
  nodes <- list(graph_node(parent = NA_integer_, k = NA_integer_,
                           source = NA_integer_, source_row = NA_integer_,
                           on = 1L, entry = 1L, transition = NA_character_,
                           firing_age = NA_real_, depth = 0L, weight = 1,
                           start = root, pe = engines(list(root))[[1L]]))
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
        merge <- graph_merge_scales(node$pe, node$census, settings$merge_on)
        node$descriptor <- graph_descriptor(node$pe, root, merge)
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
        to_root = graph_to_root(tr, held, length(root$store)))
    }
    for (k in seq_along(transitions)) {
      tr <- transitions[[k]]
      pik <- hz$pi[, k]
      if (!(sum(pik) > 0)) {
        next
      }
      if (graph_to_root(tr, held, length(root$store))) {
        occur(k, tr, seq_along(pik), 1, NA_integer_, sum(pik))
        next
      }
      for (g in firing_groups(pik, settings$firing_ages, census$age)) {
        for (e in seq_along(g$steps)) {
          occur(k, tr, g$rows, g$shares[[e]], g$steps[[e]],
                g$mass * g$shares[[e]])
        }
      }
    }
    end <- hz$S[[length(hz$S)]]
    if (end > 0) {
      occur(0L, list(name = "max_patch_lifetime", outcome = reset(),
                     store = "release"),
            integer(0), 1, nrow(census), end)
    }

    ## The start points those not yet probed make, begun together.
    key <- function(o) paste(node$on, node$entry + o$step - 1L, o$k, sep = ":")
    fresh <- Filter(function(o) !o$to_root, occurrences)
    fresh <- fresh[!duplicated(vapply(fresh, key, character(1)))]
    fresh <- Filter(function(o) is.null(probes[[key(o)]]), fresh)
    starts <- lapply(fresh, function(o) {
      patch_start_point(host$pe, o$outcome, o$store,
                        step = host$rows[[node$entry + o$step - 1L]],
                        transition = o$name)
    })
    children <- if (length(fresh) > 0L) {
      engines(starts, rep(list(list(node = host, index = node$on)),
                          length(fresh)))
    }
    made <- stats::setNames(Map(function(start, pe) {
      list(start = start, pe = pe)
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
      child <- made[[at_key]]$pe
      d <- graph_descriptor(child, start, merge)
      real <- which(vapply(nodes, function(nd) nd$on, integer(1)) ==
                      seq_along(nodes))
      at_start <- graph_distance(
        do.call(rbind, lapply(nodes[real], `[[`, "descriptor")), d, merge)
      best <- list(on = real[[which.min(at_start)]], row = 1L,
                   distance = min(at_start))
      if (all(start$release == 0) &&
          !(kept && identical(o$store, "release")) &&
          !is.null(points)) {
        along <- graph_distance(points$values, d, merge)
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
          firing_age = host$census$age[[row]], depth = node$depth + 1L,
          weight = weight, start = start, pe = child, descriptor = d)
        out <- list(to = to, distance = 0)
      } else if (best$row == 1L) {
        child$engine$discard()
        out <- list(to = best$on, distance = best$distance)
      } else {
        child$engine$discard()
        at <- paste(best$on, best$row, sep = ":")
        if (is.null(joined[[at]])) {
          on <- nodes[[best$on]]
          to <- length(nodes) + 1L
          nodes[[to]] <<- graph_node(
            parent = i, k = o$k, source = best$on, source_row = best$row,
            on = best$on, entry = best$row, transition = o$name,
            firing_age = host$census$age[[row]], depth = on$depth,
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
          from = i, to = 1L, transition = o$name, firing_age = NA_real_,
          k = o$k, step = NA_integer_, rows = o$rows, share = 1, distance = 0)
        next
      }
      row <- node$entry + o$step - 1L
      went <- place(o, row, node$weight * o$probability)
      arrows[[length(arrows) + 1L]] <- list(
        from = i, to = went$to, transition = o$name,
        firing_age = census$age[[o$step]], k = o$k, step = o$step,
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
graph_to_root <- function(tr, held, n) {
  identical(tr$outcome$type, "reset") &&
    !any(outcome_seed(tr$outcome, n, tr$name) > 0) &&
    (!held || identical(tr$store, "lose"))
}

## A start point. `on` is the start point whose trajectory it follows (itself
## where it has its own) and `entry` the recorded entry of that trajectory
## where it joins (1, its start, where it has its own). A start point with a
## trajectory of its own is made from the state at recorded entry
## `source_row` of trajectory `source`.
graph_node <- function(parent, k, source, source_row, on, entry, transition,
                       firing_age, depth, weight, start, pe = NULL,
                       descriptor = NULL) {
  list(parent = as.integer(parent), k = as.integer(k),
       source = as.integer(source), source_row = as.integer(source_row),
       on = as.integer(on), entry = as.integer(entry), transition = transition,
       firing_age = firing_age, depth = as.integer(depth), weight = weight,
       start = start, pe = pe, descriptor = descriptor)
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
      seed_store_decay(census$time, host$pe$seed$store_lifetime), 2L, shift,
      `*`)
  }
  node$census <- census
  node$hazards <- trajectory_hazards(census, transitions)
  node$pe <- host$pe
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
    ok <- ok & census$age > max(node$pe$seed$release_period) + engine_rain_edge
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
graph_rebuild <- function(engines, finish, root, transitions, structure,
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
               firing_age = sp$firing_age[[j]], depth = sp$depth[[j]],
               weight = sp$weight[[j]], start = seat(start, j))
  }
  ## The start points with trajectories of their own are run in waves, each
  ## of those whose source has been run, together.
  own <- which(sp$on == seq_len(n))
  done <- logical(n)
  source_done <- function() done[pmax(sp$source[own], 1L, na.rm = TRUE)]
  while (!all(done[own])) {
    wave <- own[!done[own] & (own == 1L | source_done())]
    froms <- vector("list", length(wave))
    begun <- lapply(seq_along(wave), function(w) {
      j <- wave[[w]]
      if (j == 1L) {
        return(root)
      }
      k <- sp$k[[j]]
      tr <- if (k == 0L) list(outcome = reset(), store = "release") else
        transitions[[k]]
      source <- nodes[[sp$source[[j]]]]
      froms[[w]] <<- list(node = source, index = sp$source[[j]])
      patch_start_point(source$pe, tr$outcome, tr$store,
                        step = source$rows[[sp$source_row[[j]]]],
                        transition = sp$transition[[j]])
    })
    made <- Map(node_at, wave, begun)
    pes <- engines(lapply(made, `[[`, "start"), froms)
    for (w in seq_along(wave)) {
      made[[w]]$pe <- pes[[w]]
    }
    made <- finish(made)
    for (w in seq_along(wave)) {
      j <- wave[[w]]
      ages <- made[[w]]$census$age
      if (length(ages) != length(structure$ages[[j]]) ||
          max(abs(ages - structure$ages[[j]])) > engine_time_tolerance) {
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
                    firing_age = column("firing_age"), k = column("k"),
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
                          firing_age = field("firing_age", numeric(1)),
                          depth = field("depth", integer(1)),
                          weight = field("weight", numeric(1)),
                          stringsAsFactors = FALSE),
       arrows = arrows[c("from", "to", "transition", "firing_age", "k", "step",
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
## between entries: the drop in survival over the interval, split by each
## transition's share of the cumulative hazard over it.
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
    H[, k] <- switch(hazard$kind,
      constant = ,
      weibull = hazard_cumulative(hazard, a),
      age = cumulative_by_interval(hazard, a),
      cumulative_trapezium(a, h[, k]))
  }
  S <- exp(-rowSums(H))
  dH <- matrix(diff(H), n - 1L, K)
  total <- rowSums(dH)
  share <- dH / ifelse(total > 0, total, 1)
  pi <- -diff(S) * share
  dimnames(pi) <- list(NULL, names)
  list(age = a, h = h, H = H, S = S, pi = pi)
}

## A hazard in age's cumulative hazard at each of `a`, integrated interval by
## interval.
cumulative_by_interval <- function(hazard, a) {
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

## A transition's firing ages along a trajectory: its probability in each
## interval, `pik`, cut into `K` consecutive stretches of equal probability.
## Each stretch occurs at the two recorded entries that bound the intervals
## in it holding probability (never the start point itself, so the first
## stretch is bounded below by the first entry after it), its probability
## shared between them so that the mean age at which it occurs is kept: the
## share at the upper entry is how far the stretch's mean firing age lies
## between the two. The intervals where the transition cannot occur, before
## its hazard starts or after it stops, fall into the first and last
## stretches but do not bound them: an entry there would place the
## transition where it has no hazard, and the start point it makes would be
## that of a stand at the wrong age. A stretch holding no probability is
## dropped.
firing_groups <- function(pik, K, age) {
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
graph_merge_scales <- function(pe, census, merge_on) {
  n <- pe$n_species
  i <- seq_len(n)
  if (is.null(merge_on)) {
    merge_on <- c(pe$engine$metrics, species_column("density", i),
                  species_column("store", i))
    if (length(pe$engine$metrics) == 0L) {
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
       release_floor = pe$rain * pe$seed$release_period)
}

## A start point as the merging distance reads it: its census at the first
## entry after it, on the merging columns, and the seed released into it.
graph_descriptor <- function(pe, start, merge) {
  row <- pe$engine$row(min(2L, pe$engine$rows))
  c(row[merge$columns], start$release)
}

## How far start points lie apart: the largest gap between each row of
## descriptors `a` and the descriptor `b`, as graph_distances() measures it.
graph_distance <- function(a, b, merge) {
  graph_distances(a, b, merge$scale, merge$release_floor)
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
  drop_rounding(J)
}

## Negative values within rounding of zero, of quantities that cannot be
## negative, set to zero.
drop_rounding <- function(x) {
  x[x < 0 & x > -1e-12 * max(abs(x))] <- 0
  x
}

## ---- seed held in the patch ----------------------------------------------------

## With seed held in the patch a seed arrives in the dispersed rain or in the
## release into a start point, and the net reproduction ratio is the dominant
## eigenvalue of the next-generation matrix over those arrivals. A start
## point's release is the store where it was made, with the seed the reset
## that made it brought in, and every patch entering it receives that
## release, as in the graph's solve, so that at a closed fixed point the
## residents' ratio is 1 to the fixed point's tolerance. Seed brought in
## arrives from outside, as the rain does, and is counted with it.
graph_attribute <- function(pe, lineage) {
  pe$lineage <- lineage
  pe$engine$attribute(vapply(lineage, `[[`, numeric(1), "t0"))
}

## The trajectories whose cohorts a start point inherits, the latest first.
graph_lineage <- function(start, from) {
  if (is.null(start$from)) {
    return(list())
  }
  pe <- from$node$pe
  c(list(list(index = from$index, t0 = pe$engine$t0)), pe$lineage)
}

## A trajectory's split seed output since its start point, per species, by
## census row, in the columns `arrivals`: "0" for the rain and the seed
## brought in, else the start point released into. `share` is the share of
## each start point's release brought in, a row per start point and a column
## per species.
graph_attribution <- function(pe, index, arrivals, share) {
  lineage <- c(index, vapply(pe$lineage, `[[`, numeric(1), "index"))
  own <- c("0", as.character(lineage))
  split <- pe$engine$attribution
  offspring <- pe$engine$census
  lapply(seq_len(pe$n_species), function(i) {
    A <- split_since_start(split[[i]], offspring[, species_column("offspring", i)],
                           i, pe$engine$t0)
    A <- attribute_brought(A, share[lineage, i])
    out <- matrix(0, nrow(A), length(arrivals), dimnames = list(NULL, arrivals))
    out[, own] <- A
    out
  })
}

## Each start point's store along its census had it started with none, and
## what a seed held at its start keeps there. `own(j, decay)` gives the first
## for a start point with a trajectory of its own; a start point on another's
## trajectory reads that trajectory from where it joins.
graph_store_columns <- function(nodes, own, lifetime) {
  decay <- lapply(nodes, function(nd) {
    seed_store_decay(nd$census$time, lifetime)[, 1L]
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
## `columns$base`. A patch leaving over a firing stretch brings the store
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
  carried <- drop_rounding(solve(diag(n) - carry[[1L]] / J, inflow[[1L]] / J))
  list(carried = carried,
       released = drop_rounding((inflow[[2L]] + carry[[2L]] %*% carried) / J))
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
graph_brought <- function(g) {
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
## a release arrives evenly over the release period (release_arrived()), and
## only into the patches still on the start point's trajectory, so it is
## weighted by survival as the graph weights what a trajectory gains, over
## the recorded entries and the release's end, where the cumulative hazard
## is read between the entries either side.
graph_brought_arrived <- function(g, brought) {
  for (j in which(rowSums(brought) > 0)) {
    hz <- g$nodes[[j]]$hazards
    H <- rowSums(hz$H)
    brought[j, ] <- brought[j, ] * vapply(g$release_period, function(period) {
      age <- sort(unique(c(hz$age, period)))
      S <- exp(-stats::approx(hz$age, H, age)$y)
      survival_weighted(S, cbind(release_arrived(age, 0, period)))
    }, numeric(1))
  }
  brought
}

## Each start point's store and release as its inflow brings them, one row per
## start point and one column per species, the release with the seed brought
## in, which is also given alone.
graph_store_rule <- function(g) {
  nodes <- g$nodes
  n <- length(nodes)
  by_species <- lapply(seq_along(g$rain), function(i) {
    own <- function(j, decay) {
      nd <- nodes[[j]]
      as.matrix(nd$census[[species_column("store", i)]] - nd$start$store[[i]] * decay)
    }
    graph_store_inflow(g, graph_store_columns(nodes, own,
                                              g$store_lifetime[[i]]))
  })
  take <- function(what) {
    matrix(vapply(by_species, function(x) x[[what]][, 1L], numeric(n)), n)
  }
  brought <- graph_brought(g)
  list(store = take("carried"), release = take("released") + brought,
       brought = brought)
}

## Start points' stores, releases and seed brought in (`s`) as the parts the
## stores settle on: the store, and the store's part of the release, the
## release less the seed brought in.
graph_store_parts <- function(s) {
  list(store = s$store, stored = s$release - s$brought)
}

## How far the start points' stores and releases lie from what their inflow
## brings, each relative to itself, down to a millionth of its species'
## largest. A release is measured by its store's part, on the stores' scale,
## and by the seed brought in, on its own, so that a store's release small
## beside the seed brought in with it settles to the tolerance too.
graph_store_change <- function(used, rule) {
  a <- c(graph_store_parts(used), list(brought = used$brought))
  b <- c(graph_store_parts(rule), list(brought = rule$brought))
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
## stores are settled by Anderson's acceleration of that iteration.
graph_settle <- function(solve, g, tolerance, max_iterations = 30L) {
  used <- list()
  brought <- list()
  for (it in seq_len(max_iterations)) {
    if (!(g$store_change >= tolerance)) {
      return(g)
    }
    used <- utils::tail(c(used, list(g$structure$starts)), 4L)
    brought <- utils::tail(c(brought, list(g$store_rule)), 4L)
    counts <- g$counts
    g <- solve(g$structure, graph_anderson(used, brought))
    g$counts <- g$counts + counts
  }
  if (g$store_change >= tolerance) {
    graph_unsettled(g, c(used, list(g$structure$starts)), max_iterations)
  }
  g
}

## A graph whose stores did not settle is no answer: an error of class
## "plant_graph_unsettled" naming the start point and species furthest from
## what its inflow brings and the values it took over the last runs, with
## the last run as the condition's `graph`.
graph_unsettled <- function(g, used, runs) {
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

## The next stores and releases from the last few used and brought, by
## Anderson's mixing: the combination of what they brought whose residuals,
## measured against each species' largest store, are smallest. A store
## cannot be negative, so a mixed one below zero is taken as zero. What is
## mixed is the stores and their parts of the releases; each release adds
## the seed the last inflow brought in.
graph_anderson <- function(used, brought) {
  newest <- brought[[length(brought)]]
  if (length(used) < 2L) {
    return(newest)
  }
  used <- lapply(used, graph_store_parts)
  brought <- lapply(brought, graph_store_parts)
  last <- brought[[length(brought)]]
  scale <- apply(do.call(pmax, c(last, used[[length(used)]])), 2L, max)
  scale <- ifelse(scale > 0, scale, 1)
  flat <- function(s) {
    unlist(lapply(s, function(m) sweep(m, 2L, scale, `/`)), use.names = FALSE)
  }
  x <- vapply(used, flat, numeric(length(flat(last))))
  y <- vapply(brought, flat, numeric(length(flat(last))))
  f <- y - x
  k <- ncol(f)
  gamma <- tryCatch(qr.solve(f[, -1L, drop = FALSE] - f[, -k, drop = FALSE],
                             f[, k]),
                    error = function(e) NULL)
  if (is.null(gamma)) {
    return(newest)
  }
  mixed <- y[, k] - (y[, -1L, drop = FALSE] - y[, -k, drop = FALSE]) %*% gamma
  mixed <- pmax(mixed, 0)
  n <- length(last$store)
  shape <- function(v) sweep(matrix(v, nrow(last$store)), 2L, scale, `*`)
  list(store = shape(mixed[seq_len(n)]),
       release = shape(mixed[-seq_len(n)]) + newest$brought,
       brought = newest$brought)
}

## Each species' net reproduction ratio: with all its seed dispersed, its
## seed output over the seed arriving from outside, its seed rain and the
## seed resets bring in that arrives. Each start point's release and seed
## brought in are those its trajectory was run with.
graph_ratios <- function(g) {
  starts <- graph_starts(g$nodes)
  brought <- starts$brought
  arriving <- g$rain + colSums(g$J * graph_brought_arrived(g, brought))
  plain <- vapply(seq_along(arriving), function(i) {
    arrival_ratio(g$offspring_production[[i]], NULL, arriving[[i]])
  }, numeric(1))
  if (!g$kept) {
    return(plain)
  }
  nodes <- g$nodes
  own <- which(vapply(nodes, `[[`, integer(1), "on") == seq_along(nodes))
  arrivals <- c("0", as.character(own))
  release <- starts$release
  ## A start point's release less the seed brought in is its store's.
  stored <- drop_rounding(release - brought)
  share <- ifelse(release > 0, brought / release, 0)
  attribution <- vector("list", length(nodes))
  for (j in own) {
    attribution[[j]] <- graph_attribution(nodes[[j]]$pe, j, arrivals, share)
  }
  vapply(seq_along(plain), function(i) {
    d <- g$dispersed_share[[i]]
    if (d == 1) {
      return(plain[[i]])
    }
    lifetime <- g$store_lifetime[[i]]
    own <- function(j, decay) {
      nd <- nodes[[j]]
      A <- attribution[[j]][[i]]
      seed_store_along(nd$pe$engine$census[, "time"], A, d,
                       lifetime)[nd$rows, , drop = FALSE]
    }
    inflow <- graph_store_inflow(g, graph_store_columns(nodes, own, lifetime))
    output <- Reduce(`+`, lapply(seq_along(nodes), function(n) {
      nd <- nodes[[n]]
      C <- attribution[[nd$on]][[i]][nd$rows, , drop = FALSE]
      g$J[[n]] * survival_weighted(nd$hazards$S, C)
    }))
    X <- which(stored[, i] > 0)
    cols <- c(1L, match(as.character(X), arrivals))
    arrival_ratio(d * output[cols], inflow$released[X, cols, drop = FALSE],
                  c(arriving[[i]], stored[X, i]))
  }, numeric(1))
}

## ---- the seed rain's fixed point ---------------------------------------------------

## The outer fixed point in the seed rain, per species: the rain at which the
## landscape's dispersed output equals it. Steps are taken in log seed rain,
## by the secant through the last two solves where that is a sound step, and
## otherwise by plain iteration (the rain set to the output).
graph_fixed_point <- function(sc, seed, settings, rain, threads,
                              record = character(0), max_iterations = 30L) {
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
      tryCatch(graph_solve(sc, seed, settings, rain, structure, threads,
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
      g <- graph_solve(sc, seed, settings, rain, threads = threads,
                       record = record)
    }
    counts <- counts + g$counts
    out <- g$dispersed_output
    if (any(!(out > 0))) {
      stop("Species ", paste(which(!(out > 0)), collapse = ", "), " disperse ",
           "no seed at a seed rain of ", paste(format(rain), collapse = ", "),
           ": they do not persist in this landscape", call. = FALSE)
    }
    change <- abs(out / rain - 1)
    rows[[it]] <- graph_fixed_point_rows(it, rain, g, change)
    structure <- g$structure
    starts <- g$store_rule
    used <- utils::tail(c(if (held) used, list(g$structure$starts)), 4L)
    if (max(change) < tolerance && g$store_change < tolerance) {
      converged <- TRUE
      break
    }
    x <- log(rain)
    f <- log(out) - x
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
    rain <- exp(x + step)
  }
  if (!converged && g$store_change >= tolerance) {
    graph_unsettled(g, used, max_iterations)
  }
  if (!converged) {
    warning("The graph's seed rain did not converge in ", max_iterations,
            " iterations: its ratio of output to rain is off by ",
            format(max(change), digits = 3), call. = FALSE)
  }
  list(graph = g, table = do.call(rbind, rows), converged = converged,
       counts = counts)
}

graph_fixed_point_rows <- function(iteration, rain, g, change) {
  n <- length(rain)
  data.frame(iteration = rep(as.integer(iteration), n),
             species = as.character(seq_len(n)), seed_rain = rain,
             offspring_production = g$offspring_production, change = change,
             stringsAsFactors = FALSE)
}

## ---- the result ------------------------------------------------------------------

new_trajectory_graph <- function(landscape, settings, g, fixed_point, cost,
                                 mutants = NULL, ratios = graph_ratios(g),
                                 record = character(0)) {
  nodes <- g$nodes
  n <- length(nodes)
  n_species <- length(g$rain)
  made <- g$structure$nodes
  store <- t(vapply(nodes, function(nd) as.numeric(nd$start$store),
                    numeric(n_species)))
  store <- matrix(store, n, n_species,
                  dimnames = list(NULL, species_column("store", seq_len(n_species))))
  start_points <- data.frame(
    start_point = seq_len(n), parent = made$parent,
    transition = made$transition, firing_age = made$firing_age,
    depth = made$depth, inflow = g$J, share = g$J * g$mass,
    residence = g$mass, trajectory = made$on,
    entry_age = vapply(nodes, function(nd) {
      nodes[[nd$on]]$census$age[[nd$entry]]
    }, numeric(1)), stringsAsFactors = FALSE)
  start_points <- cbind(start_points, as.data.frame(store))
  arrows <- g$arrows
  transitions <- data.frame(from = arrows$from, to = arrows$to,
                            transition = arrows$transition,
                            firing_age = arrows$firing_age,
                            probability = arrows$probability,
                            flux = g$J[arrows$from] * arrows$probability,
                            stringsAsFactors = FALSE)
  end <- arrows$k == 0L
  ## Patches sent to the nearest start point though further than the merging
  ## tolerance from it, because a new one would lie too deep or weigh too
  ## little.
  forced <- arrows$distance > settings$merge_tolerance
  runs <- lapply(seq_len(n), function(i) {
    if (nodes[[i]]$on == i) engine_plant_run(nodes[[i]]$pe, record) else NULL
  })
  trajectories <- lapply(nodes, function(nd) {
    list(run = runs[[nd$on]], census = nd$census, hazards = nd$hazards,
         start = nd$start, trajectory = nd$on)
  })
  structure(list(
    landscape = landscape, settings = settings, start_points = start_points,
    trajectories = trajectories, transitions = transitions, P = g$P,
    offspring_production = g$offspring_production,
    net_reproduction_ratios = ratios, seed_rain = g$rain,
    fixed_point = fixed_point,
    max_patch_lifetime_share = sum(transitions$flux[end]) / sum(g$J),
    forced_merge_share = sum(transitions$flux[forced]) / sum(g$J),
    mutants = mutants, method = "deterministic", cost = cost, record = record,
    arrows = arrows, structure = g$structure, kept = g$kept,
    releasing = g$releasing),
    class = "plant_trajectory_graph")
}

##' @export
##' @noRd
print.plant_trajectory_graph <- function(x, ...) {
  sc <- x$landscape$patches[[1L]]
  model <- extract_RcppR6_template_types(sc$p, "Parameters")[[1L]]
  n_species <- length(x$seed_rain)
  cat(sprintf(paste0("<plant_trajectory_graph> %s, %d species%s: %d start ",
                     "point(s), %d arrow(s), %d trajectory run(s)\n"),
              model, n_species,
              if (is.null(x$mutants)) "" else " with invaders",
              nrow(x$start_points), nrow(x$transitions),
              x$cost$trajectories))
  fp <- x$fixed_point
  rain <- if (isTRUE(fp$closed)) {
    sprintf("closed, %s after %d iteration(s)",
            if (isTRUE(fp$converged)) "converged" else "not converged",
            max(fp$table$iteration))
  } else {
    "prescribed"
  }
  cat("  seed_rain (", rain, "): ", format(x$seed_rain, digits = 4), "\n",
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
  n_species <- length(x$seed_rain)
  landscape <- data.frame(time = NA_real_,
                          species = as.character(seq_len(n_species)),
                          seed_rain = x$seed_rain,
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

##' Invaders across a trajectory graph
##'
##' The invaders are carried as residents at a vanishing seed rain in every
##' trajectory of the residents' graph, on its structure and at its seed rain,
##' so that cohorts alive at a transition that does not reset cross it with
##' the residents. Their invasion fitness is their seed output per unit of
##' landscape per year over their seed rain. It is computed again at half
##' that rain, and the result's \code{mutants$halved} is the relative change,
##' which should be negligible.
##' @noRd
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
  seed <- resident$landscape[["seed"]]
  check_invader_seed(seed)
  n_residents <- length(sc$p$strategies)
  n_invaders <- length(p$strategies)
  carried <- sc
  carried$p$strategies <- c(sc$p$strategies, p$strategies)
  times <- unique(sort(unlist(sc$p$node_schedule_times)))
  carried$p$node_schedule_times <- c(sc$p$node_schedule_times,
                                     rep(list(times), n_invaders))
  base <- graph_invader_share * mean(resident$seed_rain)
  invaders <- n_residents + seq_len(n_invaders)
  ## A reset that brings the residents seed brings the invaders none.
  transitions <- scenario_transitions(sc)
  if (any(vapply(transitions, function(tr) !is.null(tr$outcome$seed),
                 logical(1)))) {
    attr(carried$events, "transitions") <- lapply(transitions, function(tr) {
      if (!is.null(tr$outcome$seed)) {
        tr$outcome$seed <- c(tr$outcome$seed, rep(0, n_invaders))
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
    solve <- function(structure, starts) {
      graph_solve(carried, seed, resident$settings,
                  c(resident$seed_rain, rep(rate, n_invaders)), structure,
                  starts = starts)
    }
    graph_settle(solve, solve(resident$structure, starts),
                 resident$settings$tolerance)
  }
  started <- proc.time()[["elapsed"]]
  g <- solve_at(base)
  half <- solve_at(base / 2)
  ratios <- graph_ratios(g)
  fitness <- ratios[invaders]
  fitness_half <- graph_ratios(half)[invaders]
  res <- new_trajectory_graph(
    resident$landscape, resident$settings, g, resident$fixed_point,
    list(elapsed = proc.time()[["elapsed"]] - started,
         trajectories = g$counts[["trajectories"]] +
           half$counts[["trajectories"]],
         restarts = g$counts[["restarts"]] + half$counts[["restarts"]]),
    mutants = list(p = p, seed_rain = base,
                   halved = fitness_half / fitness - 1),
    ratios = ratios, record = resident$record)
  res$offspring_production <- g$offspring_production[invaders]
  res$net_reproduction_ratios <- fitness
  res$seed_rain <- rep(base, n_invaders)
  res$residents <- list(seed_rain = resident$seed_rain,
                        offspring_production =
                          g$offspring_production[seq_len(n_residents)])
  res
}
