## Trajectory graph: a prototype solver for a state-and-trajectory model.
## plant issue #910, https://github.com/traitecoevo/plant/issues/910
##
## NOT YET RUN. Drafted 3 December 2026 by Claude from a reading of plant
## `develop` (d3426cb, 30 Nov 2026), in a session with no R. Every call into
## plant below is to a function or field read in the source, but none has been
## executed. Expect to fix things on the first run; `README.md` lists what was
## checked by reading and what is assumed.
##
## The model. A landscape is many patches. A patch enters a NODE (a start
## state), then follows an EDGE (one deterministic plant run) until an EVENT
## moves it to another node. With a = time since entry, h(a) the summed event
## hazard on the edge and S(a) = exp(-int_0^a h), the stationary density of
## patches on the edge from node i is J_i S_i(a), and the inflows J solve
## J = t(P) J with P[i, j] = int h_ij(a) S_i(a) da.
##
## Seed output is scored from rates, not from each cohort's lifetime total: an
## edge is run with fitness_weighting = "none", so the patch's cumulative
## offspring production C_i(a) is unweighted, and the landscape's output per
## unit area and time is
##     sum_i J_i int S_i dC_i  /  sum_i J_i int S_i da.
## That is the same quantity plant's patch-age weighting gives for one node, and
## it does not care which cohort crossed which fork.

## ---- events ---------------------------------------------------------------

## An event type.
##   hazard(census)   rate per unit time at each recorded step of an edge. The
##                    census is a data frame with `age` (time since entry),
##                    `time` (the patch's clock), `height_max` and one
##                    `height_max_<i>` per species; see tg_census().
##   apply(state)     NULL for an event that forgets: the patch returns to the
##                    root node (bare ground) whatever it held. Otherwise a
##                    function that takes an exported patch state and returns
##                    it changed, usually by adding an event at state$time.
##   descriptor(patch) for an event that does not forget: a numeric vector
##                    describing the start state it leaves, computed from the
##                    patch as it stands before the event. Two start states
##                    merge into one node when their descriptors differ by no
##                    more than `merge_tol`. All zeros means bare ground.
tg_event <- function(name, hazard, apply = NULL, descriptor = NULL) {
  stopifnot(is.character(name), length(name) == 1L, is.function(hazard))
  if (is.null(apply) != is.null(descriptor)) {
    stop("An event that does not forget needs both `apply` and `descriptor`")
  }
  list(name = name, hazard = hazard, apply = apply, descriptor = descriptor)
}

## A fire that removes plants below `height` and leaves taller ones: plant's
## harvest over a size band, at the instant the state was exported. The
## deterministic solver needs the fraction below 1 (require_partial_harvests()).
tg_fire_below <- function(name, hazard, height, fraction = 0.999) {
  tg_event(
    name, hazard,
    apply = function(state) {
      burn <- plant::harvest(time = state$time, fraction = fraction,
                             size_min = 0, size_max = height)
      ## A resumed run takes its events from the state (resume_scenario()).
      state$events <- if (length(state$events$time) > 0L) {
        plant::events(state$events, burn)
      } else {
        plant::events(burn)
      }
      state
    },
    ## What survives: each species' tallest plant, if it stands above the flames.
    descriptor = function(patch) {
      vapply(patch$species, function(s) {
        if (s$height_max > height) s$height_max else 0
      }, numeric(1))
    })
}

## ---- one edge -------------------------------------------------------------

## What is read off a recorded patch at each step. Add columns here to give
## hazards and descriptors more to work with (leaf area, fuel, soil water).
tg_census <- function(history, entry_time) {
  do.call(rbind, lapply(seq_along(history), function(k) {
    patch <- history[[k]]
    h <- vapply(patch$species, function(s) s$height_max, numeric(1))
    names(h) <- paste0("height_max_", seq_along(h))
    data.frame(step = k, time = patch$time, age = patch$time - entry_time,
               height_max = patch$height_max, as.list(h))
  }))
}

## Cumulative offspring production of the patch at each step, one column per
## species. Unweighted, because the edge runs with fitness_weighting = "none".
tg_offspring <- function(history) {
  do.call(rbind, lapply(history, function(patch) patch$offspring_production))
}

## Run the edge that leaves a node. `state` is NULL for the root (an empty
## patch) or an exported patch state, already changed by the event that made it.
tg_run_edge <- function(p, state = NULL, env = NULL, ctrl = plant::control()) {
  p$fitness_weighting <- "none"
  sc <- plant::scenario(p, env = env, control = ctrl)
  res <- if (is.null(state)) {
    plant::run(sc, record = "steps")
  } else {
    plant::run(sc, from = state, record = "steps")
  }
  entry_time <- if (is.null(state)) 0 else state$time
  history <- res$solver$history
  census <- tg_census(history, entry_time)
  ## Steps before the entry time, if a resumed run records any, are not on this edge.
  keep <- census$age >= -1e-8
  list(run = res, census = census[keep, , drop = FALSE],
       offspring = tg_offspring(history)[keep, , drop = FALSE],
       entry_time = entry_time)
}

## ---- quadrature on an edge ------------------------------------------------

tg_cumtrapz <- function(x, y) {
  c(0, cumsum(diff(x) * (utils::head(y, -1) + utils::tail(y, -1)) / 2))
}
tg_trapz <- function(x, y) utils::tail(tg_cumtrapz(x, y), 1)

## Hazards and survival along an edge. Returns the hazard of each event at each
## step, the survival S, and for each event the probability a patch entering
## the node leaves by it, P_k = int h_k S da. What survives to the end of the
## run is `p_end`; it is sent to the root, as plant's patch-age weighting does
## by cutting the age distribution at max_patch_lifetime.
tg_edge_hazards <- function(edge, events) {
  a <- edge$census$age
  h <- vapply(events, function(e) {
    r <- e$hazard(edge$census)
    if (length(r) == 1L) r <- rep(r, length(a))
    stopifnot(length(r) == length(a), all(r >= 0))
    r
  }, numeric(length(a)))
  h <- matrix(h, nrow = length(a), dimnames = list(NULL, vapply(events, `[[`, "", "name")))
  S <- exp(-tg_cumtrapz(a, rowSums(h)))
  P <- apply(h, 2, function(hk) tg_trapz(a, hk * S))
  list(h = h, S = S, P = P, p_end = utils::tail(S, 1))
}

## K steps at which to fire event k: the midpoints, in probability, of K equal
## shares of its firing density h_k S. Each carries P_k / K.
tg_firing_steps <- function(a, hk, S, K) {
  cum <- tg_cumtrapz(a, hk * S)
  total <- utils::tail(cum, 1)
  if (!(total > 0)) return(integer(0))
  targets <- (seq_len(K) - 0.5) / K * total
  unique(vapply(targets, function(tg) which(cum >= tg)[1], integer(1)))
}

## ---- the graph ------------------------------------------------------------

## Build the graph breadth-first from the root, then solve it.
##   K           firing ages per event that does not forget, per edge
##   max_depth   forks deeper than this are sent to the nearest existing node
##   merge_tol   largest difference in descriptor for two start states to merge
##   prune       children carrying less than this share of the landscape's
##               inflow are sent to the nearest existing node, not run
tg_build <- function(p, events, env = NULL, ctrl = plant::control(),
                     K = 4, max_depth = 1, merge_tol = 0.5, prune = 1e-3,
                     verbose = TRUE) {
  n_spp <- length(p$strategies)
  root <- list(id = 1L, descriptor = rep(0, n_spp), state = NULL, depth = 0L,
               weight = 1)
  nodes <- list(root)
  flows <- data.frame(from = integer(0), to = integer(0), event = character(0),
                      P = numeric(0))
  nearest <- function(d) {
    dist <- vapply(nodes, function(n) max(abs(n$descriptor - d)), numeric(1))
    list(id = which.min(dist), dist = min(dist))
  }
  i <- 1L
  while (i <= length(nodes)) {
    node <- nodes[[i]]
    if (verbose) message("edge from node ", node$id, " (depth ", node$depth, ")")
    edge <- tg_run_edge(p, node$state, env, ctrl)
    hz <- tg_edge_hazards(edge, events)
    nodes[[i]]$edge <- edge
    nodes[[i]]$hazards <- hz
    ## What reaches the end of the run returns to the root.
    flows <- rbind(flows, data.frame(from = node$id, to = 1L, event = "(end of run)",
                                     P = hz$p_end))
    for (k in seq_along(events)) {
      e <- events[[k]]
      if (!(hz$P[[k]] > 0)) next
      if (is.null(e$apply)) {
        flows <- rbind(flows, data.frame(from = node$id, to = 1L, event = e$name,
                                         P = hz$P[[k]]))
        next
      }
      steps <- tg_firing_steps(edge$census$age, hz$h[, k], hz$S, K)
      share <- hz$P[[k]] / length(steps)
      for (s in steps) {
        ## census rows index edge$run's history by `step`
        step <- edge$census$step[s]
        patch <- edge$run$solver$history[[step]]
        d <- e$descriptor(patch)
        near <- nearest(d)
        w <- node$weight * share
        if (near$dist <= merge_tol || node$depth >= max_depth || w < prune) {
          to <- near$id
        } else {
          state <- e$apply(plant::export_patch_state(edge$run, step = step))
          to <- length(nodes) + 1L
          nodes[[to]] <- list(id = to, descriptor = d, state = state,
                              depth = node$depth + 1L, weight = w)
        }
        flows <- rbind(flows, data.frame(from = node$id, to = to, event = e$name,
                                         P = share))
      }
    }
    i <- i + 1L
  }
  tg_solve(nodes, flows)
}

## Inflows, patch mass and seed output from a built graph.
tg_solve <- function(nodes, flows) {
  n <- length(nodes)
  P <- matrix(0, n, n)
  for (r in seq_len(nrow(flows))) {
    P[flows$from[r], flows$to[r]] <- P[flows$from[r], flows$to[r]] + flows$P[r]
  }
  ## Each row is where a patch entering that node goes next; it must sum to one.
  rs <- rowSums(P)
  if (any(abs(rs - 1) > 1e-6)) {
    warning("Rows of P sum to ", paste(signif(rs, 6), collapse = ", "),
            "; renormalised. A large gap means the edge's steps are too coarse ",
            "for its hazards.")
  }
  P <- P / rs
  ev <- eigen(t(P))
  J <- Re(ev$vectors[, which.max(Re(ev$values))])
  J <- J / sum(J)

  per_node <- lapply(seq_len(n), function(i) {
    a <- nodes[[i]]$edge$census$age
    S <- nodes[[i]]$hazards$S
    C <- nodes[[i]]$edge$offspring
    ## int S dC on the recorded steps: mean S over each step times the step in C
    Sm <- (utils::head(S, -1) + utils::tail(S, -1)) / 2
    out <- colSums(Sm * (C[-1, , drop = FALSE] - C[-nrow(C), , drop = FALSE]))
    list(mass = J[i] * tg_trapz(a, S), output = J[i] * out)
  })
  mass <- vapply(per_node, `[[`, numeric(1), "mass")
  output <- Reduce(`+`, lapply(per_node, `[[`, "output"))
  structure(list(
    nodes = nodes, flows = flows, P = P, J = J,
    ## share of the landscape on each edge
    occupancy = mass / sum(mass),
    ## mean time a patch spends on the edge
    residence = mass / J,
    ## offspring produced per unit area and time, per species
    offspring_production = output / sum(mass)),
    class = "trajectory_graph")
}

print.trajectory_graph <- function(x, ...) {
  cat("<trajectory graph: ", length(x$nodes), " nodes, ", nrow(x$flows), " flows>\n", sep = "")
  print(data.frame(node = seq_along(x$nodes),
                   depth = vapply(x$nodes, `[[`, integer(1), "depth"),
                   inflow = signif(x$J, 4), occupancy = signif(x$occupancy, 4),
                   residence = signif(x$residence, 4)), row.names = FALSE)
  cat("offspring production: ", paste(signif(x$offspring_production, 6), collapse = ", "), "\n")
  invisible(x)
}

## ---- seed rain ------------------------------------------------------------

## The outer fixed point: birth rates at which each species' offspring
## production equals its birth rate. `make_p(birth_rate)` returns Parameters
## with those birth rates. Damped iteration; regnans has better solvers, and
## this is here only so the prototype closes.
tg_equilibrium <- function(make_p, events, birth_rate, ..., damping = 0.5,
                           tol = 1e-3, max_iter = 30, verbose = TRUE) {
  for (it in seq_len(max_iter)) {
    g <- tg_build(make_p(birth_rate), events, ..., verbose = FALSE)
    new <- g$offspring_production
    change <- max(abs(new - birth_rate) / pmax(birth_rate, 1e-8))
    if (verbose) message(sprintf("iteration %d: birth rate %s, change %.3g", it,
                                 paste(signif(new, 5), collapse = ", "), change))
    birth_rate <- (1 - damping) * birth_rate + damping * new
    if (change < tol) break
  }
  g$birth_rate <- birth_rate
  g$converged <- change < tol
  g
}
