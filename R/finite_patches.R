## Finite patches, uncoupled: a landscape whose patches do not interact during
## the run (each patch's dispersed seed rain prescribed, no flows), each patch
## on the patch engine through its own history of transitions. The patches are
## stepped exchange time by exchange time, each in turn, so that the transition
## times are drawn in one order whether a run is made in one call or continued,
## and a continued run is the run made in one call.

## The exchange times of a run from 0: whole multiples of `interval`, up to and
## including `until`.
exchange_times <- function(interval, until) {
  n <- round(until / interval)
  if (n < 1) {
    return(numeric(0))
  }
  interval * seq_len(n)
}

## `until` as finite patches take it: one time on the exchange grid, ahead of
## where the landscape stands.
check_finite_until <- function(until, interval, from_time) {
  if (!is.numeric(until) || length(until) != 1L || !is.finite(until)) {
    stop("`until` is one time", call. = FALSE)
  }
  k <- round(until / interval)
  if (k < 1 || !isTRUE(all.equal(until, interval * k, tolerance = 1e-12))) {
    stop("Finite patches stop at an exchange time, a whole multiple of the ",
         "interval (", format(interval), "); `until` is ", format(until),
         call. = FALSE)
  }
  until <- interval * k
  if (!(until > from_time)) {
    stop("The landscape stands at t = ", format(from_time), ", at or past ",
         "`until`", call. = FALSE)
  }
  until
}

## Whether a landscape is one that finite patches can run uncoupled, and if
## not, why not, by name.
check_uncoupled <- function(settings, from, refine_schedule, record) {
  check_finite_run(from, refine_schedule, record)
  if (settings$patch_threads > 1L) {
    stop("Uncoupled finite patches advance one patch at a time: their ",
         "census is read from R at every entry, so `patch_threads` above 1 ",
         "is not taken", call. = FALSE)
  }
  invisible(TRUE)
}

## What finite patches refuse whether or not their patches interact.
check_finite_run <- function(from, refine_schedule, record) {
  refuse <- function(...) stop(..., call. = FALSE)
  if (!is.null(from)) {
    refuse("Finite patches start on bare ground at time 0; continue a run ",
           "with run(res, until = ) rather than `from`")
  }
  if (isTRUE(refine_schedule)) {
    refuse("Finite patches do not refine their trajectories' schedules")
  }
  if ("states" %in% record) {
    refuse("Finite patches keep no states for a gradient (record = \"states\")")
  }
  unknown <- setdiff(record, c("steps", "states"))
  if (length(unknown) > 0L) {
    refuse("`record` takes \"steps\", not ",
           paste0("\"", unknown, "\"", collapse = ", "))
  }
  invisible(TRUE)
}

## Run a landscape as uncoupled finite patches from time 0 to `until`.
run_finite_patches <- function(x, settings, until, record, threads) {
  started <- proc.time()[["elapsed"]]
  setup <- finite_engines(x, settings, until, record, threads)
  for (pe in setup$engines) {
    patch_start(pe, 0)
  }
  advance_finite_patches(x, settings, finite_state(setup, record, started), 0,
                         setup$until)
}

## The patches of a finite-patches run, not yet started, each on an engine
## that stops at the exchange times its first trajectory reaches and keeps a
## ledger of its seed by arrival; their areas; and the time the run stops at,
## `until` or else the first patch's lifetime, on the exchange grid.
finite_engines <- function(x, settings, until, record, threads) {
  interval <- settings$interval
  lifetimes <- vapply(x$patches, function(sc) sc$p$max_patch_lifetime, numeric(1))
  if (is.null(until)) {
    until <- interval * max(1, round(lifetimes[[1L]] / interval))
  }
  until <- check_finite_until(until, interval, 0)
  engines <- lapply(names(x$patches), function(patch) {
    pe <- tryCatch(
      patch_engine(x$patches[[patch]], seed = x[["seed"]],
                   stops = exchange_times(interval, until + lifetimes[[patch]]),
                   name = patch, steps = "steps" %in% record,
                   threads = threads),
      error = function(e) stop(conditionMessage(e), call. = FALSE))
    pe$ledger <- arrival_ledger(pe$seed, pe$n_species, interval)
    pe
  })
  names(engines) <- names(x$patches)
  list(engines = engines, until = until)
}

## A finite-patches run's state once its patches have started: each patch's
## census row at the start, and no seed yet.
finite_state <- function(setup, record, started) {
  list(engines = setup$engines, record = record,
       census = lapply(setup$engines, function(pe) {
         list(first_census_row(patch_census(pe)))
       }),
       seed = lapply(setup$engines, function(pe) list()),
       elapsed = proc.time()[["elapsed"]] - started)
}

## The exchange times after `from` up to `until`, with every runner each patch
## starts from here on set to stop at the exchange times its span reaches.
finite_exchanges <- function(engines, interval, from, until) {
  for (pe in engines) {
    pe$engine$stops <- exchange_times(interval, until + pe$max_age)
  }
  times <- exchange_times(interval, until)
  times[times > from]
}

## Continue a finite-patches run to a later exchange time.
##' @export
##' @noRd
run.plant_landscape_run <- function(x, ..., until = NULL) {
  if (...length() > 0L) {
    stop("A landscape's run is continued with `until` alone", call. = FALSE)
  }
  if (is_finite_patches_run(x) && !is.null(x$mutants)) {
    stop("This is the invaders' result: continue the residents' run, then ",
         "run the invaders in it again", call. = FALSE)
  }
  state <- attr(x, "finite_patches", exact = TRUE)
  if (is.null(state)) {
    stop("A landscape run patch by patch is not continued; run the landscape ",
         "again, with as = finite_patches() for a run to continue",
         call. = FALSE)
  }
  if (!all(vapply(state$engines, engine_alive, logical(1)))) {
    stop("This result's runners are gone (a result read back with readRDS() ",
         "keeps its tables, not its runners): run the landscape again",
         call. = FALSE)
  }
  moved <- vapply(state$engines, function(pe) {
    !identical(pe$engine$time, x$time)
  }, logical(1))
  if (any(moved)) {
    stop("This result's patches have moved on since it was returned: use the ",
         "result of whatever moved them", call. = FALSE)
  }
  if (is.null(until)) {
    stop("A landscape's run is continued to a time: give `until`", call. = FALSE)
  }
  until <- check_finite_until(until, x$settings$interval, x$time)
  if (!is.null(state$coupled)) {
    return(advance_coupled_patches(x$landscape, x$settings, state, x$time,
                                   until))
  }
  advance_finite_patches(x$landscape, x$settings, state, x$time, until)
}

## Step every patch from `from` to `until`, exchange time by exchange time,
## recording each patch's census at every exchange time and its seed over
## every interval, and return the landscape's result.
advance_finite_patches <- function(land, settings, state, from, until) {
  started <- proc.time()[["elapsed"]]
  interval <- settings$interval
  times <- finite_exchanges(state$engines, interval, from, until)
  before <- lapply(state$engines, patch_seed_account)
  for (t in times) {
    for (patch in names(state$engines)) {
      pe <- state$engines[[patch]]
      out <- tryCatch(patch_advance(pe, t), error = function(e) {
        stop("Patch \"", patch, "\": ", conditionMessage(e), call. = FALSE)
      })
      k <- length(state$census[[patch]]) + 1L
      state$census[[patch]][[k]] <- if (identical(settings$census, "entries")) {
        census_rows(out$census)
      } else {
        first_census_row(out$census, t)
      }
      after <- patch_seed_account(pe)
      state$seed[[patch]][[k - 1L]] <- c(
        t, (after$arrived - before[[patch]]$arrived) / interval,
        (after$produced - before[[patch]]$produced) / interval,
        after$store, pe$rain)
      before[[patch]] <- after
    }
  }
  state$elapsed <- state$elapsed + proc.time()[["elapsed"]] - started
  new_finite_patches_run(land, settings, state, until)
}

## The census row a patch had on arrival at `time`, as a named vector: the
## first recorded there, before any transition at that instant started a
## trajectory.
first_census_row <- function(census, time = NULL) {
  census <- census[, setdiff(names(census), "trajectory"), drop = FALSE]
  i <- if (is.null(time)) 1L else which(census$time == time)[[1L]]
  unlist(census[i, , drop = FALSE])
}

## Every census row an advance recorded, as a matrix that binds with the rows
## first_census_row() gives.
census_rows <- function(census) {
  m <- as.matrix(census[, setdiff(names(census), "trajectory"), drop = FALSE])
  rownames(m) <- NULL
  m
}

## A patch's seed over each interval, as a data frame with one row per
## interval and species: the rows `advance_finite_patches()` keeps are the
## interval's end, then per species the seed arriving and produced (rates)
## and the store held, and the dispersed rain.
seed_rows <- function(rows, patch, n) {
  if (length(rows) == 0L) {
    return(NULL)
  }
  m <- do.call(rbind, rows)
  block <- function(k) as.vector(t(m[, 1L + (k - 1L) * n + seq_len(n), drop = FALSE]))
  data.frame(time = rep(m[, 1L], each = n), patch = patch,
             species = rep(as.character(seq_len(n)), nrow(m)),
             arriving = block(1L), produced = block(2L), store = block(3L),
             rain = block(4L), stringsAsFactors = FALSE)
}

## The result of a finite-patches run.
new_finite_patches_run <- function(land, settings, state, until) {
  engines <- state$engines
  ## Each trajectory's recipe, kept with the result so that invaders can ride
  ## the patches of a result read back from disk.
  if (is.null(state$coupled)) {
    for (pe in engines) {
      pe$recipes <- pe$engine$recipes_data
    }
  }
  share <- landscape_shares(land)
  patches <- lapply(engines, function(pe) engine_plant_run(pe, state$record))
  seed <- do.call(rbind, lapply(names(engines), function(patch) {
    seed_rows(state$seed[[patch]], patch, engines[[patch]]$n_species)
  }))
  rownames(seed) <- NULL
  state$landscape_rain <- seed$rain
  n_species <- max(vapply(engines, function(pe) pe$n_species, integer(1)))
  ledgers <- lapply(engines, function(pe) {
    if (is.null(pe$ledger)) NULL else ledger_now(pe)
  })
  scores <- window_scores(seed, settings, until, share, land, n_species,
                          ledgers)
  transitions <- do.call(rbind, lapply(names(engines), function(patch) {
    log <- patch_transitions(engines[[patch]])
    cbind(data.frame(patch = rep(patch, nrow(log)), stringsAsFactors = FALSE),
          log)
  }))
  rownames(transitions) <- NULL
  census <- do.call(rbind, lapply(names(engines), function(patch) {
    census_long(as.data.frame(do.call(rbind, state$census[[patch]])), "patch",
                patch)
  }))
  rownames(census) <- NULL
  res <- structure(list(
    landscape = land,
    patches = patches,
    transfers = empty_transfers(),
    offspring_production = scores$offspring_production,
    net_reproduction_ratios = scores$net_reproduction_ratios,
    mutants = NULL,
    method = "deterministic",
    time = until,
    complete = TRUE,
    seed_rain = scores$seed_rain,
    history = list(census = census, transitions = transitions,
                   seed = seed[c("time", "patch", "species", "arriving",
                                 "produced", "store")]),
    settings = settings,
    cost = list(elapsed = state$elapsed,
                patch_years = length(engines) * until,
                restarts = nrow(transitions))),
    class = "plant_landscape_run")
  attr(res, "finite_patches") <- state
  res
}

## Each patch's share of the landscape's area, named by patch.
landscape_shares <- function(land) {
  area <- landscape_area(land$patches, land$area)
  area / sum(area)
}

## Whether `res` is a run of finite patches, which keeps their history.
is_finite_patches_run <- function(res) {
  inherits(res, "plant_landscape_run") && !is.null(res[["history"]])
}

## The window the landscape's values are averaged over: as given, or the
## second half of the run, in either case on the exchange grid.
finite_window <- function(settings, until) {
  window <- settings$window %||% c(until / 2, until)
  interval <- settings$interval
  c(interval * ceiling(window[[1L]] / interval - 1e-9),
    interval * floor(window[[2L]] / interval + 1e-9))
}

## The landscape's values over the run's window, from a seed table and, with
## seed held in the patch, the patches' ledgers.
window_scores <- function(seed, settings, until, share, land, n_species,
                          ledgers = NULL) {
  window <- finite_window(settings, until)
  in_window <- seed$time > window[[1L]] & seed$time <= window[[2L]]
  finite_scores(seed[in_window, , drop = FALSE], share, land, n_species,
                ledgers, window)
}

## The landscape's values over the window, from the seed each patch received
## and produced in each interval of it. Seed produced per unit of the
## landscape's area per year is the patches' rates, each weighted by its share
## of the area; the dispersed seed rain likewise. With every seed dispersed, a
## patch's ratio of offspring to seed arriving, R_j, makes the next-generation
## matrix S diag(R), where a seed lands by the offspring flows (evenly by area
## where there are none); its dominant eigenvalue is the landscape's ratio,
## which with seed landing evenly is the patches' ratios weighted by their
## shares. With seed held in the patch the ratio is ledger_ratio()'s.
finite_scores <- function(seed, share, land, n_species, ledgers = NULL,
                          window = NULL) {
  none <- list(offspring_production = NULL, net_reproduction_ratios = NULL,
               seed_rain = NULL)
  if (nrow(seed) == 0L) {
    return(none)
  }
  patches <- names(share)
  dispersed <- seed_per_species(land[["seed"]], n_species)$dispersed
  per <- function(column, species) {
    rows <- seed[seed$species == species, , drop = FALSE]
    vapply(patches, function(p) mean(rows[[column]][rows$patch == p]), numeric(1))
  }
  out <- lapply(seq_len(n_species), function(i) {
    s <- as.character(i)
    produced <- per("produced", s)
    arriving <- per("arriving", s)
    ratio <- produced / arriving
    lands <- if (any(land$flows$type == "offspring")) {
      offspring_shares(land$flows, share)
    } else {
      matrix(share, length(patches), length(patches))
    }
    nrr <- if (dispersed[[i]] < 1) {
      ledger_ratio(ledgers, i, share, lands, window,
                   per("rain", s) * (window[[2L]] - window[[1L]]))
    } else if (all(is.finite(ratio))) {
      dominant_eigenvalue(lands %*% diag(ratio, length(patches)))
    } else {
      NA_real_
    }
    c(offspring_production = sum(share * produced),
      net_reproduction_ratios = nrr,
      seed_rain = sum(share * per("rain", s)))
  })
  out <- do.call(rbind, out)
  list(offspring_production = unname(out[, "offspring_production"]),
       net_reproduction_ratios = unname(out[, "net_reproduction_ratios"]),
       seed_rain = unname(out[, "seed_rain"]))
}

## ---- seed held in the patch --------------------------------------------------

## With seed held in the patch a seed arrives in a patch in the dispersed rain
## or in a release of the patch's store, and the net reproduction ratio is the
## dominant eigenvalue of the next-generation matrix over those arrivals, as
## the graph's is: the rain into each patch is one kind of arrival and each
## release another, a release's column the seed its cohorts gave. A patch's
## ledger keeps, per species that holds seed, the seed each trajectory
## produced and the store it held, split by the arrival that produced them:
## the rain ("0") or the release into trajectory j ("j", the patch's j-th),
## carried with the cohorts across a transition that does not reset; and
## each release, with what its store owed to each arrival.
arrival_ledger <- function(seed, n, interval) {
  kept <- which(seed$dispersed < 1)
  if (length(kept) == 0L) {
    return(NULL)
  }
  list(kept = kept, interval = interval, dispersed = seed$dispersed,
       lifetime = seed$store_lifetime,
       current = NULL, lineage = list(id = character(0), t0 = numeric(0)),
       species = lapply(seq_len(n), function(i) {
         list(carried = numeric(0), output = list(), events = list())
       }))
}

## A trajectory starting at `t0` as trajectory `id`, with the store and
## release `start` carries, resumed from the one before (`resumed`), whose
## cohorts it then inherits along with theirs.
ledger_open <- function(ledger, id, t0, store, release, resumed) {
  ledger$lineage <- if (resumed) {
    list(id = c(ledger$current$id, ledger$lineage$id),
         t0 = c(ledger$current$t0, ledger$lineage$t0))
  } else {
    list(id = character(0), t0 = numeric(0))
  }
  ledger$current <- list(id = id, t0 = t0)
  for (i in ledger$kept) {
    sp <- ledger$species[[i]]
    if (release[[i]] > 0) {
      sp$events[[length(sp$events) + 1L]] <-
        list(id = id, time = t0, amount = release[[i]], owed = sp$carried)
    }
    if (store[[i]] == 0) {
      sp$carried <- numeric(0)
    }
    ledger$species[[i]] <- sp
  }
  ledger
}

## The current trajectory entered in the ledger, from its rows at `time`:
## seed produced since its start (`produced`, a column per species), its
## split (`split`, per species, as the engine gives it) and the store held at
## its last row (`store`). Its cumulative split is kept at the rows the
## window can start or end at (the first, the last and the exchange times),
## and the store it leaves, split, is carried on.
ledger_close <- function(ledger, time, produced, split, store) {
  interval <- ledger$interval
  t0 <- ledger$current$t0
  ids <- c("0", ledger$current$id, ledger$lineage$id)
  n <- length(time)
  keep <- unique(c(1L, which(abs(time / interval - round(time / interval)) <=
                               engine_time_tolerance), n))
  for (i in ledger$kept) {
    sp <- ledger$species[[i]]
    A <- split_since_start(split[[i]], produced[, i], i, t0)
    colnames(A) <- ids
    sp$output[[length(sp$output) + 1L]] <- list(time = time[keep],
                                                cum = A[keep, , drop = FALSE])
    along <- seed_store_along(time, A, ledger$dispersed[[i]],
                              ledger$lifetime[[i]])[n, ]
    names(along) <- ids
    held <- add_named(sp$carried *
                        seed_store_decay(c(t0, time[[n]]), ledger$lifetime[[i]])[2L, 1L],
                      along)
    gap <- abs(sum(held) - store[[i]])
    if (!(gap <= 1e-8 * max(store[[i]], .Machine$double.xmin))) {
      stop("The split of species ", i, "'s store on the trajectory from t = ",
           format(t0), " by the arrivals that produced it misses the store by ",
           format(gap, digits = 3), " of ", format(store[[i]], digits = 3),
           call. = FALSE)
    }
    sp$carried <- held
    ledger$species[[i]] <- sp
  }
  ledger
}

add_named <- function(a, b) {
  ids <- union(names(a), names(b))
  out <- numeric(length(ids))
  names(out) <- ids
  out[names(a)] <- a
  out[names(b)] <- out[names(b)] + b
  out
}

## The patch's ledger with its current trajectory entered, as it stands.
ledger_now <- function(pe) {
  census <- pe$engine$census
  n <- pe$n_species
  ledger_close(pe$ledger, census[, "time"],
               census[, species_column("offspring", seq_len(n)), drop = FALSE],
               pe$engine$attribution,
               census[nrow(census), species_column("store", seq_len(n))])
}

## Before a patch starts a trajectory from `start`: the trajectory it was on
## enters its ledger, and the engine learns which trajectories the next one's
## cohorts come from.
ledger_next <- function(pe, start) {
  ledger <- pe$ledger
  if (pe$started) {
    ledger <- ledger_now(pe)
  }
  ledger <- ledger_open(ledger, as.character(pe$trajectory + 1L), start$time,
                        start$store, start$release, !is.null(start$from))
  pe$engine$attribute(ledger$lineage$t0)
  pe$ledger <- ledger
}

## Species i's net reproduction ratio from the patches' ledgers over `window`.
## The kinds of arrival are the rain into each patch, of which `rain` arrived
## per unit area, and each release before the window's end. A kind's column
## is, per seed that arrived by it, the seed its cohorts dispersed over the
## window and landing in each patch by `lands`, and what each later release
## owed to it. Every patch's values are per unit area, so each is weighted
## by its share of the area.
ledger_ratio <- function(ledgers, i, share, lands, window, rain) {
  n <- length(ledgers)
  sp <- lapply(ledgers, function(l) l$species[[i]])
  events <- lapply(sp, function(s) {
    Filter(function(e) e$time < window[[2L]], s$events)
  })
  offset <- n + c(0L, cumsum(lengths(events)))
  width <- offset[[n + 1L]]
  spread <- function(p, x) {
    v <- numeric(width)
    ids <- vapply(events[[p]], `[[`, character(1), "id")
    col <- ifelse(names(x) == "0", p, offset[[p]] + match(names(x), ids))
    v[col[!is.na(col)]] <- x[!is.na(col)]
    v
  }
  output <- t(vapply(seq_len(n), function(p) {
    share[[p]] * spread(p, window_output(sp[[p]]$output, window))
  }, numeric(width)))
  released <- do.call(rbind, unlist(lapply(seq_len(n), function(p) {
    lapply(events[[p]], function(e) share[[p]] * spread(p, e$owed))
  }), recursive = FALSE))
  arrived <- c(share * rain, unlist(lapply(seq_len(n), function(p) {
    share[[p]] * vapply(events[[p]], `[[`, numeric(1), "amount")
  })))
  if (!all(arrived > 0)) {
    return(NA_real_)
  }
  arrival_ratio(ledgers[[1L]]$dispersed[[i]] * lands %*% output,
                released, arrived)
}

## Seed produced over `window`, by the arrival that produced it, from the
## cumulative splits a ledger keeps.
window_output <- function(output, window) {
  total <- numeric(0)
  for (tr in output) {
    lo <- max(tr$time[[1L]], window[[1L]])
    hi <- min(tr$time[[length(tr$time)]], window[[2L]])
    if (!(hi > lo)) {
      next
    }
    row <- function(t) which(abs(tr$time - t) <= engine_time_tolerance)[[1L]]
    total <- add_named(total, tr$cum[row(hi), ] - tr$cum[row(lo), ])
  }
  total
}

## A patch's current trajectory as a plant_run: a copy of its runner, with
## the scenario that runner ran, and its recorded steps only where kept.
engine_plant_run <- function(pe, record) {
  solver <- pe$engine$runner("steps" %in% record)
  sc <- pe$scenario
  sc$p <- solver$parameters
  sc$events <- solver$events
  new_plant_run(solver, sc, intersect(record, "steps"))
}

## The long census of census_long() wide again: `patch`, `time`, `age`, then
## a column per metric, a per-species one named `<metric>_<species>`, each
## patch's rows in the order it recorded them.
census_wide <- function(census) {
  key <- ifelse(is.na(census$species), census$metric,
                paste0(census$metric, "_", census$species))
  by_patch <- split(seq_len(nrow(census)),
                    factor(census$patch, levels = unique(census$patch)))
  wide <- do.call(rbind, lapply(by_patch, function(i) {
    k <- key[i]
    first <- i[k == k[[1L]]]
    out <- data.frame(patch = census$patch[first], time = census$time[first],
                      age = census$age[first], stringsAsFactors = FALSE)
    for (column in unique(k)) {
      out[[column]] <- census$value[i[k == column]]
    }
    out
  }))
  rownames(wide) <- NULL
  wide
}

## The tables of a finite-patches run.
tidy_finite_patches <- function(x) {
  land <- x$landscape
  share <- landscape_shares(land)
  layout <- land[["layout"]]
  where <- if (is.null(layout)) NULL else
    lapply(names(share), function(p) which(layout == p, arr.ind = TRUE)[1L, ])
  seed <- x$history$seed
  rain <- attr(x, "finite_patches", exact = TRUE)$landscape_rain
  landscape <- do.call(rbind, lapply(split(seq_len(nrow(seed)),
                                           list(seed$time, seed$species),
                                           drop = TRUE), function(i) {
    rows <- seed[i, , drop = FALSE]
    w <- share[rows$patch]
    data.frame(time = rows$time[[1L]], species = rows$species[[1L]],
               seed_rain = sum(w * rain[i]),
               offspring_production = sum(w * rows$produced),
               stringsAsFactors = FALSE)
  }))
  landscape <- landscape[order(landscape$time, landscape$species), ]
  rownames(landscape) <- NULL
  list(census = x$history$census,
       events = x$history$transitions[c("patch", "time", "age", "transition",
                                        "outcome", "trajectory", "source")],
       seed = seed,
       landscape = landscape,
       patches = data.frame(
         patch = names(share), area = unname(share),
         row = if (is.null(where)) NA_integer_ else
           vapply(where, function(w) as.integer(w[[1L]]), integer(1)),
         col = if (is.null(where)) NA_integer_ else
           vapply(where, function(w) as.integer(w[[2L]]), integer(1)),
         stringsAsFactors = FALSE),
       cost = data.frame(solver = "patches", elapsed = x$cost$elapsed,
                         patch_years = x$cost$patch_years,
                         restarts = x$cost$restarts))
}

## ---- the outer fixed point ------------------------------------------------------

## The seed rain at which an uncoupled landscape's residents replace
## themselves: the dispersed rain b such that the landscape's dispersed output
## over the window, dispersed * offspring_production, is b again. Each step runs
## the landscape at the rain it has and moves the rain geometrically towards
## its output, b <- b^(1 - damping) * (dispersed * output)^damping. With `rng`
## the same random numbers are drawn at every step, so the transition times do
## not change between steps and the iteration settles.
finite_patches_fixed_point <- function(land, until, settings = finite_patches(),
                                       birth_rate = NULL, rng = NULL,
                                       damping = 0.5, tolerance = 1e-3,
                                       max_iterations = 30L) {
  if (!inherits(land, "plant_landscape")) {
    stop("The fixed point is of a landscape", call. = FALSE)
  }
  if (!is.null(land[["seed"]]) && isTRUE(land$seed$closed)) {
    stop("The fixed point runs the landscape at a prescribed seed rain: give ",
         "it seed_coupling(closed = FALSE), or no seed coupling", call. = FALSE)
  }
  n <- species_counts(land$patches)
  if (length(n) != 1L) {
    stop("The fixed point needs every patch to hold the same species",
         call. = FALSE)
  }
  if (is.null(birth_rate)) {
    birth_rate <- prescribed_rain(land$patches[[1L]]$p)
  }
  if (!is.numeric(birth_rate) || length(birth_rate) != n ||
      !all(is.finite(birth_rate)) || any(birth_rate <= 0)) {
    stop("`birth_rate` is one positive seed rain per species", call. = FALSE)
  }
  dispersed <- seed_per_species(land[["seed"]], n)$dispersed
  rows <- list()
  converged <- FALSE
  for (k in seq_len(max_iterations)) {
    if (!is.null(rng)) {
      set.seed(rng)
    }
    res <- run(at_seed_rain(land, birth_rate), as = settings, until = until)
    out <- dispersed * res$offspring_production
    change <- abs(out / birth_rate - 1)
    rows[[k]] <- data.frame(iteration = k, species = as.character(seq_len(n)),
                            seed_rain = birth_rate,
                            offspring_production = res$offspring_production,
                            change = change, stringsAsFactors = FALSE)
    if (all(change < tolerance)) {
      converged <- TRUE
      break
    }
    if (!all(out > 0)) {
      break
    }
    birth_rate <- birth_rate^(1 - damping) * out^damping
  }
  list(seed_rain = birth_rate, result = res,
       fixed_point = do.call(rbind, rows), converged = converged)
}

## The landscape with every patch's species at seed rain `birth_rate`.
at_seed_rain <- function(land, birth_rate) {
  land$patches <- lapply(land$patches, function(sc) {
    strategies <- sc$p$strategies
    for (i in seq_along(strategies)) {
      strategies[[i]]$birth_rate_y <- birth_rate[[i]]
      strategies[[i]]$is_variable_birth_rate <- FALSE
    }
    sc$p$strategies <- strategies
    sc
  })
  land
}

print_finite_patches <- function(x) {
  log <- x$history$transitions
  reached <- length(unique(log$patch[log$transition == "max_patch_lifetime"]))
  cat(sprintf(paste0("<plant_landscape_run> %d patch(es) as finite patches%s, ",
                     "at t = %g; %d transition(s); %d patch(es) reached ",
                     "max_patch_lifetime\n"),
              length(x$patches), if (is.null(x$mutants)) "" else ", invaded",
              x$time, nrow(log), reached))
  if (!is.null(x$offspring_production)) {
    window <- finite_window(x$settings, x$time)
    cat(sprintf("  over t in (%g, %g]: offspring_production %s; seed_rain %s; ",
                window[[1L]], window[[2L]],
                paste(format(x$offspring_production, digits = 4), collapse = " "),
                paste(format(x$seed_rain, digits = 4), collapse = " ")),
        "net_reproduction_ratios",
        paste(format(x$net_reproduction_ratios, digits = 4), collapse = " "), "\n")
  }
  invisible(x)
}

## ---- invaders ------------------------------------------------------------------

## Invaders against uncoupled finite patches ride each patch's history one
## trajectory at a time: its residents are run again from the trajectory's
## recipe, and the invaders run in the field that run records, which they do
## not move. They cross every transition with the residents, from their own
## state where it does not reset, and keep seed in the patch as the residents
## do. Their seed rain is their birth rate.
run_mutant_finite <- function(resident, p, constant) {
  refuse <- function(...) stop(..., call. = FALSE)
  state <- attr(resident, "finite_patches", exact = TRUE)
  if (!is.null(resident$mutants) || is.null(state$engines)) {
    refuse("`resident` must be the residents' run, as run() returns it")
  }
  if (isTRUE(constant)) {
    refuse("Invaders on finite patches read the field the residents ",
           "recorded; `constant` has no meaning for them")
  }
  if (!is.null(state$coupled)) {
    refuse("Invaders on finite patches whose patches interact are not ",
           "built: their seed rain would be their own output, exchanged ",
           "between patches as they run, and a run in a recorded field takes ",
           "its seed rain whole when it starts")
  }
  engines <- state$engines
  if (!inherits(p, "Parameters") ||
      !all(vapply(engines, function(pe) identical(class(p),
                                                  class(pe$scenario$p)),
                  logical(1)))) {
    refuse("The invaders are Parameters of the residents' model, as ",
           "add_mutant() builds them")
  }
  rate <- vapply(p$strategies, function(s) {
    if (isTRUE(s$is_variable_birth_rate)) NA_real_ else s$birth_rate_y[[1L]]
  }, numeric(1))
  if (length(rate) == 0L || anyNA(rate) || any(!(rate > 0))) {
    refuse("Each invader's seed rain is its birth rate, one positive number")
  }
  land <- resident$landscape
  check_invader_seed(land[["seed"]])
  m <- length(rate)
  coupling <- seed_per_species(land[["seed"]], m)
  p$fitness_weighting <- "none"
  started <- proc.time()[["elapsed"]]
  until <- resident$time
  exchanges <- sort(unique(resident$history$seed$time))
  engines <- lapply(engines, engine_to_ride)
  ledger <- arrival_ledger(coupling, m, resident$settings$interval)
  rides <- lapply(names(engines), function(patch) {
    tryCatch(ride_patch(engines[[patch]], p, rate, coupling, until, exchanges,
                        ledger),
             error = function(e) {
      refuse("Patch \"", patch, "\": ", conditionMessage(e))
    })
  })
  names(rides) <- names(engines)
  seed <- do.call(rbind, lapply(names(rides), function(patch) {
    seed_rows(rides[[patch]]$rows, patch, m)
  }))
  rownames(seed) <- NULL
  scores <- window_scores(seed, resident$settings, until,
                          landscape_shares(land), land, m,
                          lapply(rides, `[[`, "ledger"))
  out <- resident
  out$patches <- lapply(rides, `[[`, "run")
  out$offspring_production <- scores$offspring_production
  out$net_reproduction_ratios <- scores$net_reproduction_ratios
  out$seed_rain <- scores$seed_rain
  out$mutants <- p
  out$history$seed <- seed[names(resident$history$seed)]
  out$cost$elapsed <- proc.time()[["elapsed"]] - started
  attr(out, "finite_patches") <- list(landscape_rain = seed$rain)
  out
}

## A patch's engine for invaders to ride: its own, or, for a result read
## back from disk, whose engines are gone, a fresh one holding the recipes of
## its trajectories.
engine_to_ride <- function(pe) {
  if (engine_alive(pe)) {
    return(pe)
  }
  fresh <- patch_engine(pe$scenario, seed = pe$seed, name = pe$name)
  fresh$engine$load_recipes(pe$recipes)
  fresh
}

## The invaders through one patch's history up to `until`: their seed over
## each exchange interval, as rows for seed_rows(), and their run on the last
## trajectory. Each trajectory's residents are run again from its recipe and
## the invaders carried through it (the engine's ride()); their store is
## carried from row to row of each trajectory and released, or kept, as the
## transition that ends it does the residents'. With seed held in the patch
## their `ledger` is kept as the residents' is.
ride_patch <- function(pe, p, rate, coupling, until, exchanges, ledger) {
  m <- length(rate)
  produced <- arrived <- store <- rep(0, m)
  at <- list(c(0, produced, arrived, store))
  recipes <- pe$engine$recipes
  ridden <- FALSE
  for (k in which(recipes$t0 < until)) {
    t0 <- recipes$t0[[k]]
    end <- min(if (is.na(recipes$end[[k]])) until else recipes$end[[k]], until)
    if (!(end > t0)) {
      next
    }
    made_by <- recipes$transition[[k]]
    released <- !is.na(made_by) && (made_by == "max_patch_lifetime" ||
                                      named_transition(pe, made_by)$release_store)
    release <- if (released) store else rep(0, m)
    store <- store - release
    resumed <- ridden && recipes$resumed[[k]]
    if (!is.null(ledger)) {
      ledger <- ledger_open(ledger, as.character(k), t0, store, release, resumed)
    }
    wanted <- c(exchanges[exchanges > t0 & exchanges < end], end)
    out <- pe$engine$ride(k, end, p, rate, release, store, resumed, wanted,
                          coupling$dispersed, coupling$store_lifetime,
                          coupling$release_period,
                          if (is.null(ledger)) numeric(0) else ledger$lineage$t0)
    if (!is.null(ledger)) {
      ledger <- ledger_close(ledger, out$entries, out$produced_at_entries,
                             out$split, out$store[nrow(out$store), ])
    }
    ridden <- TRUE
    for (x in seq_along(wanted)) {
      at[[length(at) + 1L]] <- c(wanted[[x]], produced + out$produced[x, ],
                                 arrived + out$arrived[x, ], out$store[x, ])
    }
    last <- at[[length(at)]]
    produced <- last[1L + seq_len(m)]
    arrived <- last[1L + m + seq_len(m)]
    store <- last[1L + 2L * m + seq_len(m)]
  }
  at <- do.call(rbind, at)
  ## At a time one trajectory ends and the next starts, the two agree.
  at <- at[!duplicated(at[, 1L], fromLast = TRUE), , drop = FALSE]
  at <- at[match(c(0, exchanges), at[, 1L]), -1L, drop = FALSE]
  if (anyNA(at)) {
    stop("the invaders' runs do not reach every exchange time")
  }
  column <- function(k) at[, (k - 1L) * m + seq_len(m), drop = FALSE]
  rate_over <- function(x) diff(x) / diff(c(0, exchanges))
  arriving <- rate_over(column(2L))
  produced <- rate_over(column(1L))
  held <- column(3L)
  rows <- lapply(seq_along(exchanges), function(i) {
    c(exchanges[[i]], arriving[i, ], produced[i, ], held[i + 1L, ], rate)
  })
  runner <- pe$engine$ride_runner
  sc <- pe$scenario
  sc$p <- runner$parameters
  list(rows = rows, run = new_plant_run(runner, sc, character(0), mutants = p),
       ledger = ledger)
}
