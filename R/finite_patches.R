## Finite patches: a landscape whose patches do not interact during the run
## (each patch's seed rain prescribed, by seed_coupling(closed = FALSE), and no
## flows that pass anything during the run), each patch on the patch engine
## through its own history of transitions. The patches are stepped exchange
## time by exchange time, each in turn, so that the transition times are drawn
## in one order whether a run is made in one call or continued, and a
## continued run is the run made in one call.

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

## Whether a landscape is one that finite patches can run, and if not, why not,
## by name. Patches that exchange seed in lockstep (a closed seed coupling) are
## not built here: they are on the branch `landscape-910-parked-coupled`.
check_uncoupled <- function(x, from, refine_schedule, record) {
  if (isTRUE(x$seed$closed)) {
    stop("Finite patches are independent: each takes a prescribed seed rain ",
         "and passes no seed to the others. Give seed_coupling(closed = ",
         "FALSE). Patches that exchange seed in lockstep, under a closed seed ",
         "rain, are on the branch `landscape-910-parked-coupled`",
         call. = FALSE)
  }
  if (any(x$flows$type == "resource")) {
    stop("Finite patches take no resource flows between patches: they run ",
         "independently, and a flow that passes something during the run is ",
         "refused", call. = FALSE)
  }
  check_finite_run(from, refine_schedule, record)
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
  for (pe in engines) {
    pe$recipes <- pe$engine$recipes_data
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
      arrival_ratio(lands %*% diag(produced, length(patches)), NULL, arriving)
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
## each release, with what its store owed to each arrival. Seed a reset
## brings in arrives from outside, as the rain does: the share of a release
## it makes up is kept with it, and what it gave is the rain's.
arrival_ledger <- function(seed, n, interval) {
  kept <- which(seed$dispersed < 1)
  if (length(kept) == 0L) {
    return(NULL)
  }
  list(kept = kept, interval = interval, dispersed = seed$dispersed,
       lifetime = seed$store_lifetime,
       release_period = rep_len(seed$release_period, n),
       current = NULL, lineage = list(id = character(0), t0 = numeric(0)),
       species = lapply(seq_len(n), function(i) {
         list(carried = numeric(0), output = list(), events = list(),
              brought = list())
       }))
}

## A trajectory starting at `t0` as trajectory `id`, with the store and
## release `start` carries and the part of the release brought in from
## outside (`brought`), resumed from the one before (`resumed`), whose
## cohorts it then inherits along with theirs.
ledger_open <- function(ledger, id, t0, store, release, brought, resumed) {
  ledger$lineage <- if (resumed) {
    list(id = c(ledger$current$id, ledger$lineage$id),
         t0 = c(ledger$current$t0, ledger$lineage$t0))
  } else {
    list(id = character(0), t0 = numeric(0))
  }
  ledger$current <- list(id = id, t0 = t0)
  for (i in ledger$kept) {
    sp <- ledger$species[[i]]
    stored <- release[[i]] - brought[[i]]
    if (stored > 0) {
      sp$events[[length(sp$events) + 1L]] <-
        list(id = id, time = t0, amount = stored, owed = sp$carried)
    }
    if (brought[[i]] > 0) {
      sp$brought[[length(sp$brought) + 1L]] <-
        list(id = id, time = t0, amount = brought[[i]],
             share = brought[[i]] / release[[i]])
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
## the store it leaves, split, is carried on, and the seed brought in at its
## start is marked with where it ends, since none arrives after.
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
    shares <- vapply(sp$brought, `[[`, numeric(1), "share")
    names(shares) <- vapply(sp$brought, `[[`, character(1), "id")
    A <- attribute_brought(A, ifelse(ids[-1L] %in% names(shares),
                                     shares[ids[-1L]], 0))
    sp$brought <- lapply(sp$brought, function(b) {
      if (identical(b$id, ledger$current$id)) {
        b$end <- time[[n]]
      }
      b
    })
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
                        start$store, start$release, start$brought,
                        !is.null(start$from))
  pe$engine$attribute(ledger$lineage$t0)
  pe$ledger <- ledger
}

## Species i's net reproduction ratio from the patches' ledgers over `window`.
## The kinds of arrival are the arrivals from outside each patch, the rain,
## of which `rain` arrived per unit area, and the seed resets brought in
## that arrived over the window; and each release before the window's end. A
## kind's column is, per seed that arrived by it, the seed its cohorts
## dispersed over the window and landing in each patch by `lands`, and what
## each later release owed to it. Every patch's values are per unit area, so
## each is weighted by its share of the area.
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
  ## Seed brought in arrives over the release period from its reset, until
  ## the trajectory it was brought into ends. A store's release cut short
  ## by the next transition is counted whole, in its arrival and in its row
  ## alike: scaling a kind's row and its arrival by one factor leaves the
  ## dominant eigenvalue as it is.
  period <- ledgers[[1L]]$release_period[[i]]
  brought <- vapply(sp, function(s) {
    sum(vapply(s$brought, function(b) {
      b$amount * diff(release_arrived(pmin(window, b$end), b$time, period))
    }, numeric(1)))
  }, numeric(1))
  arrived <- c(share * (rain + brought), unlist(lapply(seq_len(n), function(p) {
    share[[p]] * vapply(events[[p]], `[[`, numeric(1), "amount")
  })))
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

print_finite_patches <- function(x) {
  log <- x$history$transitions
  reached <- length(unique(log$patch[log$transition == "max_patch_lifetime"]))
  cat(sprintf(paste0("<plant_landscape_run> %d patch(es) as finite patches, ",
                     "at t = %g; %d transition(s); %d patch(es) reached ",
                     "max_patch_lifetime\n"),
              length(x$patches), x$time, nrow(log), reached))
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
