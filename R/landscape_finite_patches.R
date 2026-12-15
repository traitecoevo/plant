## Finite patches: a landscape whose patches do not interact during the run
## (each patch's seed rain prescribed, by offspring_dispersal(arrivals =
## "prescribed"), and no flows that pass anything during the run), each patch on
## the landscape patch runner through its own history of transitions. The
## patches are stepped census time by census time, each in turn, so that the
## transition times are drawn in one order whether a run is made in one call or
## continued, and a continued run is the run made in one call.

## The census times of a run from 0: whole multiples of `interval`, up to and
## including `until`.
interval_census_times <- function(interval, until) {
  n <- round(until / interval)
  if (n < 1) {
    return(numeric(0))
  }
  interval * seq_len(n)
}

## `until` as finite patches take it: one time on the census grid, ahead of
## where the landscape stands.
check_finite_until <- function(until, interval, from_time) {
  if (!is.numeric(until) || length(until) != 1L || !is.finite(until)) {
    stop("`until` is one time", call. = FALSE)
  }
  k <- round(until / interval)
  if (k < 1 || !isTRUE(all.equal(until, interval * k, tolerance = 1e-12))) {
    stop("Finite patches stop at a census time, a whole multiple of the ",
         "census interval (", format(interval), "); `until` is ", format(until),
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
## by name. Patches that pass offspring to each other during the run (a closed
## seed rain) are not built.
check_independent <- function(x, from, refine_schedule, record) {
  if (closed_arrivals(x[["dispersal"]])) {
    stop("Finite patches are independent: each takes a prescribed seed rain ",
         "and passes no offspring to the others. Give ",
         "offspring_dispersal(arrivals = \"prescribed\"); patches that pass ",
         "offspring to each other during the run are not built",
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
  setup <- finite_patch_runners(x, settings, until, record, threads)
  for (lpr in setup$patch_runners) {
    patch_start(lpr, 0)
  }
  advance_finite_patches(x, settings, finite_state(setup, record, started), 0,
                         setup$until)
}

## The patches of a finite-patches run, not yet started, each on a patch runner
## that stops at the census times its first trajectory reaches; their areas;
## and the time the run stops at,
## `until` or else the first patch's lifetime, on the census grid.
finite_patch_runners <- function(x, settings, until, record, threads) {
  interval <- settings$census_interval
  lifetimes <- vapply(x$patches, function(sc) sc$p$max_patch_lifetime, numeric(1))
  if (is.null(until)) {
    until <- interval * max(1, round(lifetimes[[1L]] / interval))
  }
  until <- check_finite_until(until, interval, 0)
  patch_runners <- lapply(names(x$patches), function(patch) {
    lpr <- tryCatch(
      landscape_patch_runner(
        x$patches[[patch]], dispersal = x[["dispersal"]],
        stops = interval_census_times(interval, until + lifetimes[[patch]]),
        name = patch, keep_steps = "steps" %in% record, threads = threads),
      error = function(e) stop(conditionMessage(e), call. = FALSE))
    lpr
  })
  names(patch_runners) <- names(x$patches)
  list(patch_runners = patch_runners, until = until)
}

## A finite-patches run's state once its patches have started: each patch's
## census row at the start, and no seed yet.
finite_state <- function(setup, record, started) {
  list(patch_runners = setup$patch_runners, record = record,
       census = lapply(setup$patch_runners, function(lpr) {
         list(first_census_row(patch_census(lpr)))
       }),
       offspring = lapply(setup$patch_runners, function(lpr) list()),
       elapsed = proc.time()[["elapsed"]] - started)
}

## The census times after `from` up to `until`, with every runner each patch
## starts from here on set to stop at the census times its span reaches.
finite_census_times <- function(patch_runners, interval, from, until) {
  for (lpr in patch_runners) {
    lpr$cpp$stops <- interval_census_times(interval, until + lpr$max_age)
  }
  times <- interval_census_times(interval, until)
  times[times > from]
}

## Continue a finite-patches run to a later census time.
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
  if (!all(vapply(state$patch_runners, patch_runner_alive, logical(1)))) {
    stop("This result's runners are gone (a result read back with readRDS() ",
         "keeps its tables, not its runners): run the landscape again",
         call. = FALSE)
  }
  moved <- vapply(state$patch_runners, function(lpr) {
    !identical(lpr$cpp$time, x$time)
  }, logical(1))
  if (any(moved)) {
    stop("This result's patches have moved on since it was returned: use the ",
         "result of whatever moved them", call. = FALSE)
  }
  if (is.null(until)) {
    stop("A landscape's run is continued to a time: give `until`", call. = FALSE)
  }
  until <- check_finite_until(until, x$settings$census_interval, x$time)
  advance_finite_patches(x$landscape, x$settings, state, x$time, until)
}

## Step every patch from `from` to `until`, census time by census time,
## recording each patch's census at every census time and its seed over
## every interval, and return the landscape's result.
advance_finite_patches <- function(land, settings, state, from, until) {
  started <- proc.time()[["elapsed"]]
  interval <- settings$census_interval
  times <- finite_census_times(state$patch_runners, interval, from, until)
  before <- lapply(state$patch_runners, patch_seed_account)
  for (t in times) {
    for (patch in names(state$patch_runners)) {
      lpr <- state$patch_runners[[patch]]
      out <- tryCatch(patch_advance(lpr, t), error = function(e) {
        stop("Patch \"", patch, "\": ", conditionMessage(e), call. = FALSE)
      })
      k <- length(state$census[[patch]]) + 1L
      state$census[[patch]][[k]] <- if (identical(settings$census, "entries")) {
        census_rows(out$census)
      } else {
        first_census_row(out$census, t)
      }
      after <- patch_seed_account(lpr)
      state$offspring[[patch]][[k - 1L]] <- c(
        t, (after$arrived - before[[patch]]$arrived) / interval,
        (after$produced - before[[patch]]$produced) / interval,
        after$store, lpr$birth_rate)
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
offspring_rows <- function(rows, patch, n) {
  if (length(rows) == 0L) {
    return(NULL)
  }
  m <- do.call(rbind, rows)
  block <- function(k) as.vector(t(m[, 1L + (k - 1L) * n + seq_len(n), drop = FALSE]))
  data.frame(time = rep(m[, 1L], each = n), patch = patch,
             species = rep(as.character(seq_len(n)), nrow(m)),
             arriving = block(1L), produced = block(2L), store = block(3L),
             birth_rate = block(4L), stringsAsFactors = FALSE)
}

## The result of a finite-patches run.
new_finite_patches_run <- function(land, settings, state, until) {
  patch_runners <- state$patch_runners
  share <- landscape_shares(land)
  patches <- lapply(patch_runners, patch_runner_plant_run, state$record)
  offspring <- do.call(rbind, lapply(names(patch_runners), function(patch) {
    offspring_rows(state$offspring[[patch]], patch,
                   patch_runners[[patch]]$n_species)
  }))
  rownames(offspring) <- NULL
  state$landscape_birth_rate <- offspring$birth_rate
  n_species <- max(vapply(patch_runners, `[[`, integer(1), "n_species"))
  scores <- window_scores(offspring, settings, until, share, land, n_species)
  transitions <- do.call(rbind, lapply(names(patch_runners), function(patch) {
    log <- patch_transitions(patch_runners[[patch]])
    cbind(data.frame(patch = rep(patch, nrow(log)), stringsAsFactors = FALSE),
          log)
  }))
  rownames(transitions) <- NULL
  census <- do.call(rbind, lapply(names(patch_runners), function(patch) {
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
    birth_rate = scores$birth_rate,
    history = list(census = census, transitions = transitions,
                   offspring = offspring[c("time", "patch", "species",
                                           "arriving", "produced", "store")]),
    settings = settings,
    cost = list(elapsed = state$elapsed,
                patch_years = length(patch_runners) * until,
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
## second half of the run, in either case on the census grid.
finite_window <- function(settings, until) {
  window <- settings$window %||% c(until / 2, until)
  interval <- settings$census_interval
  c(interval * ceiling(window[[1L]] / interval - 1e-9),
    interval * floor(window[[2L]] / interval + 1e-9))
}

## The landscape's values over the run's window, from a seed table.
window_scores <- function(offspring, settings, until, share, land, n_species) {
  window <- finite_window(settings, until)
  in_window <- offspring$time > window[[1L]] & offspring$time <= window[[2L]]
  finite_scores(offspring[in_window, , drop = FALSE], share, land, n_species)
}

## The landscape's values over the window, from the seed each patch received
## and produced in each interval of it. Seed produced per unit of the
## landscape's area per year is the patches' rates, each weighted by its share
## of the area; the dispersed seed rain likewise. With every seed dispersed, a
## patch's ratio of offspring to seed arriving, R_j, makes the next-generation
## matrix S diag(R), where a seed lands by the offspring flows (evenly by area
## where there are none); its dominant eigenvalue is the landscape's ratio,
## which with seed landing evenly is the patches' ratios weighted by their
## shares. A species that holds seed in the patch (dispersing less than all
## of it) has no ratio, NA: with a store the ratio is the eigenvalue over the
## arrivals that produced the seed, which is not built.
finite_scores <- function(offspring, share, land, n_species) {
  none <- list(offspring_production = NULL, net_reproduction_ratios = NULL,
               birth_rate = NULL)
  if (nrow(offspring) == 0L) {
    return(none)
  }
  patches <- names(share)
  dispersed <- dispersal_per_species(land[["dispersal"]], n_species)$dispersed
  per <- function(column, species) {
    rows <- offspring[offspring$species == species, , drop = FALSE]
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
      NA_real_
    } else if (all(is.finite(ratio))) {
      dominant_eigenvalue(lands %*% diag(ratio, length(patches)))
    } else {
      arrival_ratio(lands %*% diag(produced, length(patches)), NULL, arriving)
    }
    c(offspring_production = sum(share * produced),
      net_reproduction_ratios = nrr,
      birth_rate = sum(share * per("birth_rate", s)))
  })
  out <- do.call(rbind, out)
  list(offspring_production = unname(out[, "offspring_production"]),
       net_reproduction_ratios = unname(out[, "net_reproduction_ratios"]),
       birth_rate = unname(out[, "birth_rate"]))
}

## A patch's current trajectory as a plant_run: a copy of its runner, with
## the scenario that runner ran, and its recorded steps only where kept.
patch_runner_plant_run <- function(lpr, record) {
  solver <- lpr$cpp$runner("steps" %in% record)
  sc <- lpr$scenario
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
  offspring <- x$history$offspring
  birth_rate <- attr(x, "finite_patches", exact = TRUE)$landscape_birth_rate
  landscape <- do.call(rbind, lapply(split(seq_len(nrow(offspring)),
                                           list(offspring$time,
                                                offspring$species),
                                           drop = TRUE), function(i) {
    rows <- offspring[i, , drop = FALSE]
    w <- share[rows$patch]
    data.frame(time = rows$time[[1L]], species = rows$species[[1L]],
               birth_rate = sum(w * birth_rate[i]),
               offspring_production = sum(w * rows$produced),
               stringsAsFactors = FALSE)
  }))
  landscape <- landscape[order(landscape$time, landscape$species), ]
  rownames(landscape) <- NULL
  list(census = x$history$census,
       events = x$history$transitions[c("patch", "time", "age", "transition",
                                        "outcome", "trajectory")],
       offspring = offspring,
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
  cat(sprintf(paste0("<plant_landscape_run> %d patch(es) as finite patches%s, ",
                     "at t = %g; %d transition(s); %d patch(es) reached ",
                     "max_patch_lifetime\n"),
              length(x$patches), if (is.null(x$mutants)) "" else ", invaded",
              x$time, nrow(log), reached))
  if (!is.null(x$offspring_production)) {
    window <- finite_window(x$settings, x$time)
    cat(sprintf(paste0("  over t in (%g, %g]: offspring_production %s; ",
                       "birth_rate %s; "),
                window[[1L]], window[[2L]],
                paste(format(x$offspring_production, digits = 4), collapse = " "),
                paste(format(x$birth_rate, digits = 4), collapse = " ")),
        "net_reproduction_ratios",
        paste(format(x$net_reproduction_ratios, digits = 4), collapse = " "), "\n")
  }
  invisible(x)
}

## ---- invaders ------------------------------------------------------------------

## Invaders against finite patches follow each patch's history one trajectory
## at a time: its residents are run again from the trajectory's recipe, and
## the invaders run in the field that run records, which they do not move.
## They cross every transition with the residents, carried on from their own
## state where it does not reset, and take none of the offspring a reset
## brings in. Their seed rain is their birth rate, and their fitness is their
## net reproduction ratio over the residents' window, as the residents' is.
run_mutant_finite <- function(resident, p, constant) {
  refuse <- function(...) stop(..., call. = FALSE)
  state <- attr(resident, "finite_patches", exact = TRUE)
  if (!is.null(resident$mutants) || is.null(state$patch_runners)) {
    refuse("`resident` must be the residents' run, as run() returns it")
  }
  if (isTRUE(constant)) {
    refuse("Invaders on finite patches read the field the residents ",
           "recorded; `constant` has no meaning for them")
  }
  patch_runners <- state$patch_runners
  if (!all(vapply(patch_runners, patch_runner_alive, logical(1)))) {
    refuse("This result's runners are gone (a result read back with ",
           "readRDS() keeps its tables, not its runners): run the landscape ",
           "again")
  }
  if (!inherits(p, "Parameters") ||
      !all(vapply(patch_runners, function(lpr) {
        identical(class(p), class(lpr$scenario$p))
      }, logical(1)))) {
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
  check_invader_dispersal(land[["dispersal"]])
  m <- length(rate)
  ## The invaders' strategies under each patch's own Parameters.
  each <- lapply(patch_runners, function(lpr) {
    ret <- invaders_in(lpr$scenario$p, p)
    ret$fitness_weighting <- "none"
    ret
  })
  started <- proc.time()[["elapsed"]]
  until <- resident$time
  census_times <- sort(unique(resident$history$offspring$time))
  invaded <- lapply(names(patch_runners), function(patch) {
    tryCatch(invade_patch(patch_runners[[patch]], each[[patch]], rate, until,
                          census_times),
             error = function(e) {
      refuse("Patch \"", patch, "\": ", conditionMessage(e))
    })
  })
  names(invaded) <- names(patch_runners)
  offspring <- do.call(rbind, lapply(names(invaded), function(patch) {
    offspring_rows(invaded[[patch]]$rows, patch, m)
  }))
  rownames(offspring) <- NULL
  scores <- window_scores(offspring, resident$settings, until,
                          landscape_shares(land), land, m)
  out <- resident
  out$patches <- lapply(invaded, `[[`, "run")
  out$offspring_production <- scores$offspring_production
  out$net_reproduction_ratios <- scores$net_reproduction_ratios
  out$birth_rate <- scores$birth_rate
  out$history$offspring <- offspring[names(resident$history$offspring)]
  out$cost$elapsed <- proc.time()[["elapsed"]] - started
  out$mutants <- p
  attr(out, "finite_patches") <- list(landscape_birth_rate = offspring$birth_rate)
  out
}

## The invaders through one patch's history up to `until`: their seed over
## each census interval, as rows for offspring_rows(), and their run on the
## last trajectory. The transition log says where each trajectory after the
## first starts.
invade_patch <- function(lpr, p, rate, until, census_times) {
  log <- patch_transitions(lpr)
  starts <- c(0, log$time)
  ends <- c(log$time, until)
  trajectory <- c(1L, log$trajectory)
  m <- length(rate)
  produced <- rep(0, m)
  at <- list(c(0, produced))
  for (j in seq_along(starts)) {
    t0 <- starts[[j]]
    end <- min(ends[[j]], until)
    if (!(end > t0)) {
      next
    }
    wanted <- c(census_times[census_times > t0 & census_times < end], end)
    out <- lpr$cpp$invade(trajectory[[j]], end, p, wanted)
    for (x in seq_along(wanted)) {
      at[[length(at) + 1L]] <- c(wanted[[x]], produced + out[x, ])
    }
    produced <- produced + out[nrow(out), ]
  }
  at <- do.call(rbind, at)
  at <- at[match(c(0, census_times), at[, 1L]), -1L, drop = FALSE]
  if (anyNA(at)) {
    stop("the invaders' runs do not reach every census time")
  }
  interval <- diff(c(0, census_times))
  made <- diff(at) / interval
  rows <- lapply(seq_along(census_times), function(i) {
    c(census_times[[i]], rate, made[i, ], rep(0, m), rate)
  })
  solver <- lpr$cpp$invaders
  sc <- lpr$scenario
  sc$p <- solver$parameters
  sc$events <- solver$events
  list(rows = rows, run = new_plant_run(solver, sc, character(0),
                                        mutants = p))
}
