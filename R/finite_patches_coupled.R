## Finite patches, coupled: the lockstep loop. The patches of a landscape run
## side by side on one calendar clock and exchange seed every `interval`
## years. At each exchange time the dispersed share of every patch's seed
## output over the interval just ended lands by the offspring flows (evenly by
## area where there are none), passes through each patch's pool in the soil,
## and becomes the patch's seed rain over the next interval, set by extending
## its runner; the rest of its output has joined its store. A transition that
## a flow carries spreads at the exchange. Then every patch is advanced to the
## next exchange together, on `patch_threads` threads, except a patch with a
## drawn transition or the end of its trajectory inside the interval, which is
## stepped to each in turn on R's thread. Every random number is drawn on R's
## thread in one order, so a run does not depend on `patch_threads`, and a
## run continued with run(res, until = ) is the run made in one call.

## Whether a landscape's patches interact during the run: the seed rain is
## the landscape's own, or flows join the patches.
coupled_landscape <- function(x) {
  (!is.null(x[["seed"]]) && isTRUE(x$seed$closed)) || nrow(x$flows) > 0L
}

## Whether a landscape whose patches interact is one the lockstep loop can
## run, and if not, why not, by name.
check_coupled <- function(x, settings, from, refine_schedule, record) {
  refuse <- function(...) stop(..., call. = FALSE)
  check_finite_run(from, refine_schedule, record)
  if (any(x$flows$type == "resource")) {
    refuse("Finite patches whose patches interact take offspring and ",
           "transition flows, not resource flows")
  }
  if (identical(settings$census, "entries")) {
    refuse("Finite patches whose patches interact record the census at ",
           "exchange times; census = \"entries\" is for patches that do not ",
           "interact")
  }
  if ("steps" %in% record && settings$patch_threads > 1L) {
    refuse("record = \"steps\" keeps every step of each patch, which a patch ",
           "advanced off R's thread cannot do: give patch_threads = 1")
  }
  n <- species_counts(x$patches)
  if (length(n) > 1L) {
    refuse("Patches that interact carry each species' seed from patch to ",
           "patch, so every patch must hold the same number of species; ",
           "these hold ", paste(n, collapse = ", "))
  }
  invisible(TRUE)
}

## Run a landscape whose patches interact from time 0 to `until`. `resolve`
## (patch_extend()), `state_hazards` and `streams` are arguments here only,
## not settings: "thinning" draws a state hazard's proposals at each
## trajectory's start and decides each where it is reached, as the patch
## engine does; "held" evaluates the hazard at each exchange time and holds it
## over the interval. With `streams`, each patch draws its random numbers from
## a stream of its own, seeded from R's in patch order at the start, so that a
## patch's draws do not depend on the order in which the patches draw, which
## changes with the interval.
run_coupled_patches <- function(x, settings, until, record, threads,
                                resolve = TRUE,
                                state_hazards = c("thinning", "held"),
                                streams = FALSE) {
  state_hazards <- match.arg(state_hazards)
  started <- proc.time()[["elapsed"]]
  setup <- finite_engines(x, settings, until, record, threads)
  engines <- setup$engines
  if (state_hazards == "held") {
    for (pe in engines) {
      pe$transitions <- Filter(function(tr) {
        !inherits(tr$hazard, "plant_hazard_state")
      }, pe$transitions)
    }
  }
  cp <- coupled_start(x, engines, resolve, state_hazards)
  if (streams) {
    cp$streams <- new.env(parent = emptyenv())
    for (patch in names(engines)) {
      seed <- sample.int(.Machine$integer.max, 1L)
      in_global_stream(function() {
        set.seed(seed)
        cp$streams[[patch]] <- get(".Random.seed", envir = globalenv())
      })
    }
  }
  rain <- coupled_rain(cp, cp$prescribed, settings$interval)
  cp$rain <- rain$rain
  cp$bank <- rain$bank
  for (j in seq_along(engines)) {
    in_stream(cp, names(engines)[[j]],
              patch_start(engines[[j]], 0, seed_rain = cp$rain[j, ]))
  }
  state <- finite_state(setup, record, started)
  state$coupled <- cp
  advance_coupled_patches(x, settings, state, 0, setup$until)
}

## What the loop carries between exchanges besides the patches: the seed
## coupling per species, each patch's prescribed rain, where seed lands, the
## transition flows, each patch's pool in the soil and its rain over the next
## interval, and the transitions that occurred in the interval just ended.
coupled_start <- function(x, engines, resolve, state_hazards) {
  n <- engines[[1L]]$n_species
  area <- landscape_area(x$patches, x$area)
  seed <- seed_per_species(x[["seed"]], n)
  flows <- x$flows
  spreading <- flows[flows$type == "transition", , drop = FALSE]
  ## A spread outcome other than a reset resumes the patch from its state at
  ## the exchange, so the target needs an introduction just before it, as the
  ## engine puts one before each drawn time.
  resumes <- vapply(seq_len(nrow(spreading)), function(i) {
    tr <- named_transition(engines[[spreading$to[[i]]]], spreading$transition[[i]])
    !identical(tr$outcome$type, "reset")
  }, logical(1))
  prescribed <- do.call(rbind, lapply(engines, function(pe) pe$prescribed))
  list(seed = seed,
       closed = isTRUE(seed$closed),
       area = area,
       shares = if (any(flows$type == "offspring")) offspring_shares(flows, area),
       spreading = spreading,
       guarded = unique(spreading$to[resumes]),
       prescribed = prescribed,
       bank = matrix(0, length(engines), n),
       rain = NULL,
       occurred = list(),
       spread = empty_spread_log(),
       held = lapply(engines, function(pe) {
         if (state_hazards != "held") return(list())
         Filter(function(tr) inherits(tr$hazard, "plant_hazard_state"),
                scenario_transitions(pe$scenario))
       }),
       resolve = resolve,
       state_hazards = state_hazards)
}

## Step every patch from `from` to `until`, exchange by exchange, and return
## the landscape's result.
advance_coupled_patches <- function(land, settings, state, from, until) {
  started <- proc.time()[["elapsed"]]
  dt <- settings$interval
  engines <- state$engines
  patches <- names(engines)
  cp <- state$coupled
  edge <- engine_rain_edge
  times <- finite_exchanges(engines, dt, from, until)
  before <- engine_accounts(engines)
  t <- from
  for (to in times) {
    ## The exchange at t: every patch takes its rain over the interval; a
    ## trajectory at its end is reset; transitions spread.
    for (j in seq_along(engines)) {
      engines[[j]]$rain <- cp$rain[j, ]
    }
    for (j in which(before$complete)) {
      pe <- engines[[j]]
      in_stream(cp, pe$name,
                end_trajectory(pe, "max_patch_lifetime", reset(), TRUE))
    }
    cp$spread <- rbind(cp$spread, spread_transitions(engines, cp, t))
    held <- if (cp$state_hazards == "held") draw_held(engines, cp, t, to) else
      vector("list", length(engines))
    logged <- vapply(engines, function(pe) nrow(pe$log), integer(1))
    extra <- lapply(seq_along(engines), function(j) {
      as.numeric(c(if (patches[[j]] %in% cp$guarded) to - edge,
                   if (!is.null(held[[j]])) held[[j]]$time - c(edge, 0)))
    })

    ## Every patch takes its rain over the interval, and every one with
    ## nothing to stop for inside it is advanced to its end together; the
    ## rest one by one.
    out <- advance_together(engines, to, lapply(engines, `[[`, "rain"), extra,
                            cp$resolve, !vapply(held, is.null, logical(1)),
                            settings$patch_threads)
    arrival <- out$rows
    inside <- !out$advanced
    for (j in which(inside)) {
      pe <- engines[[j]]
      out <- tryCatch(in_stream(cp, patches[[j]],
                                patch_advance(pe, to, held = held[[j]],
                                              every_entry = FALSE)),
                      error = function(e) {
        stop("Patch \"", patches[[j]], "\": ", conditionMessage(e),
             call. = FALSE)
      })
      ## On arrival at `to`, before anything that occurs there.
      arrival[[j]] <- if (is.null(out$census)) pe$engine$row(pe$engine$rows) else
        first_census_row(out$census, to)
    }

    ## Arrival at `to`: the census, the seed over the interval, and the rain
    ## over the next.
    after <- engine_accounts(engines)
    produced <- (after$produced - before$produced) / dt
    arrived <- (after$arrived - before$arrived) / dt
    occurred <- list()
    for (j in seq_along(engines)) {
      pe <- engines[[j]]
      k <- length(state$census[[j]]) + 1L
      state$census[[j]][[k]] <- arrival[[j]]
      state$seed[[j]][[k - 1L]] <- c(
        to, arrived[j, ], produced[j, ],
        unname(arrival[[j]][store_columns(pe)]), pe$rain)
      if (nrow(pe$log) > logged[[j]]) {
        log <- pe$log[seq_len(nrow(pe$log)) > logged[[j]], , drop = FALSE]
        own <- unique(log$transition[log$transition != "max_patch_lifetime" &
                                       log$source == "own"])
        if (length(own) > 0L) {
          occurred[[patches[[j]]]] <- own
        }
      }
    }
    before <- after
    rain <- coupled_rain(cp, coupled_landing(cp, produced), dt)
    cp$rain <- rain$rain
    cp$bank <- rain$bank
    cp$occurred <- occurred
    t <- to
  }
  state$coupled <- cp
  state$elapsed <- state$elapsed + proc.time()[["elapsed"]] - started
  new_finite_patches_run(land, settings, state, until)
}

## Patches taken to `to` together, model by model (the engines' own
## advance_together()): each given its seed rain `rain[[j]]` over the
## stretch, with the further stops `times[[j]]`, and each with nothing to stop
## for before `to` (not `hold[j]`) advanced there, recording its census. A
## failure is named by its patch. Returns `advanced`, which were advanced, and
## `rows`, the census row on arrival of each of them.
advance_together <- function(engines, to, rain, times, resolve, hold,
                             patch_threads) {
  advanced <- logical(length(engines))
  rows <- vector("list", length(engines))
  for (group in by_model(engines)) {
    cpp <- lapply(engines[group], `[[`, "engine")
    out <- tryCatch(
      cpp[[1L]]$advance_together(cpp, to, rain[group], times[group], resolve,
                                 hold[group], patch_threads),
      error = function(e) {
        msg <- conditionMessage(e)
        j <- suppressWarnings(as.integer(sub(
          "^advance_together: engine ([0-9]+):.*$", "\\1", msg)))
        if (is.na(j)) stop(e)
        stop("Patch \"", engines[[group[[j]]]]$name, "\": ",
             sub("^advance_together: engine [0-9]+: ", "", msg), call. = FALSE)
      })
    advanced[group] <- out$advanced
    rows[group] <- out$rows
  }
  list(advanced = advanced, rows = rows)
}

## The seed account of every patch, as engine$seed_accounts() gives it, model
## by model, in patch order: `time`, `complete`, and per species (a row per
## patch) `produced`, `arrived` and `store`.
engine_accounts <- function(engines) {
  n <- length(engines)
  out <- NULL
  for (group in by_model(engines)) {
    cpp <- lapply(engines[group], `[[`, "engine")
    got <- cpp[[1L]]$seed_accounts(cpp)
    if (is.null(out)) {
      m <- ncol(got$produced)
      out <- list(time = numeric(n), complete = logical(n),
                  produced = matrix(0, n, m), arrived = matrix(0, n, m),
                  store = matrix(0, n, m))
    }
    out$time[group] <- got$time
    out$complete[group] <- got$complete
    out$produced[group, ] <- got$produced
    out$arrived[group, ] <- got$arrived
    out$store[group, ] <- got$store
  }
  out
}

## The patches grouped by model, as the indices of each group's patches in
## order: an engine's method that acts on several engines takes those of its
## own model.
by_model <- function(engines) {
  models <- vapply(engines, function(pe) class(pe$engine)[[1L]], character(1))
  unname(split(seq_along(engines), factor(models, levels = unique(models))))
}

## The transitions spread at the exchange at `t`. A transition that occurred
## in a patch during the interval just ended spreads by each transition flow
## out of it that names it, with the flow's probability, and the patch it
## reaches undergoes its own transition of that name at `t`, and spreads it
## on at the same instant. A patch undergoes a transition by spreading at most
## once per exchange, and not if it underwent it during the interval. One
## uniform number is drawn for each flow tried, in the order of the patches
## the transitions occurred in and then of the flows.
spread_transitions <- function(engines, cp, t) {
  flows <- cp$spreading
  if (nrow(flows) == 0L || length(cp$occurred) == 0L) {
    return(empty_spread_log())
  }
  key <- function(patch, transition) paste(patch, transition, sep = "\r")
  queue <- data.frame(
    patch = rep(names(cp$occurred), lengths(cp$occurred)),
    transition = unlist(cp$occurred, use.names = FALSE),
    stringsAsFactors = FALSE)
  undergone <- key(queue$patch, queue$transition)
  log <- list()
  i <- 1L
  while (i <= nrow(queue)) {
    source <- queue$patch[[i]]
    name <- queue$transition[[i]]
    out <- which(flows$from == source & flows$transition == name)
    for (r in out) {
      target <- flows$to[[r]]
      if (key(target, name) %in% undergone) next
      if (in_stream(cp, target, stats::runif(1)) < flows$weight[[r]]) {
        pe <- engines[[target]]
        tr <- named_transition(pe, name)
        tryCatch(in_stream(cp, target,
                           end_trajectory(pe, name, tr$outcome,
                                          tr$release_store, "spread")),
                 error = function(e) {
          stop("Patch \"", target, "\": ", conditionMessage(e), call. = FALSE)
        })
        undergone <- c(undergone, key(target, name))
        queue <- rbind(queue, data.frame(patch = target, transition = name,
                                         stringsAsFactors = FALSE))
        log[[length(log) + 1L]] <- data.frame(
          time = t, from = source, to = target, transition = name,
          stringsAsFactors = FALSE)
      }
    }
    i <- i + 1L
  }
  do.call(rbind, c(list(empty_spread_log()), log))
}

empty_spread_log <- function() {
  data.frame(time = numeric(0), from = character(0), to = character(0),
             transition = character(0), stringsAsFactors = FALSE)
}

## A patch's own transition of a name.
named_transition <- function(pe, name) {
  for (tr in scenario_transitions(pe$scenario)) {
    if (identical(tr$name, name)) return(tr)
  }
  stop("Patch \"", pe$name, "\" has no transition named \"", name, "\"",
       call. = FALSE)
}

## State hazards held over the interval from `t` to `to`: each evaluated on
## the patch's census where it stands at `t`, and a time drawn from it as
## from a constant rate. The earliest that falls inside the interval, and
## before the trajectory's end, is the one that occurs.
draw_held <- function(engines, cp, t, to) {
  lapply(seq_along(engines), function(j) {
    pe <- engines[[j]]
    best <- NULL
    if (length(cp$held[[j]]) == 0L) {
      return(best)
    }
    row <- patch_census_row(pe)
    for (tr in cp$held[[j]]) {
      h <- hazard_rate(tr$hazard, row, tr$name)
      if (h > 0) {
        d <- t + in_stream(cp, pe$name, stats::rexp(1, h))
        if (d < to && d < pe$engine$horizon && (is.null(best) || d < best$time)) {
          best <- list(time = d, transition = tr)
        }
      }
    }
    best
  })
}

## The dispersed seed landing in each patch over an interval, per unit of its
## area per year (patches by species), from the seed each produced per unit
## of its area per year: the dispersed share of it, landing evenly by area
## or by the offspring flows' shares.
coupled_landing <- function(cp, produced) {
  dispersed <- matrix(cp$seed$dispersed, nrow(produced), ncol(produced),
                      byrow = TRUE)
  out <- dispersed * produced * cp$area
  if (is.null(cp$shares)) {
    return(matrix(colSums(out) / sum(cp$area), nrow(produced), ncol(produced),
                  byrow = TRUE))
  }
  (cp$shares %*% out) / cp$area
}

## Each patch's seed rain over the next interval, and its pool in the soil at
## the interval's end, from the seed landing at a constant rate over it. With
## a pool of mean persistence tau, d pool / dt = landing - pool / tau, solved
## exactly, and the rain is the mean of pool / tau over the interval, so the
## seed that arrives is the seed that landed less what the pool gained. With
## a prescribed rain (closed = FALSE) the rain is each patch's birth rate.
coupled_rain <- function(cp, landing, dt) {
  if (!cp$closed) {
    return(list(rain = cp$prescribed, bank = cp$bank))
  }
  tau <- matrix(cp$seed$bank_lifetime, nrow(landing), ncol(landing),
                byrow = TRUE)
  bank <- cp$bank
  rain <- landing
  pooled <- tau > 0
  if (any(pooled)) {
    kept <- landing[pooled] * tau[pooled]
    after <- kept + (bank[pooled] - kept) * exp(-dt / tau[pooled])
    rain[pooled] <- pmax(0, (landing[pooled] * dt + bank[pooled] - after) / dt)
    bank[pooled] <- after
  }
  list(rain = rain, bank = bank)
}

## `expr` evaluated with R's random numbers drawn from the stream of patch
## `patch`, when the run keeps one per patch; R's own stream is put back after.
in_stream <- function(cp, patch, expr) {
  if (is.null(cp$streams)) {
    return(expr)
  }
  in_global_stream(function() {
    assign(".Random.seed", cp$streams[[patch]], envir = globalenv())
    on.exit(cp$streams[[patch]] <- get(".Random.seed", envir = globalenv()))
    expr
  })
}

## `f()` called, and R's random-number state put back as it was after.
in_global_stream <- function(f) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  saved <- if (had) get(".Random.seed", envir = globalenv())
  on.exit(if (had) {
    assign(".Random.seed", saved, envir = globalenv())
  } else {
    rm(".Random.seed", envir = globalenv())
  })
  f()
}
