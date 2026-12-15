## Gradients of a declared graph's stationary landscape with respect to traits,
## on its held structure: the start points, the transitions and their
## destinations, each trajectory's recorded entries, and which entries bracket
## each gate's crossing are held; what moves with a trait is each trajectory's
## census, and through it the crossing ages, survival, the arrows'
## probabilities, the inflows, the shares and seed produced.
##
## The stand's part is exact, by one reverse sweep of each trajectory
## (trajectory_census_seeded_sweep()), seeded with what each output reads of its
## census. What an output reads is found here: through seed produced, by the
## trapezium that weights it by survival, and through each crossing, by the
## tangent of the solve in the crossing's age and the crossing's own dependence
## on the gated column at the two entries either side. A gate on a species'
## store reads seed produced at every patch runner row before it, through the
## store's recurrence, which is linear in seed produced with coefficients that
## hold no trait, and is run backwards here. A hazard on the state other than a
## gate is held as recorded: its derivative through the census is not taken, and
## the gradient refuses one whose rate moves with the census
## (check_declared_graph_state_hazards()).

##' How a landscape's outputs change with species' traits
##'
##' Run a landscape as a declared trajectory graph, then ask how much each of
##' its outputs would change if a trait of one species changed a little: the
##' share of the landscape that starts from each start point, the seed each
##' species produces per unit area, and, given \code{classify}, the share in
##' each state class. Each answer is a derivative, an output's change per unit
##' change in the trait, so a positive value means the output rises with the
##' trait. This is the landscape's counterpart of \code{stand_gradient()},
##' which answers the same question for one stand, and it is computed the same
##' way, exactly rather than by rerunning the landscape at nearby trait values.
##'
##' The derivative holds the graph's structure fixed: its start points, its
##' transitions, and the ages at which each trajectory was recorded. A trait
##' moves the stand along each trajectory, and so moves the age at which a
##' fork is taken, the chance of each branch and the shares that follow. A
##' change large enough to move a fork past a recorded age changes the
##' structure, and there the outputs have a kink: compare the gradient with a
##' rerun at a small step (a millionth of the trait), not a large one.
##'
##' The seed rain must be prescribed,
##' \code{offspring_dispersal(arrivals = "prescribed")}. A hazard on the
##' stand's state must be a gate (\code{hazard_gated()}) or an
##' indicator, such as an arrival only where a species is absent; one whose
##' rate moves with the stand is refused.
##'
##' @param res The result of \code{run(land, as = declared_graph(...))}, run
##'   without \code{until}.
##' @param traits Which traits, named as \code{stand_gradient()} names them
##'   (\code{"1.lma"} is species 1's leaf mass per area); all by default.
##' @param classify Optional: a function giving each census row a state
##'   class, as for \code{landscape_class_shares()}, whose class shares are then
##'   outputs too.
##' @param hyperpar The trade-offs through which the traits act, as for
##'   \code{stand_gradient()}; NULL for derivatives with every other trait
##'   held.
##' @return A list: \code{value}, the outputs, named \code{"share:<start
##'   point>"}, \code{"offspring_production:<species>"} and
##'   \code{"class:<class>"}; and \code{gradient}, a matrix of outputs by
##'   traits.
##' @export
landscape_gradient <- function(res, traits = NULL, classify = NULL, hyperpar) {
  if (!inherits(res, "plant_declared_graph")) {
    stop("landscape_gradient() takes the result of a landscape run as a ",
         "declared trajectory graph, run(land, as = declared_graph(...)), ",
         "without `until`", call. = FALSE)
  }
  if (!is.na(res$fixed_point$converged)) {
    stop("The gradient of a declared graph under a closed seed rain needs ",
         "the rain's derivative at its fixed point, which is not built: ",
         "give offspring_dispersal(arrivals = \"prescribed\")", call. = FALSE)
  }
  by_default <- missing(hyperpar)
  sc <- res$landscape$patches[[1L]]
  transitions <- scenario_transitions(sc)
  check_declared_graph_state_hazards(transitions, res$census)
  dispersal <- dispersal_per_species(res$landscape[["dispersal"]],
                                     length(sc$p$strategies))
  g <- declared_graph_outputs_and_tangents(res, transitions, classify)
  fulls <- lapply(res$census, function(d) {
    lpr <- attr(d, "patch_runner")
    if (is.null(lpr)) {
      stop("This declared graph kept no patch runner for a trajectory",
           call. = FALSE)
    }
    patch_census(lpr)
  })
  seeds <- declared_graph_adjoint_seeds(g, fulls, dispersal)
  sweeps <- lapply(names(res$census), function(i) {
    s <- seeds[[i]]
    lpr <- attr(res$census[[i]], "patch_runner")
    expected <- fulls[[i]][s$rows, colnames(s$seeds[[1L]]), drop = FALSE]
    if (by_default) declared_graph_census_sweep(lpr, s$seeds, s$times, traits,
                                                expected = expected)
    else declared_graph_census_sweep(lpr, s$seeds, s$times, traits, hyperpar,
                                     expected)
  })
  gradient <- Reduce(`+`, lapply(sweeps, `[[`, "gradient"))
  rownames(gradient) <- names(g$value)
  list(value = g$value, gradient = gradient,
       refusal = Filter(Negate(is.null), lapply(sweeps, `[[`, "refusal")))
}

## The held solve, rebuilt from the result's census: per trajectory its
## leaving, crossings and the solve's quantities, the outputs, and each
## output's derivative in each crossing's age and in each species' survival-
## weighted seed produced.
declared_graph_outputs_and_tangents <- function(res, transitions, classify = NULL) {
  points <- names(res$census)
  n <- length(points)
  end <- stats::setNames(res$transitions$to[res$transitions$transition ==
                                              "max_patch_lifetime"],
                         res$transitions$from[res$transitions$transition ==
                                                "max_patch_lifetime"])
  tr <- lapply(stats::setNames(points, points), function(i) {
    d <- res$census[[i]]
    d$time <- 0
    on <- transitions_from(transitions, i)
    lv <- declared_trajectory_hazards(d, on, name = i)
    offspring <- grep("^offspring_[0-9]+$", names(d), value = TRUE)
    list(d = d, on = on, lv = lv, offspring = offspring,
         entry = match(d$age, lv$age), crossings = gate_crossing_table(d, on),
         labels = if (!is.null(classify)) state_class_labels(classify, d))
  })
  P <- res$P[points, points, drop = FALSE]
  mass <- vapply(tr, function(t) {
    utils::tail(cumulative_trapezium(t$lv$age, t$lv$S), 1L)
  }, numeric(1))
  J <- stats::setNames(graph_inflows(P, mass), points)
  W <- t(vapply(tr, function(t) {
    survival_weighted_gain(t$lv$S[t$entry], as.matrix(t$d[t$offspring]))
  }, numeric(length(tr[[1L]]$offspring))))
  W <- matrix(W, n, length(tr[[1L]]$offspring))
  outputs <- function(J, mass, W, trap) {
    v <- c(stats::setNames(J * mass, paste0("share:", points)),
           stats::setNames(as.numeric(J %*% W),
                           paste0("offspring_production:",
                                  seq_len(ncol(W)))))
    if (!is.null(classify)) {
      cls <- unlist(lapply(points, function(i) {
        t <- tr[[i]]
        t$labels[findInterval(utils::head(t$lv$age, -1L), t$d$age)]
      }))
      m <- unlist(lapply(points, function(i) J[[i]] * trap[[i]]))
      s <- tapply(m, cls, sum)
      v <- c(v, stats::setNames(as.numeric(s), paste0("class:", names(s))))
    }
    v
  }
  trap <- lapply(tr, function(t) interval_trapezia(t$lv$age, t$lv$S))
  value <- outputs(J, mass, W, trap)
  ## Each crossing moved by one year: the outputs' tangent.
  A <- t(P) - diag(n)
  A[n, ] <- mass
  dF <- list()
  for (i in points) {
    t <- tr[[i]]
    cr <- t$crossings
    if (is.null(cr) || nrow(cr) == 0L) next
    for (k in seq_len(nrow(cr))) {
      p <- match(cr$age[[k]], t$lv$age)
      tg <- gate_crossing_tangent(t$lv, t$on, t$d, p)
      dP <- matrix(0, n, n, dimnames = list(points, points))
      for (kk in seq_along(t$on)) {
        dP[i, t$on[[kk]]$to] <- dP[i, t$on[[kk]]$to] + sum(tg$dpi[, kk])
      }
      dP[i, end[[i]]] <- dP[i, end[[i]]] + tg$dS[[length(tg$dS)]]
      a <- t$lv$age
      S <- t$lv$S
      dtrap <- diff(tg$da) * (utils::head(S, -1L) + utils::tail(S, -1L)) / 2 +
        diff(a) * (utils::head(tg$dS, -1L) + utils::tail(tg$dS, -1L)) / 2
      dmass <- stats::setNames(numeric(n), points)
      dmass[[i]] <- sum(dtrap)
      dA <- t(dP)
      dA[n, ] <- dmass
      dJ <- stats::setNames(-as.numeric(solve(A, dA %*% J)), points)
      dW <- matrix(0, n, ncol(W))
      dW[match(i, points), ] <- survival_weighted_gain(
        tg$dS[t$entry], as.matrix(t$d[t$offspring]))
      ## The tangent of outputs() is linear, so it is outputs() of the
      ## tangents with the base's products differentiated term by term.
      ## Each interval's patches, J_j times its trapezium, differentiated.
      dmasses <- lapply(stats::setNames(points, points), function(j) {
        dJ[[j]] * trap[[j]] + if (j == i) J[[j]] * dtrap else 0
      })
      dv <- c(dJ * mass + J * dmass, as.numeric(dJ %*% W + J %*% dW))
      if (!is.null(classify)) {
        cls <- unlist(lapply(points, function(j) {
          tr[[j]]$labels[findInterval(utils::head(tr[[j]]$lv$age, -1L),
                                      tr[[j]]$d$age)]
        }))
        m <- unlist(dmasses)
        s <- tapply(m, cls, sum)
        dv <- c(dv, as.numeric(s[sub("^class:", "",
                                     grep("^class:", names(value),
                                          value = TRUE))]))
      }
      dF[[length(dF) + 1L]] <- list(point = i, crossing = cr[k, ],
                                    d = stats::setNames(dv, names(value)))
    }
  }
  list(points = points, tr = tr, J = J, W = W, value = value, crossings = dF)
}

## The crossings of every gate along trajectory census `d`: the age, the gated
## column, the entry m before it and the fraction u of the way to m + 1, and
## the column's slope there. A fork's two branches share their crossings.
gate_crossing_table <- function(d, on) {
  out <- NULL
  for (tr in on) {
    gate <- tr$hazard$gate
    if (is.null(gate)) next
    x <- d[[gate$column]]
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

## A hazard in age's rate at age `a`, on the stationary solve's clock (held
## at 0).
age_hazard_rate_at_age <- function(hazard, a) {
  switch(hazard$kind,
    constant = hazard$rate,
    weibull = weibull_at(hazard, "rate", a),
    age = age_hazard_rate(hazard, a, 0),
    stop("Not a hazard in age", call. = FALSE))
}

## The tangent of one trajectory's survival and leaving when its grid age p,
## a crossing, moves by one year with everything else held: each gated
## hazard's integral gains its base rate at the crossing where the interval
## before it is open and loses it where the interval after is; an ungated
## hazard's cumulative moves only at the crossing itself.
gate_crossing_tangent <- function(lv, on, d, p) {
  a <- lv$age
  nq <- length(a)
  dH <- matrix(0, nq, length(on))
  mid <- (utils::head(a, -1L) + utils::tail(a, -1L)) / 2
  for (k in seq_along(on)) {
    hz <- on[[k]]$hazard
    gate <- hz$gate
    if (!is.null(gate)) {
      h <- age_hazard_rate_at_age(gate$hazard, a[[p]])
      open <- gate$open(stats::approx(d$age, d[[gate$column]], mid)$y)
      dH[p, k] <- h * open[[p - 1L]]
      if (p < nq) dH[(p + 1L):nq, k] <- h * (open[[p - 1L]] - open[[p]])
    } else if (identical(hz$kind, "state")) {
      Hs <- cumulative_trapezium(d$age, hazard_rate(hz, d, on[[k]]$name))
      j <- findInterval(a[[p]], d$age)
      dH[p, k] <- (Hs[[j + 1L]] - Hs[[j]]) / (d$age[[j + 1L]] - d$age[[j]])
    } else {
      dH[p, k] <- age_hazard_rate_at_age(hz, a[[p]])
    }
  }
  S <- lv$S
  dS <- -S * rowSums(dH)
  Hi <- matrix(diff(lv$H), nq - 1L, length(on))
  dHi <- matrix(diff(dH), nq - 1L, length(on))
  total <- rowSums(Hi)
  dtotal <- rowSums(dHi)
  safe <- ifelse(total > 0, total, 1)
  dpi <- -diff(dS) * Hi / safe -
    diff(S) * (total > 0) * (dHi * total - Hi * dtotal) / safe^2
  da <- numeric(nq)
  da[[p]] <- 1
  list(dS = dS, dpi = dpi, da = da)
}

## What each output reads of each trajectory's census, as seeds for the sweep:
## per trajectory, the patch runner rows it reads (its census rows and, for a
## gate on a store, every row before), and per output a matrix of those rows by
## the census's state columns.
declared_graph_adjoint_seeds <- function(g, fulls, dispersal) {
  outs <- names(g$value)
  lapply(stats::setNames(g$points, g$points), function(i) {
    t <- g$tr[[i]]
    full <- fulls[[i]]
    columns <- setdiff(names(full), c("time", "age",
                                      grep("^store_", names(full),
                                           value = TRUE)))
    rows <- match(t$d$age, full$age)
    out <- lapply(stats::setNames(outs, outs), function(f) {
      matrix(0, nrow(full), length(columns), dimnames = list(NULL, columns))
    })
    ## Seed produced, weighted by survival, in the species' output.
    S <- t$lv$S[t$entry]
    nr <- length(S)
    w <- c(-(S[[1L]] + S[[2L]]) / 2,
           (utils::head(S, -2L) - utils::tail(S, -2L)) / 2,
           (S[[nr - 1L]] + S[[nr]]) / 2)
    for (s in seq_along(t$offspring)) {
      f <- paste0("offspring_production:", s)
      out[[f]][rows, t$offspring[[s]]] <- out[[f]][rows, t$offspring[[s]]] +
        g$J[[i]] * w
    }
    ## Each crossing, through the gated column at the entries either side.
    for (cr in Filter(function(x) x$point == i, g$crossings)) {
      c0 <- cr$crossing
      rr <- rows[c0$m + c(0L, 1L)]
      da_dx <- -c(1 - c0$u, c0$u) / c0$slope
      for (f in outs) {
        lam <- cr$d[[f]] * da_dx
        if (startsWith(c0$column, "store_")) {
          s <- as.integer(sub("^store_", "", c0$column))
          on <- numeric(nrow(full))
          on[rr] <- lam
          col <- paste0("offspring_", s)
          out[[f]][, col] <- out[[f]][, col] +
            store_adjoint_onto_offspring(full, on, dispersal$dispersed[[s]],
                                         dispersal$store_lifetime[[s]])
        } else {
          if (!(c0$column %in% columns)) {
            stop("A gate on \"", c0$column, "\", which the sweep does not ",
                 "differentiate", call. = FALSE)
          }
          out[[f]][rr, c0$column] <- out[[f]][rr, c0$column] + lam
        }
      }
    }
    used <- sort(union(1L, which(Reduce(`|`, lapply(out, function(m) {
      rowSums(m != 0) > 0
    })))))
    list(times = full$time[used], rows = used,
         seeds = lapply(out, function(m) m[used, , drop = FALSE]))
  })
}

## A seed on a species' store at the patch runner's rows, carried back onto its
## seed produced at those rows: the store's recurrence store_r = store_{r-1}
## e^{-k} + (1 - dispersed) (c_r - c_{r-1}) (1 - e^{-k}) / k, k = (t_r -
## t_{r-1}) / lifetime, run backwards (LandscapePatchRunner's store_after()).
store_adjoint_onto_offspring <- function(full, on, dispersed, lifetime) {
  n <- nrow(full)
  out <- numeric(n)
  lam <- 0
  for (r in seq(n, 2L)) {
    lam <- lam + on[[r]]
    k <- (full$time[[r]] - full$time[[r - 1L]]) / lifetime
    kept <- if (k > 0) -expm1(-k) / k else 1
    out[[r]] <- out[[r]] + (1 - dispersed) * kept * lam
    out[[r - 1L]] <- out[[r - 1L]] - (1 - dispersed) * kept * lam
    lam <- lam * exp(-k)
  }
  out
}

## The trait gradient of sum(seed * census state columns) along the trajectory
## of patch runner `lpr`, for each seed (rows at `times`), by one reverse sweep
## of the trajectory as its patch runner replays it.
declared_graph_census_sweep <- function(lpr, seeds, times, traits = NULL, hyperpar,
                                        expected = NULL) {
  runner <- lpr$cpp$replay(1L, max(times))
  b <- census_backend(runner)
  model <- extract_RcppR6_template_types(runner, "DeterministicPatchRunner")[[1L]]
  if (missing(hyperpar)) {
    hyperpar <- param_hyperpar(runner$parameters)
  }
  all_traits <- b$trait_names(runner)
  n_species <- length(runner$parameters$strategies)
  swept <- NULL
  partial <- function(columns_wanted, mode) {
    check_trait_columns(b, columns_wanted, all_traits)
    if (is.null(swept)) {
      swept <<- trajectory_census_seeded_sweep(
        runner, model, lapply(seeds, function(s) as.vector(t(s))), times,
        rep(0, n_species))
      ## The replay must reproduce, at every row swept, the census the graph
      ## read, or the sweep differentiates another trajectory.
      if (!is.null(expected)) {
        values <- matrix(swept$values, ncol = ncol(expected), byrow = TRUE)
        if (!identical(unname(values), unname(as.matrix(expected)))) {
          stop("A trajectory's replay does not reproduce the census the ",
               "graph read, so its sweep would differentiate another ",
               "trajectory", call. = FALSE)
        }
      }
    }
    G <- matrix(unlist(swept$gradient), nrow = length(seeds), byrow = TRUE,
                dimnames = list(names(seeds), all_traits))
    list(gradient = G[, columns_wanted, drop = FALSE],
         refusal = swept$refusal[[1L]])
  }
  node_census_chain(runner, traits, hyperpar, "reverse", partial, all_traits)
}

## A hazard on the state that is not a gate is held as recorded, which is its
## derivative only where its rate does not move with the census: an
## indicator, such as an arrival that happens only where a species is absent.
## One whose rate moves when every numeric column of the census moves by a
## part in a million is refused.
check_declared_graph_state_hazards <- function(transitions, census) {
  for (tr in transitions) {
    hz <- tr$hazard
    if (!identical(hz$kind, "state") || !is.null(hz$gate)) next
    for (d in census) {
      d <- as.data.frame(d)
      num <- setdiff(names(d)[vapply(d, is.numeric, logical(1))],
                     c("time", "age"))
      moved <- d
      moved[num] <- lapply(d[num], function(x) x * (1 + 1e-6))
      if (!identical(hz$f(d), hz$f(moved))) {
        stop("Transition \"", tr$name, "\" has a hazard on the stand's ",
             "state whose rate moves with the census, which the gradient of ",
             "a declared graph does not differentiate: give it as a hazard ",
             "in age gated on a column (hazard_gated())", call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}
