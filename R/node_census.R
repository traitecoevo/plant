##' The size distribution of a solved stand, cohort by cohort.
##'
##' The terms a census sums (\code{\link{stand_census}}) before they are summed:
##' one row per column of each species' size distribution, which is each cohort,
##' then the boundary node that closes the quadrature grid at the current time,
##' then, where the absorbing top layer holds density, the layer. A summary of
##' the size distribution that no census metric expresses, such as the number of
##' stems in a diameter class, is a function of these rows, and
##' \code{\link{node_census_gradient}} and \code{\link{node_census_seeded_gradient}}
##' differentiate it.
##'
##' A cohort's and the boundary node's \code{density} are per unit of birth
##' date, so a census metric is the trapezium integral of \code{density} times
##' the metric over \code{birth_date}, within each species, plus the top layer's
##' term. The top layer's \code{density} is a count per unit ground area: a
##' point mass outside the grid, holding the oldest cohorts' plants as one
##' representative plant.
##'
##' At several stand ages, the rows of each age follow one another. An age is
##' read off the run's recorded steps, so the run must have landed on it: every
##' run lands on its node introductions, its events and its end, and a
##' \code{\link{census}} event makes it land on any other time. Like any event,
##' a census is a stop for the integrator, and so moves the adaptive steps a
##' little everywhere; schedule the censuses on the run whose gradient is taken.
##' A run that kept no states (one run without \code{record = "states"}) is
##' run again to keep them, as for \code{\link{stand_gradient}}.
##'
##' @param x A run \code{DeterministicPatchRunner} object, or a
##'   \code{plant_run}, for the FF16, TF24 or TF24f model, on the birth-date
##'   coordinate (TF24's default; \code{control(node_density_coordinate =
##'   "birth_date")} for FF16).
##' @param times Stand ages to take the census at, increasing; \code{NULL} for
##'   the state the run ended at.
##' @return A data frame with one row per column of the size distribution at
##'   each age: \code{time}, the stand age;
##'   \code{species}, its index; \code{kind}, one of \code{"node"},
##'   \code{"boundary"} and \code{"top"}; \code{birth_date}, the quadrature
##'   abscissa (\code{NA} for the top layer); \code{density}; then each census
##'   metric (\code{\link{stand_census}}) and each per-plant quantity the model
##'   declares (\code{height} and \code{diameter_stem}), for one plant.
##' @export
##' @seealso \code{\link{size_class_counts}} for counts of stems by size.
node_census <- function(x, times = NULL) {
  x <- as_solver(x)
  rows <- census_backend(x)$node_rows(x, census_times(times))
  out <- node_census_frame(rows)
  # The ages asked for, which an age with no cohorts leaves no row to name.
  attr(out, "times") <- if (is.null(times)) x$time else as.numeric(times)
  out
}

# The census times as the C++ side takes them: none for the run's end.
census_times <- function(times) {
  if (is.null(times)) {
    return(numeric(0))
  }
  if (!is.numeric(times) || length(times) == 0L || anyNA(times) ||
      any(!is.finite(times))) {
    stop("`times` must be finite stand ages, or NULL for the run's end")
  }
  as.numeric(times)
}

# The data frame node_census() returns, from what the C++ side gives: each row's
# species and abscissa, and the values flattened row by row.
node_census_frame <- function(rows) {
  q <- rows$quantities
  n <- length(rows$abscissa)
  values <- matrix(rows$values, nrow = n, ncol = length(q), byrow = TRUE,
                   dimnames = list(NULL, q))
  # Within a species at one time the rows are the cohorts, the boundary node,
  # then the top layer if any: the layer is the one without an abscissa, and
  # the boundary node is the last row that has one.
  kind <- rep("node", n)
  kind[is.na(rows$abscissa)] <- "top"
  group <- paste(rows$time, rows$species)
  for (g in unique(group)) {
    on_grid <- which(group == g & !is.na(rows$abscissa))
    kind[on_grid[length(on_grid)]] <- "boundary"
  }
  data.frame(time = rows$time, species = rows$species, kind = kind,
             birth_date = rows$abscissa, values,
             check.names = FALSE, stringsAsFactors = FALSE)
}

# The quantities of a node census, in the order the C++ side flattens them.
node_census_quantities <- function(census) {
  setdiff(names(census), c("time", "species", "kind", "birth_date"))
}

##' Gradient of the size distribution with respect to traits.
##'
##' Every entry of \code{\link{node_census}} differentiated by every trait asked
##' for, by forward tangents of the recorded run. The cost is a walk forward per
##' eight trait columns, about the cost of the run each, and does not depend on
##' the number of cohorts or quantities, so the whole table costs what one
##' census metric's gradient does on the forward route. It is available where
##' that route is: for FF16. For other models, differentiate a summary of the
##' table with \code{\link{node_census_seeded_gradient}}, which costs one
##' reverse sweep whatever the summary.
##'
##' The derivative is the run's, at the steps it took, as for
##' \code{\link{stand_gradient}}; the birth dates are the schedule's and do not
##' move with the traits. At several stand ages, one walk reads every age on its
##' way, so they cost what the last does.
##'
##' @inheritParams node_census
##' @param traits Column names to differentiate with respect to; defaults to
##'   every differentiable trait every species declares, named as
##'   \code{\link{stand_gradient}} names them (\code{"1.lma"}).
##' @param hyperpar The hyperparameter function the strategies were built with,
##'   by default the one \code{add_strategies()} uses; or \code{NULL} for
##'   partial derivatives. See \code{\link{stand_gradient}}.
##' @return A list with \code{value}, the node census; \code{gradient}, an array
##'   indexed by the census's row, its quantity and the trait; \code{refusal},
##'   the reason the gradient was refused (its entries are then \code{NaN}) or
##'   \code{NULL}; and \code{control}, the entries the gradient was taken at
##'   (\code{\link{gradient_control}}).
##' @export
node_census_gradient <- function(x, times = NULL, traits = NULL,
                                 hyperpar = param_hyperpar(x$parameters)) {
  x <- as_solver(x)
  why <- forward_gradient_refusal(x)
  if (!is.null(why)) {
    stop("node_census_gradient() walks forward, and ", why,
         ". Differentiate a summary of the node census with ",
         "node_census_seeded_gradient() instead")
  }
  b <- census_backend(x)
  value <- node_census(x, times)
  quantities <- node_census_quantities(value)
  all_traits <- b$trait_names(x)
  partial <- function(columns, mode) {
    check_trait_columns(b, columns, all_traits)
    distinct <- unique(columns)
    walked <- b$node_jacobian(x, match(distinct, all_traits),
                              census_times(times))
    G <- matrix(unlist(walked$gradient), ncol = length(distinct), byrow = TRUE,
                dimnames = list(NULL, distinct))
    list(gradient = G[, columns, drop = FALSE], refusal = walked$refusal[[1]])
  }
  g <- node_census_chain(x, traits, hyperpar, "forward", partial, all_traits)
  # The outputs are the census flattened row by row, the quantity varying
  # fastest, so in R's column-major order they fill quantity by row.
  flat <- array(g$gradient, dim = c(length(quantities), nrow(value),
                                    ncol(g$gradient)),
                dimnames = list(quantities, NULL, colnames(g$gradient)))
  list(value = value,
       gradient = aperm(flat, c(2L, 1L, 3L)),
       refusal = g$refusal,
       control = gradient_control(x))
}

##' Gradient of a summary of the size distribution with respect to traits.
##'
##' The trait gradient of \code{sum(seed * census)}, where \code{census} is the
##' numeric part of \code{\link{node_census}} and \code{seed} holds a summary's
##' derivative with respect to each of its entries: by the chain rule, the
##' summary's own trait gradient. One reverse sweep of the recorded run, at the
##' cost of one census metric in \code{\link{stand_gradient}}, whatever the
##' number of cohorts and whatever the summary, and for every model
##' \code{stand_gradient} differentiates. \code{\link{size_class_counts}} gives
##' the seed for counts of stems by size.
##'
##' At several stand ages the sweep runs back from the last and takes each
##' earlier age's share of the seed on as it passes, so a summary over every
##' age, such as a loss summed over inventories, costs one sweep too.
##'
##' @inheritParams node_census_gradient
##' @param seed A numeric matrix with one row per row of
##'   \code{node_census(x, times)}
##'   and a column for each quantity the summary reads, named as
##'   \code{node_census} names them; a quantity it does not read may be left
##'   out, and counts as zero.
##' @return A list with \code{gradient}, a named vector over the traits;
##'   \code{refusal}, the reason the gradient was refused (its entries are then
##'   \code{NaN}) or \code{NULL}; and \code{control}, the entries the gradient
##'   was taken at. It carries no value: \code{sum(seed * census)} is the
##'   summary's linearisation, not the summary, unless the summary is linear.
##' @export
node_census_seeded_gradient <- function(x, seed, times = NULL, traits = NULL,
                                        hyperpar = param_hyperpar(x$parameters)) {
  x <- as_solver(x)
  b <- census_backend(x)
  census <- node_census(x, times)
  quantities <- node_census_quantities(census)
  full <- node_census_seed(seed, census, quantities)
  all_traits <- b$trait_names(x)
  partial <- function(columns, mode) {
    check_trait_columns(b, columns, all_traits)
    swept <- b$node_seeded(x, as.vector(t(full)), census_times(times))
    G <- matrix(swept$gradient[[1]], nrow = 1L, dimnames = list(NULL, all_traits))
    list(gradient = G[, columns, drop = FALSE], refusal = swept$refusal[[1]])
  }
  g <- node_census_chain(x, traits, hyperpar, "reverse", partial, all_traits)
  list(gradient = g$gradient[1L, ],
       refusal = g$refusal,
       control = gradient_control(x))
}

# The seed as a full matrix over the census's rows and quantities, a quantity
# it leaves out at zero.
node_census_seed <- function(seed, census, quantities) {
  if (!is.matrix(seed) || !is.numeric(seed)) {
    stop("`seed` must be a numeric matrix, one row per row of node_census()")
  }
  if (nrow(seed) != nrow(census)) {
    stop("`seed` has ", nrow(seed), " rows and the node census ", nrow(census))
  }
  named <- colnames(seed)
  if (is.null(named)) {
    stop("`seed` needs column names, each a quantity of the node census: ",
         paste(quantities, collapse = ", "))
  }
  unknown <- setdiff(named, quantities)
  if (length(unknown) > 0L || anyDuplicated(named)) {
    stop("`seed` columns must be distinct quantities of the node census (",
         paste(quantities, collapse = ", "), "); not ",
         paste(unique(c(unknown, named[duplicated(named)])), collapse = ", "))
  }
  if (!all(is.finite(seed))) {
    stop("`seed` must be finite")
  }
  full <- matrix(0, nrow(census), length(quantities),
                 dimnames = list(NULL, quantities))
  full[, named] <- seed
  full
}

# The partials `partial(columns, mode)` gives, for `traits` (every column by
# default), carried through `hyperpar` as stand_gradient() carries a metric's.
# A list with `gradient`, outputs by traits, and `refusal`.
node_census_chain <- function(x, traits, hyperpar, mode, partial, all_traits) {
  if (!is.null(hyperpar) && !is_identity_hyperpar(hyperpar)) {
    return(stand_gradient_through(x, NULL, traits, hyperpar, mode = mode,
                                  partial = partial))
  }
  if (is.null(traits)) {
    traits <- all_traits
  }
  partial(traits, mode)
}

##' Counts of stems by size, with their derivatives.
##'
##' The number of stems per unit ground area in each size class, from a node
##' census, and each count's derivative with respect to every entry of the
##' census it reads: the seed \code{\link{node_census_seeded_gradient}} takes
##' to give the count's trait gradient, or the weights that give it from
##' \code{\link{node_census_gradient}}'s table by the chain rule.
##'
##' Between two neighbouring cohorts the density and the size are taken as
##' linear in birth date, the density as the census's trapezium takes it. A
##' class edge between them then falls at the birth date where the
##' interpolated size crosses it, and that birth date moves with the sizes. Its
##' movement is the derivative a count takes through the sizes: a count that
##' tested each cohort against the edge would have none, since a cohort's test
##' does not change as its size moves a little, and its gradient would be
##' missing that term. The top layer is one plant of one size, so its stems
##' fall in one class or another, and that count has no derivative through the
##' layer's size.
##'
##' @param census A node census, as \code{\link{node_census}} gives.
##' @param breaks Increasing class edges; the classes are
##'   \code{[breaks[i], breaks[i + 1])}. The last may be \code{Inf}.
##' @param by The quantity the classes are of, a column of \code{census}.
##' @param species Species indices to count; all by default.
##' @param time The stand age to count at, one of the ages the census was
##'   taken at; may be left out when it was taken at one. An age at which no
##'   counted species has cohorts counts zero.
##' @return A list with \code{value}, the count in each class, named for the
##'   class; and \code{seed}, a list of matrices, one per class, each with one
##'   row per row of \code{census} (zero at other ages) and the columns
##'   \code{density} and \code{by}: the count's derivative with respect to
##'   each. Seeds of counts at several ages add, so a loss over all of them
##'   takes one sweep.
##' @export
size_class_counts <- function(census, breaks, by = "diameter_stem",
                              species = NULL, time = NULL) {
  if (!is.data.frame(census) || !all(c("time", "species", "kind", "birth_date",
                                       "density") %in% names(census))) {
    stop("`census` must be a node census, as node_census() gives")
  }
  if (!is.character(by) || length(by) != 1L || !by %in% names(census) ||
      by %in% c("time", "species", "kind", "birth_date", "density")) {
    stop("`by` must name one quantity of the node census: ",
         paste(setdiff(node_census_quantities(census), "density"),
               collapse = ", "))
  }
  if (!is.numeric(breaks) || length(breaks) < 2L || anyNA(breaks) ||
      any(diff(breaks) <= 0) || !all(is.finite(breaks[-length(breaks)]))) {
    stop("`breaks` must be at least two increasing edges, finite but for ",
         "a last Inf")
  }
  ages <- unique(c(attr(census, "times"), census$time))
  if (is.null(time)) {
    if (length(ages) != 1L) {
      stop("`census` holds ", length(ages), " stand ages; name one with `time`")
    }
    time <- ages
  } else if (length(time) != 1L || !time %in% ages) {
    stop("`time` must be one of the census's stand ages: ",
         paste(ages, collapse = ", "))
  }
  if (is.null(species)) {
    species <- unique(census$species)
  }
  edges <- lapply(breaks, function(edge) {
    stems_above(census, edge, by, species, time)
  })
  n <- length(breaks) - 1L
  labels <- sprintf("[%s, %s)", as.character(breaks[-length(breaks)]),
                    as.character(breaks[-1L]))
  value <- vapply(seq_len(n), function(i) {
    edges[[i]]$value - edges[[i + 1L]]$value
  }, numeric(1))
  seed <- lapply(seq_len(n), function(i) edges[[i]]$seed - edges[[i + 1L]]$seed)
  list(value = stats::setNames(value, labels),
       seed = stats::setNames(seed, labels))
}

# Stems of `species` at `time` whose `by` is at least `edge`, and the count's derivative with
# respect to each row's density and `by` (see size_class_counts()).
stems_above <- function(census, edge, by, species, time) {
  seed <- matrix(0, nrow(census), 2L, dimnames = list(NULL, c("density", by)))
  if (is.infinite(edge)) {
    return(list(value = 0, seed = seed))
  }
  total <- 0
  for (i in species) {
    here <- census$time == time & census$species == i
    rows <- which(here & census$kind != "top")
    x <- census$birth_date[rows]
    n <- census$density[rows]
    q <- census[[by]][rows]
    for (j in seq_len(max(length(rows) - 1L, 0L))) {
      a <- rows[j]
      b <- rows[j + 1L]
      seg <- stems_above_segment(x[j + 1L] - x[j], n[j], n[j + 1L],
                                 q[j], q[j + 1L], edge)
      total <- total + seg[["value"]]
      seed[a, ] <- seed[a, ] + seg[c("n0", "q0")]
      seed[b, ] <- seed[b, ] + seg[c("n1", "q1")]
    }
    top <- which(here & census$kind == "top")
    for (k in top) {
      if (census[[by]][k] >= edge) {
        total <- total + census$density[k]
        seed[k, "density"] <- seed[k, "density"] + 1
      }
    }
  }
  list(value = total, seed = seed)
}

# The integral over one interval, of width `w`, of the density where the size
# is at least `edge`, both linear in the interval from (n0, q0) to (n1, q1), and its
# derivatives with respect to the four. Where the size crosses the edge, at the
# fraction s of the interval, the integral runs over the part above it, and s
# moves with q0 and q1: that is the term a cohort-by-cohort test would miss.
stems_above_segment <- function(w, n0, n1, q0, q1, edge) {
  above0 <- q0 >= edge
  above1 <- q1 >= edge
  out <- c(value = 0, n0 = 0, n1 = 0, q0 = 0, q1 = 0)
  if (above0 && above1) {
    out[c("value", "n0", "n1")] <- c(w * (n0 + n1) / 2, w / 2, w / 2)
  } else if (above0 || above1) {
    # The share of the interval below the crossing, and the density there.
    s <- (q0 - edge) / (q0 - q1)
    n_s <- n0 + (n1 - n0) * s
    ds_dq0 <- (edge - q1) / (q0 - q1)^2
    ds_dq1 <- (q0 - edge) / (q0 - q1)^2
    below <- w * (n0 * s + (n1 - n0) * s^2 / 2)
    if (above0) {
      # The part above is [0, s].
      out[] <- c(below, w * (s - s^2 / 2), w * s^2 / 2,
                 w * n_s * ds_dq0, w * n_s * ds_dq1)
    } else {
      # The part above is [s, 1].
      out[] <- c(w * (n0 + n1) / 2 - below, w * (1 / 2 - s + s^2 / 2),
                 w * (1 / 2 - s^2 / 2), -w * n_s * ds_dq0, -w * n_s * ds_dq1)
    }
  }
  out
}

##' The chain rule from a node census gradient to a summary's.
##'
##' A summary's trait gradient from \code{\link{node_census_gradient}}'s table
##' and the summary's derivative with respect to each entry of the census, such
##' as one of \code{\link{size_class_counts}}' seeds. The same number
##' \code{\link{node_census_seeded_gradient}} computes by a reverse sweep.
##'
##' @param g A result of \code{\link{node_census_gradient}}.
##' @param seed A seed, as \code{\link{node_census_seeded_gradient}} takes.
##' @return A named vector over \code{g}'s traits.
##' @export
node_census_chain_rule <- function(g, seed) {
  quantities <- dimnames(g$gradient)[[2]]
  full <- node_census_seed(seed, g$value, quantities)
  apply(g$gradient, 3L, function(J) sum(J * full))
}
