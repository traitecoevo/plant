## A lattice: patches on a regular grid, each joined to its neighbours. It
## writes rows of the flows table, as flow() does, so a lattice is one graph
## among others and a landscape on it is run and scored as any landscape is.

##' Flows between neighbouring patches on a lattice
##'
##' Lays patches out on a regular grid and writes the flows that join each
##' patch to its neighbours, as rows of a landscape's flows table. The rows are
##' those \code{\link{flow}} writes, so a lattice landscape is run and scored
##' as any other, and can be set beside a graph of another shape.
##'
##' A patch's neighbours are the four patches beside it (\code{neighbours =
##' 4}), or those and the four on its diagonals (\code{8}). Each is one
##' direction a flow can leave by.
##'
##' \code{boundary} says what lies beyond the lattice's edges.
##' \code{"periodic"} joins each edge to the one opposite, so that every patch
##' has a full set of neighbours and the lattice has no edge. Otherwise a
##' patch on an edge has fewer neighbours. For offspring flows, under
##' \code{"reflecting"} what a patch passes to its neighbours goes to those
##' it has, and under \code{"absorbing"} the share that would have gone off
##' the lattice leaves the landscape. For resource flows the two are the
##' same (see below).
##'
##' On a periodic lattice only one or two rows (or columns) wide, a patch
##' meets the same patch in two directions, or itself: above and below are
##' one patch. A share is given to each direction, and the shares of a pair
##' of patches are summed into one flow.
##'
##' @section Offspring flows:
##'   The share \code{stay} of a patch's seed lands in it, and the rest is
##'   split evenly among its neighbours, diagonal or not. Under
##'   \code{"absorbing"} a patch on an edge gives each neighbour it has the
##'   share a patch away from the edges gives each of its own, and the shares
##'   of the neighbours it lacks are lost.
##'
##' @section Resource flows:
##'   A resource runs downhill. What a patch sheds is routed to its neighbours
##'   lower than it, given by \code{elevation}, and to no other: a lattice of
##'   resource flows leads one way, as a landscape's run needs. Under
##'   \code{routing = "steepest"} all of it goes to the neighbour the slope to
##'   which is steepest (the D8 scheme, with 8 neighbours), split evenly among
##'   neighbours tied for steepest within rounding; under \code{"slope"} it is split among all
##'   the lower neighbours in proportion to the slope to each. A slope is the
##'   drop in elevation over the distance between the patches' centres, one
##'   cell beside and \eqn{\sqrt{2}}{sqrt(2)} cells on the diagonal, so only
##'   the elevations' ratios to the cell's width matter. The share
##'   \code{weight} of what is shed is routed; the rest leaves the landscape.
##'
##'   What a patch with no lower neighbour sheds leaves the landscape: a pit,
##'   or the foot of the slope. On flat ground, where neighbours are level,
##'   nothing flows. Water that spreads both ways between level neighbours
##'   would form loops, which a landscape cannot yet run. Beyond the lattice
##'   there is no elevation, so a resource never leaves by an edge, and only
##'   \code{"periodic"} changes where it goes.
##'
##' @param patches A character matrix of the patches' names, laid out as the
##'   patches lie: \code{patches[i, j]} is the patch in row \code{i} and
##'   column \code{j}. Each name is a patch of the landscape the flows are
##'   for, and no two are the same. A lattice has two patches or more.
##' @param type The kind of flow: \code{"resource"}, \code{"offspring"} or
##'   \code{"transition"}.
##' @param neighbours The patches each is joined to: 4, the patches beside
##'   it, or 8, those and the patches on its diagonals.
##' @param boundary What lies beyond the lattice's edges:
##'   \code{"reflecting"}, \code{"absorbing"} or \code{"periodic"} (see
##'   Details).
##' @param stay For offspring flows, the share of a patch's seed that lands
##'   in it, between 0 and 1; by default 0.
##' @param elevation For resource flows, and needed by them: a numeric matrix
##'   the shape of \code{patches}, the elevation of each patch in units of
##'   the cell's width.
##' @param routing For resource flows, how what a patch sheds is split among
##'   its lower neighbours: \code{"steepest"} (the default) or
##'   \code{"slope"}.
##' @param weight For resource flows, the share of what a patch sheds that is
##'   routed to its neighbours, between 0 and 1; by default 1. For transition
##'   flows, and needed by them, the probability that the transition spreads
##'   to each neighbour.
##' @param out_of,into For resource flows, the resource pools the flows leave
##'   and reach, as in \code{\link{flow}}.
##' @param transition For transition flows, and needed by them: the name of
##'   the transition that spreads.
##' @section Transition flows:
##'   A transition undergone in a patch spreads to each of its neighbours
##'   with probability \code{weight}, at the next exchange of seed between
##'   finite patches (see \code{\link{flow}}). Beyond the lattice there is
##'   no patch to spread to, so \code{"reflecting"} and \code{"absorbing"}
##'   are the same; on a periodic lattice so narrow that a patch meets a
##'   neighbour two ways, the transition spreads unless it spreads by
##'   neither.
##'
##' @return The flows, as \code{\link{flow}} returns them: one row for each
##'   pair of patches something passes between, ordered by the patch it
##'   leaves, then the patch it reaches, each in the lattice's column-major
##'   order.
##' @seealso \code{\link{landscape}}, \code{\link{flow}}
##' @export
##' @examples
##' cells <- matrix(sprintf("r%dc%d", row(diag(3)), col(diag(3))), 3, 3)
##'
##' ## Seed: a fifth stays, the rest lands evenly on the four patches beside.
##' lattice_flows(cells, "offspring", neighbours = 4, stay = 0.2)
##'
##' ## Water: a slope falling to the right, routed down its steepest descent.
##' lattice_flows(cells, "resource", elevation = col(cells) * -0.1)
##'
##' \donttest{
##' p <- default_parameters("FF16", quiet = TRUE)
##' p$max_patch_lifetime <- 20
##' p <- add_strategies(p, trait_matrix(0.0825, "lma"))
##' patches <- setNames(rep(list(scenario(p)), length(cells)), cells)
##' land <- landscape(patches, lattice_flows(cells, "offspring", stay = 0.5))
##' run(land)$net_reproduction_ratios
##' }
lattice_flows <- function(patches, type, neighbours = 8,
                          boundary = c("reflecting", "absorbing", "periodic"),
                          stay = NULL, elevation = NULL, routing = NULL,
                          weight = NULL, out_of = 1L, into = out_of,
                          transition = NULL) {
  if (missing(type) || !is.character(type) || length(type) != 1L ||
      !(type %in% c("resource", "offspring", "transition"))) {
    stop("`type` is the kind of flow: \"resource\", \"offspring\" or ",
         "\"transition\"", call. = FALSE)
  }
  if (!is.matrix(patches) || !is.character(patches) || anyNA(patches) ||
      any(patches == "") || anyDuplicated(as.vector(patches)) > 0L) {
    stop("`patches` is a character matrix of the patches' names, laid out as ",
         "the patches lie, each name its own", call. = FALSE)
  }
  if (length(patches) < 2L) {
    stop("A lattice has two patches or more", call. = FALSE)
  }
  if (!is.numeric(neighbours) || length(neighbours) != 1L ||
      !(neighbours %in% c(4, 8))) {
    stop("`neighbours` is 4, the patches beside each, or 8, those and the ",
         "patches on its diagonals", call. = FALSE)
  }
  boundary <- match.arg(boundary)
  if (!is_index(out_of) || !is_index(into)) {
    stop("`out_of` and `into` are indices, counted from 1", call. = FALSE)
  }

  ## Each argument of one kind is refused by the other, so a value given for
  ## the wrong kind is not silently ignored.
  given <- c(stay = !is.null(stay), elevation = !is.null(elevation),
             routing = !is.null(routing), weight = !is.null(weight),
             transition = !is.null(transition))
  not_ours <- switch(type,
                     offspring = c("elevation", "routing", "weight", "transition"),
                     resource = c("stay", "transition"),
                     transition = c("stay", "elevation", "routing"))
  if (any(given[not_ours])) {
    stop(a_flow(type), " on a lattice takes no `",
         names(which(given[not_ours]))[[1L]], "`", call. = FALSE)
  }

  links <- lattice_links(nrow(patches), ncol(patches), neighbours,
                         boundary == "periodic")
  shares <- switch(type,
    offspring = lattice_offspring(links, length(patches), neighbours,
                                  boundary, stay %||% 0),
    resource = lattice_resource(links, patches, elevation,
                                routing %||% "steepest", weight %||% 1),
    transition = lattice_transition(links, weight, transition))

  ## A pair joined twice (both sides of a narrow periodic lattice) is one flow:
  ## shares add, and a transition that may spread by either way spreads
  ## unless it spreads by neither.
  shares <- shares[shares$share > 0, , drop = FALSE]
  extra <- if (type == "transition") list(transition = transition) else list()
  if (nrow(shares) == 0L) {
    return(do.call(flow, c(list(character(0), character(0), type), extra)))
  }
  combine <- if (type == "transition") {
    function(w) if (length(w) == 1L) w else 1 - prod(1 - w)
  } else {
    sum
  }
  shares <- stats::aggregate(share ~ to + from, data = shares, FUN = combine)
  shares <- shares[order(shares$from, shares$to), , drop = FALSE]
  do.call(flow, c(list(patches[shares$from], patches[shares$to], type,
                       out_of = out_of, into = into, weight = shares$share),
                  extra))
}

## The probability that a transition undergone in each patch spreads to each
## of its neighbours: `weight`, the same for every neighbour, whether or not
## the patch lies on an edge. A patch is not its own neighbour.
lattice_transition <- function(links, weight, transition) {
  if (is.null(transition) || !is.character(transition) ||
      length(transition) != 1L || is.na(transition) || transition == "") {
    stop("A transition flow on a lattice needs `transition`, the name of the ",
         "transition that spreads", call. = FALSE)
  }
  if (is.null(weight) || !is.numeric(weight) || length(weight) != 1L ||
      !is.finite(weight) || weight < 0 || weight > 1) {
    stop("A transition flow on a lattice needs `weight`, the probability that ",
         "the transition spreads to each neighbour, between 0 and 1",
         call. = FALSE)
  }
  links <- links[!is.na(links$to) & links$to != links$from, , drop = FALSE]
  data.frame(from = links$from, to = links$to,
             share = rep(weight, nrow(links)))
}

## Every patch's link to each of its neighbours, by the patches' column-major
## indices: `from`, `to` (NA where the neighbour would lie off the lattice) and
## `distance`, between the patches' centres in cells.
lattice_links <- function(n_row, n_col, neighbours, periodic) {
  steps <- rbind(c(-1, 0), c(1, 0), c(0, -1), c(0, 1))
  if (neighbours == 8) {
    steps <- rbind(steps, c(-1, -1), c(-1, 1), c(1, -1), c(1, 1))
  }
  row <- rep(seq_len(n_row), times = n_col)
  col <- rep(seq_len(n_col), each = n_row)
  links <- lapply(seq_len(nrow(steps)), function(k) {
    r <- row + steps[k, 1L]
    c <- col + steps[k, 2L]
    if (periodic) {
      r <- (r - 1L) %% n_row + 1L
      c <- (c - 1L) %% n_col + 1L
    }
    on <- r >= 1L & r <= n_row & c >= 1L & c <= n_col
    data.frame(from = seq_along(row),
               to = ifelse(on, r + (c - 1L) * n_row, NA_integer_),
               distance = sqrt(sum(steps[k, ]^2)))
  })
  do.call(rbind, links)
}

## The share of each patch's seed landing in each patch: `stay` in itself and
## the rest split evenly among its neighbours, or among those on the lattice
## where a reflecting edge sends back what would have left.
lattice_offspring <- function(links, n, neighbours, boundary, stay) {
  if (!is.numeric(stay) || length(stay) != 1L || !is.finite(stay) ||
      stay < 0 || stay > 1) {
    stop("`stay` is the share of a patch's seed that lands in it, between 0 ",
         "and 1", call. = FALSE)
  }
  links <- links[!is.na(links$to), , drop = FALSE]
  split_among <- if (boundary == "reflecting") {
    tabulate(links$from, nbins = n)[links$from]
  } else {
    neighbours
  }
  rbind(data.frame(from = seq_len(n), to = seq_len(n), share = stay),
        data.frame(from = links$from, to = links$to,
                   share = (1 - stay) / split_among))
}

## The share of what each patch sheds reaching each lower neighbour, routed
## down the steepest slope or split in proportion to slope.
lattice_resource <- function(links, patches, elevation, routing, weight) {
  if (is.null(elevation)) {
    stop("A resource flow on a lattice runs downhill, so it needs ",
         "`elevation`", call. = FALSE)
  }
  if (!is.matrix(elevation) || !is.numeric(elevation) ||
      !identical(dim(elevation), dim(patches)) ||
      !all(is.finite(elevation))) {
    stop("`elevation` is a matrix of finite numbers the shape of `patches` (",
         nrow(patches), " by ", ncol(patches), ")", call. = FALSE)
  }
  if (!is.character(routing) || length(routing) != 1L ||
      !(routing %in% c("steepest", "slope"))) {
    stop("`routing` is \"steepest\" or \"slope\"", call. = FALSE)
  }
  if (!is.numeric(weight) || length(weight) != 1L || !is.finite(weight) ||
      weight < 0 || weight > 1) {
    stop("`weight` is the share of what a patch sheds that is routed to its ",
         "neighbours, between 0 and 1", call. = FALSE)
  }
  links <- links[!is.na(links$to), , drop = FALSE]
  links$slope <- (elevation[links$from] - elevation[links$to]) / links$distance
  links <- links[links$slope > 0, , drop = FALSE]
  if (routing == "steepest") {
    steepest <- stats::ave(links$slope, links$from, FUN = max)
    links <- links[links$slope >= steepest * (1 - 1e-12), , drop = FALSE]
    links$slope <- rep(1, nrow(links))
  }
  total <- stats::ave(links$slope, links$from, FUN = sum)
  data.frame(from = links$from, to = links$to,
             share = weight * links$slope / total)
}
