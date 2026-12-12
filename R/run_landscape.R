## Linked patches. A landscape is a set of patches, each a scenario of its own,
## and the flows between them. It is run by the patches' own runners, one
## patch at a time. The landscape knows patches and a table of flows; what a
## kind of flow carries, and how, is that kind's own (see flow_kinds()).

##' Describe a landscape of linked patches
##'
##' A landscape is a set of patches and the flows that link them. Each patch is
##' a \code{\link{scenario}}: its own species, environment, numerics and events,
##' so patches can differ in anything a single run can. A flow says what passes
##' from one patch to another. \code{\link{run}} takes a landscape as it takes
##' a scenario.
##'
##' Nothing here is specific to a model, or to what flows. Every flow is one
##' row of the same table: the patch it leaves (\code{from}) and the patch it
##' reaches (\code{to}); its \code{type}, which says what it carries; which
##' part of the source it comes \code{out_of} and which part of the receiver
##' it goes \code{into}, each an index that the type reads; and its
##' \code{weight}, how strongly it joins the two.
##'
##' \code{flow} writes rows of that table. There are two kinds of flow:
##' \itemize{
##'   \item \code{"resource"} carries whatever the patches' environments count
##'     as a resource, during the run. In TF24 that is water in a soil layer,
##'     and \code{flow("ridge", "gully", "resource")} passes the part of each
##'     rain pulse the ridge's surface cannot hold to the gully.
##'   \item \code{"offspring"} says where a patch's seed lands: the share of
##'     it that reaches each patch, its own included. Together these flows are
##'     the landscape's dispersal matrix. They are read when a run is scored,
##'     not during it.
##' }
##'
##' The patches run over one span of time and share its clock, so they must
##' have the same \code{max_patch_lifetime}.
##'
##' Each patch stands for a share of the landscape, set by \code{area}.
##' Everything a patch reports is per unit of its own ground area, so an
##' amount that leaves one patch reaches another scaled by the ratio of their
##' areas: a patch three times the size of the one below it delivers three
##' times the depth it shed. A run's landscape-wide fitness weights each patch
##' by its share (see \code{\link{run}}).
##'
##' \code{\link{lattice_flows}} writes the flows of a regular grid of
##' patches, each joined to its neighbours.
##'
##' Flows that pass something during the run must lead one way. A landscape is
##' run patch by patch, each one whole, sources before the patches they feed,
##' so a loop of resource flows (one patch feeding another that feeds it back)
##' is refused. Offspring flows are read after the patches have run, so they
##' may go any way.
##'
##' A landscape is a plain list, and \code{run} checks it again, so a patch or
##' a flow can be changed in place.
##'
##' @param patches A list of \code{\link{scenario}}s, one per patch. Its names
##'   are the patches' names; an unnamed list is named \code{"1"}, \code{"2"},
##'   and so on. Or one scenario, copied as \code{n} or \code{layout} says.
##' @param ... For \code{landscape}, the flows between the patches, as
##'   \code{flow} returns them, or none for patches that run side by side
##'   unlinked. For \code{flow}, further values that its kind takes: a
##'   transition flow takes \code{transition}, and the others take none.
##' @param area The patches' areas, or any numbers in proportion to them,
##'   since only their ratios are read: one per patch, in the patches' order or
##'   named as they are. By default the patches are equal.
##' @param n With \code{patches} one scenario, the number of copies of it the
##'   landscape holds, named \code{"1"}, ..., \code{"n"}. One scenario given
##'   alone is one patch.
##' @param layout With \code{patches} one scenario, a character matrix of
##'   patch names: the landscape holds one copy per cell, named by the cells,
##'   and keeps the matrix, as \code{\link{lattice_flows}} takes it.
##' @param seed How seed is coupled between patches during the run, as
##'   \code{seed_coupling()} gives it. \code{NULL}, the default, is
##'   \code{seed_coupling()} wherever the landscape's solvers run it (as
##'   \code{"graph"}, or as finite patches): the seed rain is closed, the
##'   landscape's own dispersed seed, with none from outside, and each
##'   species' birth rate is only the solver's starting value. A seed rain
##'   prescribed from outside, at each patch's birth rate, is
##'   \code{seed_coupling(closed = FALSE)}. A landscape with no transitions
##'   and no seed coupling run under \code{as = "patches"} is run patch by
##'   patch, each whole, and there each patch's birth rate is its seed rain,
##'   prescribed.
##' @return A list of class \code{plant_landscape} with \code{patches}, the
##'   named scenarios; \code{flows}, a data frame with one row per flow
##'   (\code{from}, \code{to}, \code{type}, \code{out_of}, \code{into} and
##'   \code{weight}); and \code{area}, one number per patch. Given
##'   \code{layout} or \code{seed}, it keeps each as a field of that name.
##' @seealso \code{\link{run}}, \code{\link{scenario}},
##'   \code{\link{resource_pulse}}, \code{\link{lattice_flows}}
##' @export
##' @examples
##' p <- default_parameters("TF24", quiet = TRUE)
##' p$max_patch_lifetime <- 2
##' p <- add_strategies(p, trait_matrix(0.0825, "lma"))
##' ## Two patches under the same storms, the upper one on a shallow soil.
##' storms <- events(rainfall_pulse(time = c(0.5, 1, 1.5), depth = 0.06))
##' shallow <- Environment("TF24")
##' shallow$set_soil_layer_widths(c(0.05, 0.1, 0.15, 0.2, 0.25))
##' land <- landscape(
##'   list(ridge = scenario(p, shallow, events = storms),
##'        gully = scenario(p, Environment("TF24"), events = storms)),
##'   flow("ridge", "gully", "resource"))
##' \donttest{
##' res <- run(land)
##' res$transfers                         # what the ridge passed to the gully
##' res$patches$gully$offspring_production
##' }
landscape <- function(patches, ..., area = NULL, n = NULL, layout = NULL,
                      seed = NULL) {
  if (!is.null(n) || !is.null(layout) || inherits(patches, "plant_scenario")) {
    patches <- landscape_copies(patches, n, layout)
  }
  if (!is.null(seed) && !inherits(seed, "plant_seed_coupling")) {
    stop("`seed` is how seed is coupled between patches, as seed_coupling() ",
         "gives it, or NULL", call. = FALSE)
  }
  if (is.list(patches) && length(patches) > 0L && is.null(names(patches))) {
    names(patches) <- as.character(seq_along(patches))
  }
  flows <- list(...)
  if (!all(vapply(flows, inherits, logical(1), "plant_flows"))) {
    stop("A landscape's flows are rows of its flows table, as flow() returns ",
         "them", call. = FALSE)
  }
  flows <- bind_flows(c(list(empty_flows()), flows))
  check_landscape(patches, flows)
  area <- landscape_area(patches, area)

  seeded <- flows$from[flows$type == "offspring"]
  if (length(seeded) > 0L && !all(names(patches) %in% seeded)) {
    lost <- setdiff(names(patches), seeded)
    warning("With offspring flows given, seed lands only where one takes it, ",
            "and no offspring flow leaves ", paste(lost, collapse = ", "),
            ", so all the seed made there is lost. flow(\"", lost[[1L]],
            "\", \"", lost[[1L]], "\", \"offspring\") keeps a patch's seed ",
            "in it", call. = FALSE)
  }

  land <- structure(list(patches = patches, flows = flows, area = area),
                    class = "plant_landscape")
  ## A landscape has a `layout` or `seed` field only where one is given.
  if (!is.null(layout)) {
    land$layout <- layout
  }
  if (!is.null(seed)) {
    check_seed_coupling(seed, patches)
    land$seed <- seed
  }
  land
}

## A landscape's patches as copies of one scenario: `n` of them, named "1",
## ..., "n", or one per cell of `layout`, named by the cells.
landscape_copies <- function(patches, n, layout) {
  if (!inherits(patches, "plant_scenario")) {
    stop("`n` and `layout` make copies of one scenario, and `patches` is not ",
         "one", call. = FALSE)
  }
  if (!is.null(n) && !is.null(layout)) {
    stop("Give `n` or `layout`, not both: a layout has a patch per cell",
         call. = FALSE)
  }
  if (!is.null(layout)) {
    check_layout(layout)
    names <- as.vector(layout)
  } else {
    names <- as.character(seq_len(if (is.null(n)) 1L else check_count(n, "n")))
  }
  stats::setNames(rep(list(patches), length(names)), names)
}

## A layout: a character matrix of patch names, laid out as the patches lie.
check_layout <- function(layout) {
  if (!is.matrix(layout) || !is.character(layout) || length(layout) == 0L ||
      anyNA(layout) || any(layout == "") ||
      anyDuplicated(as.vector(layout)) > 0L) {
    stop("`layout` is a character matrix of the patches' names, laid out as ",
         "the patches lie, each name its own", call. = FALSE)
  }
  invisible(TRUE)
}

## The numbers of species the patches hold, each once.
species_counts <- function(patches) {
  unique(vapply(patches, function(sc) length(sc$p$strategies), integer(1)))
}

## Seed coupling whose per-species values match the patches' species.
check_seed_coupling <- function(seed, patches) {
  n <- species_counts(patches)
  lengths <- vapply(seed[c("dispersed", "store_lifetime", "bank_lifetime",
                           "release_period")], length, integer(1))
  if (any(lengths > 1L) && length(n) > 1L) {
    stop("seed_coupling() gives values per species, and the patches hold ",
         "different numbers of species (", paste(n, collapse = ", "), ")",
         call. = FALSE)
  }
  for (count in n) {
    seed_per_species(seed, count)
  }
  invisible(TRUE)
}

## The patches' areas, one per patch and named as the patches are, from what
## a landscape was given: nothing (equal patches), a number per patch in
## order, or numbers named for the patches.
landscape_area <- function(patches, area) {
  if (is.null(area)) {
    area <- rep(1, length(patches))
  }
  if (!is.numeric(area) || length(area) != length(patches) ||
      !all(is.finite(area)) || any(area <= 0)) {
    stop("`area` is one positive number for each of the ", length(patches),
         " patch(es)", call. = FALSE)
  }
  if (is.null(names(area))) {
    names(area) <- names(patches)
  }
  if (!setequal(names(area), names(patches))) {
    stop("`area` is named for ", paste(names(area), collapse = ", "),
         ", and the patches are ", paste(names(patches), collapse = ", "),
         call. = FALSE)
  }
  area[names(patches)]
}

## Whether patches and flows make a landscape that can be run. Called where one
## is made and again where it is run, since either part can be changed between.
check_landscape <- function(patches, flows) {
  if (!is.list(patches) || length(patches) == 0L ||
      !all(vapply(patches, inherits, logical(1), "plant_scenario"))) {
    stop("`patches` must be a list of scenarios, as scenario() returns them",
         call. = FALSE)
  }
  if (is.null(names(patches)) || anyNA(names(patches)) ||
      any(names(patches) == "") || anyDuplicated(names(patches)) > 0L) {
    stop("Every patch needs a name of its own", call. = FALSE)
  }
  lifetimes <- vapply(patches, function(sc) sc$p$max_patch_lifetime, numeric(1))
  if (length(unique(lifetimes)) > 1L) {
    stop("The patches of a landscape run over one span of time, and these have ",
         "max_patch_lifetime ", paste(format(lifetimes), collapse = ", "),
         call. = FALSE)
  }

  if (!is.data.frame(flows) ||
      !all(names(empty_flows()) %in% names(flows))) {
    stop("A landscape's flows are rows of its flows table, as flow() returns ",
         "them", call. = FALSE)
  }
  check_flows(flows)
  unknown <- setdiff(c(flows$from, flows$to), names(patches))
  if (length(unknown) > 0L) {
    stop("A flow names ", paste0("\"", unknown, "\"", collapse = ", "),
         ", which is not a patch of this landscape (",
         paste(names(patches), collapse = ", "), ")", call. = FALSE)
  }
  check_spreading(patches, flows)
  landscape_order(names(patches), flows_during_run(flows))
  invisible(TRUE)
}

## What the rows of a flows table must satisfy, whichever patches they join:
## what holds of any flow, then what each kind asks of its own rows.
check_flows <- function(flows) {
  if (nrow(flows) == 0L) {
    return(invisible(TRUE))
  }
  if (!is.character(flows$from) || !is.character(flows$to) ||
      anyNA(flows$from) || anyNA(flows$to)) {
    stop("A flow's `from` and `to` are patch names", call. = FALSE)
  }
  kinds <- flow_kinds()
  if (!is.character(flows$type) || anyNA(flows$type)) {
    stop("A flow's `type` is the name of its kind: one of ",
         paste(names(kinds), collapse = ", "), call. = FALSE)
  }
  unknown <- setdiff(flows$type, names(kinds))
  if (length(unknown) > 0L) {
    stop("\"", unknown[[1L]], "\" is not a kind of flow; the kinds are ",
         paste(names(kinds), collapse = ", "), call. = FALSE)
  }
  if (!is_index(flows$out_of) || !is_index(flows$into)) {
    stop("A flow's `out_of` and `into` are indices, counted from 1",
         call. = FALSE)
  }
  if (!is.numeric(flows$weight) || !all(is.finite(flows$weight)) ||
      any(flows$weight < 0)) {
    stop("A flow's `weight` is a finite number, zero or more", call. = FALSE)
  }
  for (kind in unique(flows$type)) {
    kinds[[kind]]$check(flows[flows$type == kind, , drop = FALSE])
  }
  invisible(TRUE)
}

## A whole number an index can be: finite, at least 1 and within an integer.
is_index <- function(x) {
  is.numeric(x) && all(is.finite(x)) && all(x >= 1) && all(x == round(x)) &&
    all(x <= .Machine$integer.max)
}

## Flows tables stacked into one. A kind may give its rows columns of its
## own, which the other kinds' rows hold as NA.
bind_flows <- function(tables) {
  columns <- unique(unlist(lapply(tables, names)))
  tables <- lapply(tables, function(x) {
    x <- as.data.frame(x)
    for (column in setdiff(columns, names(x))) {
      x[[column]] <- rep(NA, nrow(x))
    }
    x[columns]
  })
  flows <- do.call(rbind, tables)
  rownames(flows) <- NULL
  structure(flows, class = c("plant_flows", "data.frame"))
}

## The kinds of flow, by the name a flow's `type` holds. Every kind has
## `check(flows)`, which refuses rows of this kind that make no sense for it,
## beyond what check_flows() asks of all, and `columns`, the names of any
## columns its rows carry beyond the table's own (flow() takes a value for
## each and refuses any other).
##
## A kind that passes something during the run has two more functions, and the
## landscape's run reads it through these alone:
##   leaving(result, flow)   -- what a patch that has run let go by `flow`, one
##                              row of the flows table: a data frame of `time`
##                              and `amount`, per unit of that patch's area and
##                              before the flow's weight;
##   arriving(scenario, arrivals) -- the receiving patch's scenario with the
##                              amounts in `arrivals` (rows of the transfers
##                              table, in time order, per unit of this
##                              patch's area) added to it, before it runs.
## Each patch is run whole, sources first, so the flows of such a kind must
## lead one way: run.plant_landscape() refuses a loop of them.
##
## A kind without the two is not passed during the run. The offspring kind is
## one: its flows are read when the run is scored (landscape_scores()), so
## they may form any graph, a patch's flow into itself included.
flow_kinds <- function() {
  list(resource = list(columns = character(0),
                       check = resource_flow_check,
                       leaving = resource_leaving,
                       arriving = resource_arriving),
       offspring = list(columns = character(0),
                        check = offspring_flow_check),
       transition = list(columns = "transition",
                         check = transition_flow_check))
}

## The flows that pass something during the run, which order the patches.
flows_during_run <- function(flows) {
  kinds <- flow_kinds()
  passes <- vapply(kinds, function(kind) is.function(kind$leaving), logical(1))
  flows[flows$type %in% names(kinds)[passes], , drop = FALSE]
}

## "A resource flow", "An offspring flow".
a_flow <- function(type) {
  paste0(if (grepl("^[aeiou]", type)) "An " else "A ", type, " flow")
}

## Weights that are shares of what leaves one source: each at most 1, and
## those out of one source summing to at most 1. `source` names each row's.
check_shares <- function(flows, source, what) {
  if (any(flows$weight > 1 + 1e-12)) {
    stop(a_flow(flows$type[[1L]]), "'s `weight` is a share of ", what,
         ", between 0 and 1", call. = FALSE)
  }
  leaving <- tapply(flows$weight, source, sum)
  if (any(leaving > 1 + 1e-12)) {
    stop("The flows out of ", names(leaving)[leaving > 1 + 1e-12][[1L]],
         " have weights summing to more than 1, which passes on more than ",
         what, call. = FALSE)
  }
}

## A resource leaves one patch's environment for another's, and no more of it
## arrives than left.
resource_flow_check <- function(flows) {
  if (any(flows$from == flows$to)) {
    stop("A resource flows between two patches; \"",
         flows$from[flows$from == flows$to][[1L]],
         "\" cannot flow into itself", call. = FALSE)
  }
  check_shares(flows, paste("resource", flows$out_of, "of patch",
                            paste0("\"", flows$from, "\"")),
               "what the patch sheds")
}

## Seed produced in one patch lands in another, or stays. The link is the
## same for every species: how readily a species' seed travels is the
## species', not the link's, so an offspring flow names no species.
offspring_flow_check <- function(flows) {
  if (any(flows$out_of != 1L) || any(flows$into != 1L)) {
    stop("An offspring flow joins two patches for every species alike; it ",
         "takes no `out_of` or `into`", call. = FALSE)
  }
  check_shares(flows, paste("patch", paste0("\"", flows$from, "\"")),
               "the seed the patch produces")
}

## A transition undergone in one patch spreads to another with a probability:
## the weight. It is read by finite patches run in lockstep, at each exchange
## of seed, so it may form any graph, but a patch does not spread to itself.
transition_flow_check <- function(flows) {
  if (is.null(flows$transition) || !is.character(flows$transition) ||
      anyNA(flows$transition) || any(flows$transition == "")) {
    stop("A transition flow names the transition that spreads by it: give ",
         "`transition`, the name of a transition of both patches", call. = FALSE)
  }
  if (any(flows$from == flows$to)) {
    stop("A transition spreads between two patches; \"",
         flows$from[flows$from == flows$to][[1L]],
         "\" cannot spread to itself", call. = FALSE)
  }
  if (any(flows$out_of != 1L) || any(flows$into != 1L)) {
    stop("A transition flow joins two patches as wholes; it takes no ",
         "`out_of` or `into`", call. = FALSE)
  }
  if (any(flows$weight > 1)) {
    stop("A transition flow's `weight` is the probability that the transition ",
         "spreads, between 0 and 1", call. = FALSE)
  }
  invisible(TRUE)
}

## Transition flows name transitions both patches they join have.
check_spreading <- function(patches, flows) {
  flows <- flows[flows$type == "transition", , drop = FALSE]
  for (i in seq_len(nrow(flows))) {
    for (patch in c(flows$from[[i]], flows$to[[i]])) {
      own <- vapply(scenario_transitions(patches[[patch]]), `[[`, character(1),
                    "name")
      if (!(flows$transition[[i]] %in% own)) {
        stop("A transition flow from \"", flows$from[[i]], "\" to \"",
             flows$to[[i]], "\" spreads \"", flows$transition[[i]],
             "\", which patch \"", patch, "\" has no transition of that name",
             call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}

## What each pulse into the pool shed: the amount its pool could not hold, at
## the pulses that shed any.
resource_leaving <- function(result, flow) {
  log <- result$event_log
  pulses <- which(log$type == "resource_pulse" &
                    log$target_index == flow$out_of)
  shed <- vapply(log$applied[pulses], function(a) a[[2L]], numeric(1))
  data.frame(time = log$time[pulses], amount = shed)[shed > 0, , drop = FALSE]
}

## Each amount arrives as a pulse into the receiver's pool at its instant,
## after the receiver's own events there.
resource_arriving <- function(scenario, arrivals) {
  scenario$events <- events(scenario$events,
                            resource_pulse(arrivals$time, arrivals$into,
                                           arrivals$amount))
  scenario
}

##' @param from,to The names of the patch the flow leaves and the patch it
##'   reaches.
##' @param type The kind of flow, which says what it carries:
##'   \code{"resource"}, \code{"offspring"} or \code{"transition"}.
##' @param out_of Which part of \code{from}'s patch the flow comes out of, an
##'   index that its kind reads. For a resource flow, a resource pool of the
##'   environment, as \code{\link{resource_pulse}} counts them: TF24's are its
##'   soil layers, so 1 is the surface. An offspring flow reads none.
##' @param into Which part of \code{to}'s patch it goes into, read the same
##'   way; by default the same index.
##' @param weight How strongly the flow joins the two patches: what leaves
##'   \code{from} is multiplied by it on the way to \code{to}. For a resource
##'   flow, the share of what \code{from} sheds that reaches \code{to}; for an
##'   offspring flow, the share of \code{from}'s seed that lands in \code{to}.
##'   Both are between 0 and 1.
##' @details \code{flow}'s arguments are vectorised over everything but
##'   \code{type}, so several flows of one kind are one call.
##' @section Resource flows:
##'   A resource flow links two patches by what a resource pool cannot hold. A
##'   resource pulse is capped at what its pool can take, and the rest is shed
##'   (\code{\link{resource_pulse}}). With a flow out of that pool, the shed
##'   amount, times \code{weight}, becomes a pulse into the receiving patch's
##'   pool at the same instant, after any pulse the receiver has of its own at
##'   that instant. The receiver may shed it in turn, and pass it on down its
##'   own flows. The weights of the flows out of one pool sum to at most 1;
##'   what they leave over leaves the landscape. Between patches of unequal
##'   area the pulse that arrives is the share times the ratio of the areas,
##'   so that the water arriving is the water that left.
##'
##'   Only what a pulse sheds is passed. A resource a patch loses in any other
##'   way stays lost to the landscape: in TF24, the run-off and drainage of
##'   rain given as a continuous rate (the \code{rainfall} driver) are not
##'   passed on, so a patch whose rain all comes that way passes nothing. Nor
##'   does a flow out of a pool that no pulse reaches, or that the patch's
##'   environment does not have; a flow into a pool the receiving environment
##'   does not have stops the run at that patch.
##' @section Offspring flows:
##'   An offspring flow says what share of the seed produced in \code{from}
##'   lands in \code{to}. A patch may flow into itself, the share of its seed
##'   that stays, and two patches may each feed the other. The shares out of
##'   one patch sum to at most 1, and what they leave over is lost. An
##'   offspring flow joins two patches for every species alike, so it takes no
##'   \code{out_of} or \code{into}.
##'
##'   These flows are the landscape's dispersal matrix, and they are read when
##'   a run is scored: a landscape's net reproduction ratio is the dominant
##'   eigenvalue of the next-generation matrix they make with the patches' own
##'   ratios (see \code{\link{run}}). A patch's ratio already counts the seed
##'   lost in dispersal (the strategy's \code{S_D}), so a share is of the seed
##'   that survives it.
##'
##'   With no offspring flows, seed is taken to land evenly over the
##'   landscape, each patch receiving its share of the area from every patch.
##'   Once any is given, seed lands only where a flow takes it: a patch with
##'   no offspring flow out of it loses all its seed, and \code{landscape}
##'   warns of one.
##'
##'   On a landscape run patch by patch, each whole, they do not pass seed
##'   between patches during the run. Each patch's residents arrive at the
##'   birth rates its own \code{Parameters} give, a prescribed rain, and
##'   finding the birth rates that the residents' own seed would supply is
##'   left to whatever calls \code{run}. A share is of a patch's whole seed
##'   output, so between patches of unequal area the seed arriving per unit
##'   area of \code{to} is the share, times the seed produced per unit area of
##'   \code{from}, times the area of \code{from} over the area of \code{to}.
##'
##'   Patches run as finite patches under closed seed coupling (\code{seed =
##'   seed_coupling()}, which a landscape given no seed coupling has there)
##'   do pass seed by these flows: at every exchange, the dispersed share of
##'   each patch's seed output lands by them.
##' @section Transition flows:
##'   A transition flow, \code{flow(from, to, "transition", weight = 0.3,
##'   transition = "stand-replacing")}, is the probability \code{weight} that
##'   the named transition, undergone in \code{from}, spreads to \code{to} at
##'   the next exchange of seed between finite patches. Both patches must have
##'   a transition of that name; \code{to} undergoes its own. A transition
##'   that spreads spreads on at the same instant, so a disturbance reaches
##'   every patch it will at one exchange.
##' @rdname landscape
##' @export
flow <- function(from, to, type, out_of = 1L, into = out_of, weight = 1, ...) {
  kinds <- flow_kinds()
  if (missing(type) || !is.character(type) || length(type) != 1L ||
      !(type %in% names(kinds))) {
    stop("`type` is the kind of flow: one of ",
         paste0("\"", names(kinds), "\"", collapse = ", "), call. = FALSE)
  }
  ## A value no kind asked for is refused, so a misspelt argument cannot
  ## become a column nobody reads.
  extra <- list(...)
  own <- kinds[[type]]$columns
  takes <- if (length(own) == 0L) "no further values" else paste(own, collapse = ", ")
  if (length(extra) > 0L &&
      (is.null(names(extra)) || any(names(extra) == ""))) {
    stop(a_flow(type), " takes ", takes, "; it was given a value with no ",
         "name", call. = FALSE)
  }
  if (!all(names(extra) %in% own) || anyDuplicated(names(extra)) > 0L) {
    stop(a_flow(type), " takes ", takes, "; it was given ",
         paste(names(extra)[!(names(extra) %in% own) | duplicated(names(extra))],
               collapse = ", "),
         call. = FALSE)
  }
  if (length(from) == 0L && length(to) == 0L) {
    return(empty_flows())
  }
  n <- max(length(from), length(to), length(out_of), length(into),
           length(weight), lengths(extra))
  recycle <- function(x, what) {
    if (!(length(x) %in% c(1L, n)) || !is.atomic(x)) {
      stop("'", what, "' must be a vector of length 1",
           if (n > 1L) paste(" or", n), call. = FALSE)
    }
    rep_len(x, n)
  }
  if (!is_index(out_of) || !is_index(into)) {
    stop("`out_of` and `into` are indices, counted from 1", call. = FALSE)
  }
  flows <- new_flows(recycle(from, "from"), recycle(to, "to"), type,
                     recycle(as.integer(out_of), "out_of"),
                     recycle(as.integer(into), "into"),
                     recycle(weight, "weight"))
  for (column in names(extra)) {
    flows[[column]] <- recycle(extra[[column]], column)
  }
  check_flows(flows)
  flows
}

## The flows table: one row per flow, the same columns whatever is carried.
new_flows <- function(from, to, type, out_of, into, weight) {
  structure(data.frame(from = from, to = to, type = rep(type, length(from)),
                       out_of = out_of, into = into, weight = weight,
                       stringsAsFactors = FALSE),
            class = c("plant_flows", "data.frame"))
}

empty_flows <- function() {
  new_flows(character(0), character(0), character(0), integer(0), integer(0),
            numeric(0))
}

## The order the patches run in: every patch after the patches that feed it,
## and otherwise as given. Refuses a loop, which no such order satisfies.
landscape_order <- function(patches, flows) {
  order <- character(0)
  remaining <- patches
  while (length(remaining) > 0L) {
    fed <- unique(flows$to[flows$from %in% remaining])
    ready <- setdiff(remaining, fed)
    if (length(ready) == 0L) {
      stop("The flows between ", paste(remaining, collapse = ", "),
           " form a loop. A landscape is run one patch at a time, sources ",
           "first, so its flows must lead one way", call. = FALSE)
    }
    order <- c(order, ready)
    remaining <- setdiff(remaining, ready)
  }
  order
}

##' @export
print.plant_landscape <- function(x, ...) {
  cat(sprintf("<plant_landscape> %d patch(es): %s; %d flow(s)\n",
              length(x$patches), paste(names(x$patches), collapse = ", "),
              nrow(x$flows)))
  invisible(x)
}

##' @rdname run
##' @export
run.plant_landscape <- function(x, ..., as = "patches", until = NULL,
                                from = NULL, record = character(0),
                                refine_schedule = FALSE,
                                method = c("deterministic", "stochastic"),
                                threads = getOption("plant.threads", 1L)) {
  no_more_arguments(...)
  method <- match.arg(method)
  threads <- check_threads(threads)
  solver <- landscape_solver(as)
  graph <- inherits(solver, "plant_graph_settings")
  ## Under the default, as = "patches", a landscape with no transitions and no
  ## seed coupling is run patch by patch, below, each patch at its birth rate.
  ## Settings given for either solver select that solver.
  modelled <- graph || inherits(as, "plant_landscape_solver") ||
    !is.null(x[["seed"]]) || length(landscape_transitions(x)) > 0L
  if (modelled) {
    x <- patch_age_as_transition(x)
    ## No seed comes from outside the landscape unless it is asked for, with
    ## seed_coupling(closed = FALSE).
    x$seed <- x[["seed"]] %||% seed_coupling()
  }
  if (graph) {
    return(run_trajectory_graph(x, solver, until = until, from = from,
                                record = record,
                                refine_schedule = refine_schedule,
                                method = method, threads = threads))
  }
  if (modelled) {
    check_landscape_model(x, method)
    if (coupled_landscape(x)) {
      check_coupled(x, solver, from, refine_schedule, record)
      return(run_coupled_patches(x, solver, until, record, threads))
    }
    check_uncoupled(solver, from, refine_schedule, record)
    return(run_finite_patches(x, solver, until, record, threads))
  }
  if (!is.null(until) || !is.null(from)) {
    stop("A landscape's patches are each run whole, one after another; it ",
         "cannot take `until` or `from`", call. = FALSE)
  }

  check_landscape(x$patches, x$flows)
  area <- landscape_area(x$patches, x$area)

  kinds <- flow_kinds()
  passing <- flows_during_run(x$flows)
  results <- list()
  passed <- empty_transfers()
  for (patch in landscape_order(names(x$patches), passing)) {
    arriving <- passed[passed$to == patch, , drop = FALSE]
    arriving <- arriving[order(arriving$time), , drop = FALSE]
    ## An error here is the patch's, so it is reported under its name.
    results[[patch]] <- tryCatch({
      sc <- x$patches[[patch]]
      for (kind in unique(arriving$type)) {
        sc <- kinds[[kind]]$arriving(sc, arriving[arriving$type == kind, , drop = FALSE])
      }
      run(sc, record = record, refine_schedule = refine_schedule,
          method = method, threads = threads)
    }, error = function(e) {
      stop("Patch \"", patch, "\"",
           if (nrow(arriving) > 0L) ", with what flowed into it",
           ": ", conditionMessage(e), call. = FALSE)
    })
    passed <- rbind(passed, transfers_out_of(patch, results[[patch]], passing,
                                             kinds, area))
  }

  ## In time order; transfers at one instant keep the order their patches ran in.
  passed <- passed[order(passed$time), , drop = FALSE]
  rownames(passed) <- NULL
  new_landscape_run(x, results[names(x$patches)], passed, method)
}

## The names of the transitions any patch of a landscape has.
landscape_transitions <- function(x) {
  if (!is.list(x$patches)) {
    return(character(0))
  }
  unique(unlist(lapply(x$patches, function(sc) {
    vapply(scenario_transitions(sc), `[[`, character(1), "name")
  })))
}

## What both of the landscape's solvers ask of a landscape with transitions or
## seed coupling, refused by name.
check_landscape_model <- function(x, method) {
  check_landscape(x$patches, x$flows)
  if (!is.null(x[["layout"]])) {
    check_layout(x$layout)
    if (!setequal(as.vector(x$layout), names(x$patches))) {
      stop("The landscape's `layout` names patches other than its own",
           call. = FALSE)
    }
  }
  if (!is.null(x[["seed"]])) {
    if (!inherits(x$seed, "plant_seed_coupling")) {
      stop("A landscape's `seed` is what seed_coupling() gives, or NULL",
           call. = FALSE)
    }
    check_seed_coupling(x$seed, x$patches)
  }
  for (patch in names(x$patches)) {
    p <- x$patches[[patch]]$p
    if (length(scenario_transitions(x$patches[[patch]])) > 0L &&
        !identical(p$fitness_weighting, "none")) {
      stop("Patch \"", patch, "\" has transitions, so its fitness weighting ",
           "must be \"none\", and it is \"", p$fitness_weighting, "\": its ",
           "transitions carry disturbance, which the patch-age weighting ",
           "would count again. Set p$fitness_weighting <- \"none\"",
           call. = FALSE)
    }
  }
  if (identical(method, "stochastic")) {
    stop("The landscape's solvers take method = \"deterministic\" only, for ",
         "now", call. = FALSE)
  }
  invisible(TRUE)
}

## A landscape's result: its patches' results, what passed between them, and
## the landscape-wide fitness those results give.
new_landscape_run <- function(landscape, patches, transfers, method,
                              mutants = NULL) {
  scores <- landscape_scores(landscape, patches)
  structure(list(landscape = landscape, patches = patches,
                 transfers = transfers,
                 offspring_production = scores$offspring_production,
                 net_reproduction_ratios = scores$net_reproduction_ratios,
                 mutants = mutants, method = method),
            class = "plant_landscape_run")
}

## Each species' fitness over the whole landscape, from its patches' results.
##
## offspring_production is the seed produced per unit of the landscape's area:
## the patches' values, each weighted by its patch's share of the area.
##
## net_reproduction_ratios is the dominant eigenvalue of the next-generation
## matrix. A seed arriving in patch j leaves R_j offspring, the patch's own
## ratio, and the share S_ij of them lands in patch i, so the matrix is
## S diag(R). With seed landing evenly (no offspring flows) every column of S
## is the patches' shares of the area, and the eigenvalue is the patches'
## ratios weighted by those shares, which is what is computed then. A species
## whose ratio is not a finite number in some patch has none (NA).
##
## The value means what the patches' ratios mean. Under the "patch_age" and
## "window" weightings a patch's ratio is offspring per seed arriving, and the
## eigenvalue is the factor by which seed multiplies over a generation. Under
## "none" a patch's ratio is its seed output over the whole run per unit of
## birth rate, which grows with the run's length, and so does the eigenvalue.
##
## Both mean something only where the patches' values are of one thing, so
## they are NULL where the patches differ in species or in how they score.
landscape_scores <- function(landscape, results) {
  field <- function(name) lapply(results, function(r) r[[name]])
  produced <- field("offspring_production")
  ratios <- field("net_reproduction_ratios")
  if (any(lengths(produced) == 0L) || any(lengths(ratios) == 0L) ||
      !same_species_scored_alike(results)) {
    return(list(offspring_production = NULL, net_reproduction_ratios = NULL))
  }
  area <- landscape_area(landscape$patches, landscape$area)
  share <- area / sum(area)
  ratios <- do.call(cbind, ratios)            # species by patches
  evenly <- !any(landscape$flows$type == "offspring")
  shares <- offspring_shares(landscape$flows, area)
  list(offspring_production = as.numeric(do.call(cbind, produced) %*% share),
       net_reproduction_ratios = vapply(seq_len(nrow(ratios)), function(i) {
         if (!all(is.finite(ratios[i, ]))) {
           return(NA_real_)
         }
         if (evenly) {
           return(sum(ratios[i, ] * share))
         }
         next_generation <- shares %*% diag(ratios[i, ], nrow = ncol(ratios))
         dominant_eigenvalue(next_generation)
       }, numeric(1)))
}

## Where seed lands: a patches-by-patches matrix whose entry [to, from] is the
## share of the seed produced in `from` that lands in `to`. The offspring
## flows give it; with none, seed lands evenly, every patch receiving its
## share of the area.
offspring_shares <- function(flows, area) {
  patches <- names(area)
  flows <- flows[flows$type == "offspring", , drop = FALSE]
  if (nrow(flows) == 0L) {
    return(matrix(area / sum(area), length(patches), length(patches),
                  dimnames = list(to = patches, from = patches)))
  }
  shares <- matrix(0, length(patches), length(patches),
                   dimnames = list(to = patches, from = patches))
  for (i in seq_len(nrow(flows))) {
    shares[flows$to[[i]], flows$from[[i]]] <-
      shares[flows$to[[i]], flows$from[[i]]] + flows$weight[[i]]
  }
  shares
}

## The strategies of `p` as the species they are: each one's class and
## fields, less its birth rate, what a run records and its control. Two
## patches whose strategies differ only in those hold the same species: a
## birth rate is how much seed arrives, not what grows from it, and a
## strategy's control is replaced by its patch's when the patch is built.
species_of <- function(p) {
  not_the_species <- c("birth_rate_x", "birth_rate_y", "is_variable_birth_rate",
                       "collect_all_auxiliary", "control")
  lapply(p$strategies, function(s) {
    list(class(s), unclass(s)[setdiff(names(s), not_the_species)])
  })
}

## Whether every patch's result is of the same strategies, in the same order,
## under the same fitness weighting. Birth rates may differ: a patch's ratio
## is per seed arriving, and its seed output is what it is at its own rate.
## So may what a run records, which changes no result.
same_species_scored_alike <- function(results) {
  scored <- lapply(results, function(r) {
    p <- r$mutants %||% r$scenario$p
    list(species_of(p),
         p$fitness_weighting, p$fitness_window_start, p$fitness_window_end,
         p$fitness_window_weight_x, p$fitness_window_weight_y)
  })
  all(vapply(scored[-1L], identical, logical(1), scored[[1L]]))
}

## Invaders against a resident landscape: in each patch they run in what that
## patch's resident recorded, what flowed into it included, and they change
## nothing that flows. run_mutant() uses a patch's result up, so every patch is
## checked before any is touched.
run_mutant_landscape <- function(resident, p, constant) {
  if (is_finite_patches_run(resident)) {
    return(run_mutant_finite(resident, p, constant))
  }
  if (!is.null(resident$mutants)) {
    stop("`resident` must be a resident landscape's run, as run() returns",
         call. = FALSE)
  }
  patches <- names(resident$patches)
  each <- if (inherits(p, "Parameters")) {
    lapply(resident$patches, function(r) invaders_in(r$scenario$p, p))
  } else {
    p
  }
  if (!is.list(each) || inherits(each, "Parameters") ||
      anyDuplicated(names(each)) > 0L || !setequal(names(each), patches) ||
      !all(vapply(each, inherits, logical(1), "Parameters"))) {
    stop("`p` is the invaders' Parameters, or a list of one for each patch, ",
         "named as the patches are (", paste(patches, collapse = ", "), ")",
         call. = FALSE)
  }
  each <- each[patches]
  for (patch in patches) {
    r <- resident$patches[[patch]]
    refuse <- function(...) stop("Patch \"", patch, "\" ", ..., call. = FALSE)
    if (identical(r$method, "stochastic")) {
      refuse("was run by the stochastic solver, which keeps no recording for ",
             "invaders to run in")
    }
    if (solver_is_gone(r)) {
      refuse("was read back without its solver: run the landscape again, as ",
             "run(res$landscape)")
    }
    if (!is.null(r$mutants)) {
      refuse("already holds invaders: run the landscape again")
    }
    tryCatch(as_solver(r), error = function(e) {
      stop("Patch \"", patch, "\": ", conditionMessage(e), call. = FALSE)
    })
    if (!identical(class(each[[patch]]), class(r$scenario$p))) {
      refuse("runs ", class(r$scenario$p)[[1L]], ", and its invaders are ",
             class(each[[patch]])[[1L]])
    }
  }
  invaded <- list()
  for (patch in patches) {
    invaded[[patch]] <- tryCatch(
      run_mutant(resident$patches[[patch]], each[[patch]], constant),
      error = function(e) {
        stop("Patch \"", patch, "\": ", conditionMessage(e),
             if (length(invaded) > 0L) {
               paste0(". Invaders had already run in ",
                      paste(names(invaded), collapse = ", "),
                      ", so this landscape's run is used up: run the ",
                      "landscape again")
             }, call. = FALSE)
      })
  }
  new_landscape_run(resident$landscape, invaded, resident$transfers,
                    resident$method, mutants = each)
}

## The invaders `p` holds, as one patch runs them: `p`'s strategies under the
## patch's own Parameters, introduced at every time its residents were. That
## is what add_mutant() makes of the patch's Parameters, so each patch keeps
## its own fitness weighting and schedule.
invaders_in <- function(patch_p, p) {
  if (!identical(class(p), class(patch_p))) {
    return(p)   # refused by name in run_mutant_landscape()
  }
  ret <- patch_p
  ret$strategies <- p$strategies
  times <- unique(sort(unlist(patch_p$node_schedule_times)))
  ret$node_schedule_times <- rep(list(times), length(p$strategies))
  ret
}

## Every amount passed between patches: when, from where to where, and how
## much reached the receiver.
empty_transfers <- function() {
  data.frame(time = numeric(0), from = character(0), to = character(0),
             type = character(0), out_of = integer(0), into = integer(0),
             amount = numeric(0), stringsAsFactors = FALSE)
}

## What a patch that has run passes down each of its flows: the flow's weight
## times each amount its kind says left by it. A kind reports amounts per unit
## of the source's area, and a transfer is per unit of the receiver's.
transfers_out_of <- function(patch, result, flows, kinds, area) {
  flows <- flows[flows$from == patch, , drop = FALSE]
  out <- lapply(seq_len(nrow(flows)), function(i) {
    flow <- flows[i, , drop = FALSE]
    left <- tryCatch(kinds[[flow$type]]$leaving(result, flow), error = function(e) {
      stop("Patch \"", patch, "\", in what left it by a ", flow$type,
           " flow: ", conditionMessage(e), call. = FALSE)
    })
    if (!is.data.frame(left) || !all(c("time", "amount") %in% names(left)) ||
        !all(is.finite(left$time)) || !all(is.finite(left$amount)) ||
        any(left$amount < 0)) {
      stop("Patch \"", patch, "\" reported what left it by a ", flow$type,
           " flow as something other than finite times and finite, ",
           "non-negative amounts", call. = FALSE)
    }
    n <- nrow(left)
    data.frame(time = left$time, from = rep(patch, n), to = rep(flow$to, n),
               type = rep(flow$type, n), out_of = rep(flow$out_of, n),
               into = rep(flow$into, n),
               amount = flow$weight * left$amount * area[[patch]] / area[[flow$to]],
               stringsAsFactors = FALSE)
  })
  do.call(rbind, c(list(empty_transfers()), out))
}

##' @export
print.plant_landscape_run <- function(x, ...) {
  if (is_finite_patches_run(x)) {
    return(print_finite_patches(x))
  }
  cat(sprintf("<plant_landscape_run> %d patch(es)%s%s, %d transfer(s) between them\n",
              length(x$patches),
              if (identical(x$method, "stochastic")) " (stochastic)" else "",
              if (is.null(x$mutants)) "" else ", invaded",
              nrow(x$transfers)))
  if (!is.null(x$offspring_production)) {
    cat("  over the landscape: offspring_production",
        format(x$offspring_production, digits = 4),
        "; net_reproduction_ratios",
        format(x$net_reproduction_ratios, digits = 4), "\n")
  }
  for (patch in names(x$patches)) {
    cat("  ", patch, ": ", sep = "")
    print(x$patches[[patch]])
  }
  invisible(x)
}

##' @rdname tidy.plant_run
##' @export
tidy.plant_landscape_run <- function(x, ...) {
  if (is_finite_patches_run(x)) {
    return(tidy_finite_patches(x))
  }
  lapply(x$patches, tidy, ...)
}
