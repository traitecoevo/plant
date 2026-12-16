
source(
  file.path(
    rprojroot::find_testthat_root_file(),
    "FF16_reference", "make_reference_plant.R")
)

# Edition-3 replacement for the deprecated `expect_is()`. Preserves the exact
# `inherits()` semantics expect_is relied on (works for S3/R6/RcppR6 classes as
# well as base types such as "list"/"numeric"/"matrix"), while giving a useful
# failure message. Using this avoids the per-call-site ambiguity of choosing
# between expect_s3_class / expect_type / expect_s4_class across ~70 sites.
expect_inherits <- function(object, class, info = NULL, label = NULL) {
  act <- testthat::quasi_label(rlang::enquo(object), label, arg = "object")
  testthat::expect(
    inherits(act$val, class),
    sprintf("%s does not inherit from `%s`; its class is `%s`.",
            act$lab, paste(class, collapse = "/"),
            paste(class(act$val), collapse = "/")),
    info = info
  )
  invisible(act$val)
}

# Compare two `Internals` reference objects by value. Edition-3 waldo recurses
# into the underlying C++ `.ptr`, which differs between two equivalent-but-distinct
# objects; comparing the exposed numeric bindings instead asserts equality of the
# *state* (which is what edition 2 effectively compared for these reference types).
expect_equal_internals <- function(object, expected, ...) {
  to_state <- function(x) list(states = x$states, rates = x$rates, auxs = x$auxs)
  expect_equal(to_state(object), to_state(expected), ...)
}

# One compute_rates call on a standalone TF24 individual, returning its named
# aux vector. The cheapest probe of the hydraulic path there is: no run, no
# patch, one leaf optimisation. Shared by test-tf24-root-pars.R and
# test-tf24-stem-hydraulics.R.
#
# `soil_theta` is soil water content per layer (m^3 m^-3) -- note that this is
# an entirely different `theta` from the strategy's `pars$theta`, which is leaf
# area per sapwood area. Both are reachable in the same session; the argument is
# named for the one it is.
tf24_probe <- function(strategy, soil_theta, height = 5) {
  ind <- TF24_Individual(strategy)
  ind$set_state("height", height)
  env <- TF24_Environment()
  env$set_soil_number_of_depths(length(soil_theta))
  env$set_soil_water_state(soil_theta)
  ind$compute_rates(env)
  stats::setNames(ind$internals$auxs, ind$aux_names)
}

# plant's testing parameter set, quietly: today's C++ defaults with the frozen
# trade-off functions attached (see ?default_parameters). Every test that builds
# strategies from traits uses this rather than base_parameters(), which
# attaches no trade-offs, so the goldens and baselines keep their numbers.
testing_parameters <- function(model) {
  default_parameters(model, quiet = TRUE)
}

# Every model plant ships, for tests that check something of all of them.
all_models <- c("FF16", "K93", "TF24", "TF24f", "TF24t", "TF24w")

# One FF16 species at the testing parameters, run for `lifetime` years on the
# default node schedule.
ff16_parameters <- function(lifetime) {
  p <- testing_parameters("FF16")
  p$max_patch_lifetime <- lifetime
  p$node_schedule_times <- list()
  add_strategies(p, trait_matrix(0.0825, "lma"))
}

# A one-species stand's node schedule thinned to `n` introductions spread
# evenly over the one it carries, its first and last kept: a cheaper stand on
# the same span of birth dates.
thin_node_schedule <- function(p, n) {
  stopifnot(length(p$node_schedule_times) == 1L)
  full <- p$node_schedule_times[[1]]
  p$node_schedule_times <- list(full[round(seq(1, length(full), length.out = n))])
  p
}

# d(metric)/d(name) for species `species` by a centred difference of two runs at
# x * (1 +- rel), where `measure(p)` runs p and returns its named metrics. With
# `metric` NULL, every metric `measure` returns, from the same two runs. The
# birth rate is the name "birth_rate", the strategy's `birth_rate_y`; a name
# that is not in `pars` is a field of the strategy itself, as TF24f's k_acclim.
central_difference <- function(p, species, name, metric, measure, rel = 1e-4) {
  field <- if (name == "birth_rate") "birth_rate_y" else name
  in_pars <- name %in% names(p$strategies[[species]]$pars)
  x <- strategy_parameter(p, species, name)
  h <- rel * abs(x)
  at <- function(v) {
    q <- p
    s <- q$strategies[[species]]
    if (in_pars) s$pars[[name]] <- v else s[[field]] <- v
    q$strategies[[species]] <- s
    out <- measure(q)
    if (is.null(metric)) out else out[[metric]]
  }
  (at(x + h) - at(x - h)) / (2 * h)
}

# The value of species `species`'s parameter `name`: a member of its `pars`, a
# field of its strategy, or its birth rate.
strategy_parameter <- function(p, species, name) {
  s <- p$strategies[[species]]
  if (name %in% names(s$pars)) s$pars[[name]]
  else s[[if (name == "birth_rate") "birth_rate_y" else name]]
}

# Which of a ladder of differences to take, given `gaps`, the disagreements of
# adjacent readings, in the order of `steps`, smallest step first. Truncation
# falls with the step while round-off and the noise of solves inside a run rise
# as it shrinks, so the two ends fail in opposite directions. The most-agreeing
# pair brackets where they cross, and its coarser member carries the less noise
# of the two. `plateau_at` says which end of the range that is, and belongs
# beside any figure taken from it.
difference_plateau <- function(gaps, steps) {
  n <- length(steps)
  stopifnot(n >= 3L, length(gaps) == n - 1L, !is.unsorted(steps))
  at <- which.min(gaps)
  list(index = at + 1L, step = steps[[at + 1L]], spread = gaps[[at]],
       plateau_at = if (at == 1L) "the small-step end"
                    else if (at == n - 1L) "the large-step end" else "the middle")
}

# d(metric)/d(name) for species `species`, refereed: the central difference of
# `measure` at each relative step in `steps`, as central_difference() takes it,
# read for each metric where adjacent readings agree. A step chosen by hand goes
# stale when the stand moves. Truncation grows as the step's square, the forward
# model has kinks a few parts in 1e6 from a parameter's value that a step can
# straddle, and solves inside the run put a floor under the difference that
# rises as 1/h. Each spoils one end of the range, and the plateau between them is
# the derivative wherever it has moved to.
#
# Adjacent readings agree when they differ by less than half of `tolerance`,
# relative to the larger, so that the referee's own uncertainty takes at most
# half of the tolerance the gradient is then held to. A metric with no such pair
# is an error that names the column and lists the readings: a referee that cannot
# resolve the derivative cannot judge it.
#
# Returns `value`, the reading taken for each metric, named as `measure` names
# them, and for each metric the `step` it was taken at, relative to the
# parameter, that step in the parameter's units as `absolute_step`, the `spread`
# of its pair and `plateau_at`.
#
# Agreement of a pair does not bound the reading's error where the metric barely
# depends on the parameter. Two runs each reproduce a metric to rounding, about
# 1e-12 of its value, so their difference resolves the derivative no finer than
# difference_resolution(), and a pair of readings below that can agree by
# chance. A test that holds a gradient to the referee allows it that much.
referee_difference <- function(p, species, name, measure, tolerance,
                               steps = 10^(-7:-4)) {
  g <- do.call(cbind, lapply(steps, function(r) {
    central_difference(p, species, name, NULL, measure, rel = r)
  }))
  metrics <- rownames(g)
  if (is.null(metrics)) {
    rownames(g) <- paste("metric", seq_len(nrow(g)))
  }
  for (i in seq_len(nrow(g))) {
    if (any(!is.finite(g[i, ]))) {
      stop(sprintf("%d.%s: a difference of %s is not finite; at relative steps %s it reads %s",
                   species, name, rownames(g)[[i]], paste(format(steps), collapse = ", "),
                   paste(format(g[i, ], digits = 8), collapse = ", ")),
           call. = FALSE)
    }
  }
  n <- length(steps)
  fine <- g[, -n, drop = FALSE]
  coarse <- g[, -1L, drop = FALSE]
  gaps <- abs(coarse - fine) / pmax(abs(coarse), abs(fine))
  # Two zero readings agree only where every step reads zero: elsewhere they are
  # steps too small to move the metric at all.
  zero <- coarse == 0 & fine == 0
  gaps[zero] <- ifelse(rowSums(g != 0) == 0, 0, 1)[row(gaps)[zero]]
  plateaus <- lapply(seq_len(nrow(g)), function(i) difference_plateau(gaps[i, ], steps))
  for (i in seq_along(plateaus)) {
    if (plateaus[[i]]$spread > tolerance / 2) {
      stop(sprintf(paste("%d.%s: no two adjacent differences of %s agree to",
                         "%g; at relative steps %s they read %s"),
                   species, name, rownames(g)[[i]], tolerance / 2,
                   paste(format(steps), collapse = ", "),
                   paste(format(g[i, ], digits = 8), collapse = ", ")),
           call. = FALSE)
    }
  }
  field <- function(f) {
    stats::setNames(vapply(plateaus, `[[`, plateaus[[1]][[f]], f), metrics)
  }
  list(value = stats::setNames(g[cbind(seq_len(nrow(g)), field("index"))],
                               metrics),
       step = field("step"),
       absolute_step = field("step") * abs(strategy_parameter(p, species, name)),
       spread = field("spread"), plateau_at = field("plateau_at"))
}

# The error rounding leaves in a central difference of two runs, in the units of
# d(metric)/d(parameter): each run gives a metric of size `value` to about 1e-12
# of it, and the difference divides that by `absolute_step`.
difference_resolution <- function(value, absolute_step) {
  1e-12 * abs(value) / absolute_step
}

# A run's parameters with the steps it took pinned, so a perturbed run steps
# where it stepped: the times and sizes, and the soil's sub-step record, which
# is empty unless the soil sub-steps. A stand gradient is the derivative of the
# run at those steps; a difference that lets the stepper choose again
# differentiates the step-size controller as well, and scatters at the percent
# level.
pin_steps <- function(solver) {
  p <- solver$parameters
  p$ode_times <- solver$ode_times
  p$ode_step_sizes <- solver$ode_step_sizes
  p$ode_soil_input_slopes <- solver$ode_soil_input_slopes
  p$ode_soil_substep_ends <- solver$ode_soil_substep_ends
  p
}

# Soil layer widths grading geometrically from a thin surface layer, summing to
# `depth` to the bit. The generator moved to fieldtrial (soil_widths_graded());
# the tests that probe a graded column keep this copy of its arithmetic.
graded_widths <- function(depth = 1.5, n = 5, top = 0.02) {
  n <- as.integer(n)
  stopifnot(n >= 1L, top < depth / n)
  if (n == 1L) {
    return(depth)
  }
  total <- function(r) top * (r^n - 1) / (r - 1)
  upper <- 2
  while (total(upper) < depth) {
    upper <- upper * 2
  }
  r <- stats::uniroot(function(r) total(r) - depth,
                      c(1 + 1e-12, upper), tol = .Machine$double.eps^0.75)$root
  out <- top * r^(seq_len(n) - 1L)
  out[[n]] <- depth - sum(out[-n])
  out
}

# Rainfall as Poisson pulses over (from, to]: exponential inter-arrival at
# `rate` per year, exponential depths with mean `mean_amount`. The generator
# moved to fieldtrial (pulse_series_poisson()); TF24w's stand keeps its
# arithmetic so the seeded series the test was tuned on is unchanged.
poisson_pulses <- function(from, to, rate, mean_amount) {
  n <- stats::rpois(1, rate * (to - from))
  time <- sort(stats::runif(n, from, to))
  amount <- stats::rexp(n, rate = 1 / mean_amount)
  keep <- time > from
  data.frame(time = time[keep], amount = amount[keep])
}

# NOTE: TF24f (#525) is intentionally excluded from these generic cross-strategy
# lists. It is an experimental variant with one more ODE state (the collar's
# tracked position) and relies on birth-initialisation via Node::compute_initial_conditions, so
# it does not satisfy the generic invariants these lists drive (5-state layout;
# growth of a standalone Individual stepped a few times, which bypasses that
# initialisation). TF24f is covered via the deterministic runner in
# test-model-tf24f.R. TF24t
# is excluded for the same reasons (four appended states, seeded in
# set_initial_states) and is covered in test-model-tf24t.R.

get_list_of_strategy_types <- function() {
  list(
    FF16=FF16_Model,
    TF24=TF24_Model,
    K93=K93_Model
    )
}

get_list_of_environment_types <- function() {
  list(
    FF16="FF16_Env",
    TF24="TF24_Env",
    K93="K93_Env"
    )
}

# A patch of one species running strategy `s`, with its density carried in
# `coordinate` (Control's node_density_coordinate; NULL keeps the default).
#
# This is how a test puts a Species or a Node into a state. Neither has a
# mutator bound to R, because R holds a copy of each (the note above Node in
# inst/RcppR6_classes.yml): introduce nodes and set states through the patch,
# then read patch$species[[1]]. A fresh patch has already seeded its boundary
# node, patch$species[[1]]$new_node, at time zero, in the patch's environment,
# at the strategy's birth rate and a patch survival of one.
one_species_patch <- function(x, s, coordinate = NULL, env = Environment(x)) {
  ctrl <- Control()
  if (!is.null(coordinate)) {
    ctrl$node_density_coordinate <- coordinate
  }
  e <- environment_type(x)
  p <- Parameters(x, e)(strategies = list(s))
  Patch(x, e)(p, env, ctrl)
}

# Write `values` into the ODE state called `name` of the first species' nodes,
# in node order, through the patch's set_ode_state as a run would. The first
# species' nodes lead the patch's state vector.
set_node_states <- function(patch, name, values) {
  boundary <- patch$species[[1]]$new_node
  stride <- boundary$ode_size
  i <- match(name, boundary$ode_names)
  stopifnot(!is.na(i), length(values) == patch$species[[1]]$size)
  y <- patch$ode_state
  y[(seq_along(values) - 1L) * stride + i] <- values
  patch$set_ode_state(y, patch$time)
  invisible(patch)
}

# How many processes a test may fork.
#
# ⚠️ TWO UNDER `R CMD check`, AND THAT IS NOT A PREFERENCE. The check sets
# `_R_CHECK_LIMIT_CORES_`, and `mclapply` then ERRORS rather than warning on a
# third process -- "3 simultaneous processes spawned" -- so `detectCores() - 1`
# fails the file outright on any runner with more than three cores. plant's
# workflow runs `--as-cran` with `error-on: "error"`, so that is a red leg on
# every operating system.
#
# Named once because two files fork and a rule kept in both is a rule that has to
# stay in sync; the third file to fork will find it here.
plant_test_cores <- function(jobs) {
  if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_"))) {
    return(min(jobs, 2L))
  }
  min(jobs, max(1L, parallel::detectCores() - 1L))
}

# The path of a guide's helper file, installed with the package
# (inst/guide-helpers/), so the guides and the tests that guard them read one
# copy. A missing file is an error, not a skip: a guard that skips guards
# nothing.
guide_helpers <- function(name) {
  system.file("guide-helpers", name, package = "plant", mustWork = TRUE)
}

# Sources a guide's helper file as a guide does, with only plant's exports in
# reach, and copies its definitions into `envir`. Sourcing it inside the
# namespace instead would let a helper call an unexported function and pass
# here while the guide fails.
source_guide_helpers <- function(name, envir = parent.frame()) {
  guide <- new.env(parent = globalenv())
  sys.source(guide_helpers(name), envir = guide)
  for (n in ls(guide, all.names = TRUE)) {
    assign(n, get(n, envir = guide), envir = envir)
  }
  invisible(envir)
}
