# Invader fitness at a fixed point

Fitness of invaders at a resident's fixed point

## Usage

``` r
fixed_point_fitness(
  x,
  p,
  traits,
  hyperpar = param_hyperpar(p),
  lifetime = 3000,
  survival_tol = 1e-08,
  grid_tol = 0.001
)
```

## Arguments

- x:

  The resident's `plant_run` or `DeterministicPatchRunner`, run to its
  fixed point.

- p:

  The resident's `Parameters`; each invader's strategy is built from
  them as
  [`add_mutant`](https://traitecoevo.github.io/plant/reference/add_strategies.md)
  builds one.

- traits:

  A trait matrix, one row per invader.

- hyperpar:

  Hyperparameter function, as for `add_strategies`.

- lifetime:

  Years each invader runs for. It has to outlive the cohort: the call
  fails unless, at the end, none of the cohort survives, or its survival
  since establishment is below `survival_tol` and it has stopped
  growing. A cohort still growing may be on its way to the canopy, where
  most of its output lies, however few of it are left. An invader that
  never establishes scores zero.

- survival_tol:

  The survival since establishment below which a cohort that has stopped
  growing counts as dead.

- grid_tol:

  The largest change in an invader's fitness between the field `x`
  stands in and the field half an introduction interval later that
  passes without a warning, relative to the larger of the two fitnesses
  and one (so absolute for an invader far below one); `NULL` skips the
  check.

## Value

Lifetime offspring per seed, one per row of `traits`.

## Details

A resident at a fixed point makes one field, so an invader of it needs
no recording of the resident and no pinned run: it stands in that one
field, constant, for its whole life. This runs each strategy in `traits`
as one cohort born at time zero into the field `x` stands in now, until
the cohort is dead, and returns each one's lifetime offspring per seed.
Every arrival at a fixed point sees the same field, so that one cohort's
output is the invader's fitness. The resident's own strategy scores a
resident cohort's lifetime output per seed, which is one at the
resident's demographic equilibrium (it is not the run's
`net_reproduction_ratios`, which a continuous patch's ever-growing node
list does not make a per-cohort quantity).

The field is taken from the state `x` has reached at the first call, and
used for every later one; run the resident to its fixed point first, for
instance with
[`run_until_converged`](https://traitecoevo.github.io/plant/reference/run_until_converged.md)
under constant drivers and the absorbing top layer
(`Control$absorb_epsilon`). The invaders run together, as one community,
since nothing they do moves a constant field. `x` is consumed:
afterwards it holds the invaders, and the field is cleared, so a later
run of it builds its own. A `plant_run` given here is refused
afterwards, so pass every invader in one call.

The introduction grid has to make the stand a fixed point. Between two
introductions the field swings, and a grid that is too coarse makes the
stand a periodic orbit whose field, taken at an introduction, is the top
of the swing: FF16 at its equilibrium birth rate swings by 1.8 % in
constant-field fitness at a cohort a year and 0.02 % at four. So each
call checks: it runs a copy of the resident on by half an introduction
interval (the longest of the species' intervals, and at a species' last
introduction the one before it), scores the invaders again in the field
there, and warns when any invader's fitness moves by more than
`grid_tol`. A warning means the stand is not at a fixed point between
introductions: introduce cohorts more often, or run the resident on
until it settles. An event inside that half interval moves the field
too, and shows as a swing. The check costs the copy's half interval and
a second run of the invaders; `grid_tol = NULL` skips it, and a check
that fails warns and leaves the fitness returned as it is.
`run_mutant(..., constant = TRUE)` holds a field without this check. The
copy resumes the resident, so it needs the resident stopped at an
introduction, as `run(res, until = t)` and `run_until_converged` leave
it; a resident run to its end, or stopped between introductions, is
warned of as unchecked.

## See also

[`run_until_converged`](https://traitecoevo.github.io/plant/reference/run_until_converged.md)

## Examples

``` r
# A resident run towards its fixed point, introduced four times a year
p <- default_parameters("FF16", quiet = TRUE)
p$fitness_weighting <- "none"
p$max_patch_lifetime <- 201
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
p$node_schedule_times <- list(node_schedule_times_periodic(0, 201, 0.25))
ctrl <- control(node_density_coordinate = "birth_date", absorb_epsilon = 0.02)
res <- run(p, control = ctrl, until = 200)
fixed_point_fitness(res, p, trait_matrix(c(0.07, 0.1), "lma"))
#> [1]    0.6819572 1370.0504195
```
