# Export patch state from a deterministic runner

Export the full state of a patch from a (run) `DeterministicPatchRunner`
so it can be re-imported to initialise a new run (see
[`set_initial_state`](https://traitecoevo.github.io/plant/reference/set_initial_state.md)).
The exported object captures everything needed to reproduce the patch's
forward trajectory: every node's ODE state plus the per-node birth
bookkeeping (introduction time, patch-age density and survival
probability at birth) that is not part of the ODE state but feeds the
rates and lifetime-fitness integrals, the patch age, and the
not-yet-introduced ("residual") portion of the node-introduction
schedule. A resume re-derives the two birth weights from its own regime
(see
[`set_initial_state`](https://traitecoevo.github.io/plant/reference/set_initial_state.md));
they are exported as a record of the run that made them.

## Usage

``` r
export_patch_state(x, step = NULL)
```

## Arguments

- x:

  A `plant_run`, or a `DeterministicPatchRunner` object that has been
  run.

- step:

  Optional 1-based index into `x$history` (requires the run to have
  recorded its steps, `record = "steps"`); when `NULL` (default) the
  deterministic runner's current/final patch is used.

## Value

A list describing the patch state, suitable for
[`set_initial_state`](https://traitecoevo.github.io/plant/reference/set_initial_state.md):
`time`, `n` (nodes per species), `ode_state` (flat), the per-species
lists `node_times`, `patch_density` and `pr_patch_survival`, the
residual `node_schedule_times`, and `events`, the run's events still to
come – its residual introductions and every action the run had not yet
applied when the state was taken (an action at the export time itself is
pending in a collected snapshot and in a run that
`DeterministicPatchRunner$run_to()` stopped there, and applied in a
finished run's final patch). Events are a
[`run`](https://traitecoevo.github.io/plant/reference/run.md) argument
rather than a field of `Parameters`: `run(p, from = state)` applies
them, and a run of `set_initial_state(p, state)` must be given
`events = state$events`, or it re-runs the residual introductions alone
and silently loses any pulse or harvest still ahead.

With the absorbing top layer on (`Control$absorb_epsilon`), each
species' block of `ode_state` ends with the layer: its pinned
individual's states, then its density, its two fitness weights and its
two seed totals. A state exported without the layer has no such block,
so resuming it with the layer on needs that many zeros inserted after
each species' nodes.

## See also

[`set_initial_state`](https://traitecoevo.github.io/plant/reference/set_initial_state.md),
[`run`](https://traitecoevo.github.io/plant/reference/run.md)

## Examples

``` r
p <- default_parameters("FF16", quiet = TRUE)
p$max_patch_lifetime <- 20
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
res <- run(p, until = 10)
state <- export_patch_state(res)
state$time
#> [1] 10
```
