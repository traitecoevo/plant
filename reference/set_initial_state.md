# Give Parameters an initial patch state

Write an exported patch state (from
[`export_patch_state`](https://traitecoevo.github.io/plant/reference/export_patch_state.md))
into a `Parameters` object so that the next
[`run`](https://traitecoevo.github.io/plant/reference/run.md) starts
from that state instead of an empty patch. The state is carried on the
`Parameters` object (rather than passed separately) so the run stays
self-describing and reproducible, and so the initial state survives the
reset at the start of every run / schedule refinement.

## Usage

``` r
set_initial_state(p, state)
```

## Arguments

- p:

  A `Parameters` object (its strategies must match the exported state).

- state:

  An exported state list from
  [`export_patch_state`](https://traitecoevo.github.io/plant/reference/export_patch_state.md).

## Value

The modified `Parameters` object. The state's `events` are not carried
on it: pass them to
[`run`](https://traitecoevo.github.io/plant/reference/run.md) as
`events = state$events`, or resume with `run(p, from = state)`, which
does both.

## Details

Each initial cohort's patch density and survival at birth are read from
the resuming parameters' own regime at its birth date, not taken from
the export: a cohort initialised from a burn-in into a
[`fitness_window`](https://traitecoevo.github.io/plant/reference/fitness_window.md)
run weighs what the window gives it. Under the regime that exported it
they are the same numbers. The exported `patch_density` and
`pr_patch_survival` are checked only for their lengths.

## See also

[`export_patch_state`](https://traitecoevo.github.io/plant/reference/export_patch_state.md),
[`run`](https://traitecoevo.github.io/plant/reference/run.md)
