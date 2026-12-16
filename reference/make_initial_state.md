# Build an initial size distribution

Build an initial patch state from a specified size distribution, for
initialising a patch at age 0 with pre-existing plants instead of
growing it from empty (the ecological motivation of `plant` issue
\#304). The returned object is consumed by
[`set_initial_state`](https://traitecoevo.github.io/plant/reference/set_initial_state.md).

## Usage

``` r
make_initial_state(
  p,
  heights,
  densities = NULL,
  log_densities = NULL,
  env = NULL,
  ctrl = control()
)
```

## Arguments

- p:

  A `Parameters` object.

- heights:

  Per-species node heights: a numeric vector (single species) or a list
  of numeric vectors (one per species).

- densities:

  Per-species node densities (same shape as `heights`). Supply this or
  `log_densities`.

- log_densities:

  Per-species node log-densities (alternative to `densities`).

- env:

  Environment object, or a scenario's recipe of one (defaults to the
  strategy's environment).

- ctrl:

  Control object.

## Value

A state list suitable for
[`set_initial_state`](https://traitecoevo.github.io/plant/reference/set_initial_state.md).
It is marked `established`: on the birth-date coordinate the densities
given are the densities carried, and only the nodes the run introduces
take in establishment.

## Details

Each species' initial nodes are described by their heights and
densities; the remaining ODE state (mortality, fecundity, accumulated
reproduction, heartwood, ...) starts at zero, all nodes are introduced
at patch age 0, and the recruitment schedule continues for `t > 0` (the
initialised distribution replaces the `t = 0` recruit). Pathologically
large/dense initial conditions can produce non-finite densities;
[`run`](https://traitecoevo.github.io/plant/reference/run.md) guards
against this and errors with a suggestion to use more plausible inputs.

## See also

[`set_initial_state`](https://traitecoevo.github.io/plant/reference/set_initial_state.md),
[`export_patch_state`](https://traitecoevo.github.io/plant/reference/export_patch_state.md)
