# Control presets

Construct a `Control` object. `control()` is a lowercase alias for the
[`Control()`](https://traitecoevo.github.io/plant/reference/Control.md)
constructor, whose defaults are the pragmatic, fast-ish settings used
for essentially all of plant's runs (see `control.cpp`).
`control_accurate()` tightens the ODE and schedule tolerances, the
soil's included, for high-accuracy runs at the cost of speed.
`control_tf24()` sets TF24's step control: the relative and absolute
tolerances at `tol`, the soil substepped, and the soil layers' tolerance
at 10 times that. Against `Control(ode_tol_scale_soil = 1)` on a TF24
stand under daily rain it takes about 60% of the steps, at about a third
of the error.

## Usage

``` r
control(...)

control_accurate(base = Control())

control_tf24(tol = 1e-05, base = Control())
```

## Arguments

- ...:

  Named control fields, passed to
  [`Control()`](https://traitecoevo.github.io/plant/reference/Control.md).

- base:

  An optional `Control` object to start from; defaults are used if
  omitted.

- tol:

  The relative tolerance, `ode_tol_rel`.

## Value

A `Control` object.

## Details

`ode_tol_scale_soil` multiplies the tolerance on TF24's soil layers in
the deterministic runner's adaptive steps, which decides which steps it
takes and nothing else. Its default of 3 loosens the soil threefold,
which saves 13 to 23% of a TF24 stand's attempted steps and moves its
offspring by under 1%; `control_accurate()` sets it to 1, the same
tolerance as every other state. The stochastic runner holds the soil to
the same tolerance as every other state, and warns when given a scale
other than 1 or the default. `ode_soil_substep_tol` is the relative
tolerance that chooses the soil's substeps inside a step (default 1e-9).
With `ode_soil_uptake_response` (default `TRUE`) a step that substeps
the soil hands the substeps the slope of each layer's uptake in each
layer's water, from each plant's leaf, so the soil's response to its own
water is integrated inside the substeps rather than limiting the step.

Two fields are read by the stochastic solver alone:
`stochastic_patch_area`, the patch's ground area in m2 (default 100),
and `stochastic_death_interval`, the years between death draws (default
0.01). [`run`](https://traitecoevo.github.io/plant/reference/run.md)
describes both.

## Examples

``` r
ctrl <- control(ode_tol_rel = 1e-6, schedule_eps = 1e-3)
ctrl$ode_tol_rel
#> [1] 1e-06
control_accurate()$schedule_eps
#> [1] 0.001
control_tf24()$ode_soil_substep
#> [1] TRUE
```
