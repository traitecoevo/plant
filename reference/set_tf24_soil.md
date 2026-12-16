# Set a TF24 soil profile in one call

Sets the layer geometry, then the per-layer parameters, then the water
state, in that order – which is the only order that works, and the
reason this function exists.

## Usage

``` r
set_tf24_soil(
  env,
  widths = NULL,
  theta = NULL,
  soil_moist_sat = NULL,
  K_sat = NULL,
  a_psi = NULL,
  n_psi = NULL
)
```

## Arguments

- env:

  A
  [`TF24_Environment`](https://traitecoevo.github.io/plant/reference/TF24_Environment.md).

- widths:

  Layer widths, m, top down – e.g. a profile grading from a thin surface
  layer, as fieldtrial's `soil_widths_graded()` builds. Must not get
  thinner with depth (equal is fine). A single number sets one layer of
  that width. If `NULL` the geometry is left alone.

- theta:

  Initial volumetric soil moisture. A single number is used for every
  layer; a vector must have one entry per layer. If `NULL` the layers
  start at half saturation, matching the constructor.

- soil_moist_sat, K_sat, a_psi, n_psi:

  Per-layer soil parameters, each either `NULL` (use the scalar field
  for every layer) or a vector with one entry per layer. If all four are
  `NULL` the layered-parameter path is not engaged at all. `a_psi` is
  the retention-curve scale in MPa.

## Value

`env`, modified in place and returned invisibly.

## Details

Changing the number of layers necessarily discards the water state and
any per-layer parameters, because both are per layer and there is no
defensible way to re-map them onto a different column. So a caller doing
this by hand has to know that `set_soil_layer_widths()` comes before
`set_soil_parameters()`, which comes before `set_soil_water_state()`.
Getting it wrong is silent: the profile is simply the previous one, and
both are valid geometries.

## Examples

``` r
env <- Environment("TF24")
set_tf24_soil(env, c(0.02, 0.06, 0.18, 0.44, 0.80), theta = 0.2)
env$get_soil_layer_widths()
#> [1] 0.02 0.06 0.18 0.44 0.80
```
