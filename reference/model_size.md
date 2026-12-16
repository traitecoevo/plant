# What a model's size variable is

Every plant model integrates one size state, named `height` in its
outputs, and competes through one size. They are not the same quantity
in every model: K93's size is stem diameter and its competitive size is
basal area. This reads both, with their units, from the model registry,
so a caller labels them without knowing the model.

## Usage

``` r
model_size(x, registry = plant_registry())
```

## Arguments

- x:

  A model name (`"FF16"`, `"TF24f"`, ...), a `Parameters` object, a
  `plant_run`, or a tidied deterministic run, which carries its
  parameters as `$p`.

- registry:

  A registry from
  [`plant_registry`](https://traitecoevo.github.io/plant/reference/plant_registry.md).

## Value

A list of `model`, `size` and `size_units` (the state named `height`),
and `competitive_size` and `competitive_size_units`. A model that
extends another inherits its entries.

## See also

[`canopy_profile`](https://traitecoevo.github.io/plant/reference/canopy_profile.md),
[`expand_state`](https://traitecoevo.github.io/plant/reference/expand_state.md)

## Examples

``` r
model_size("K93")$size
#> [1] "stem diameter"
model_size(base_parameters("FF16"))$size_units
#> [1] "m"
```
