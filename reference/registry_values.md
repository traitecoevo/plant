# Parameter values, from the live model

The registry stores no values; this reads each parameter's current
default off the model, so a table rendered from the registry shows the
number the model runs with. Parameters held on `Parameters` are read
from `base_parameters(model)`, and a model's own parameters (those of
`model` and of any model it extends) from its default strategy's `pars`,
or from the strategy itself for a subclass's traits held beside `pars`;
a `literal` gives its own value. Other models' parameters, those held on
the environment, and any not held as a single number, are `NA`.

## Usage

``` r
registry_values(registry = plant_registry(), model = "FF16")
```

## Arguments

- registry:

  A registry from
  [`plant_registry`](https://traitecoevo.github.io/plant/reference/plant_registry.md).

- model:

  The model whose defaults to read, e.g. `"FF16"`.

## Value

`registry$parameters` with a `value` column.
