# Gradient of the size distribution with respect to traits.

Every entry of
[`node_census`](https://traitecoevo.github.io/plant/reference/node_census.md)
differentiated by every trait asked for, by forward tangents of the
recorded run. The cost is a walk forward per eight trait columns, about
the cost of the run each, and does not depend on the number of cohorts
or quantities, so the whole table costs what one census metric's
gradient does on the forward route. It is available where that route is:
for FF16. For other models, differentiate a summary of the table with
[`node_census_seeded_gradient`](https://traitecoevo.github.io/plant/reference/node_census_seeded_gradient.md),
which costs one reverse sweep whatever the summary.

## Usage

``` r
node_census_gradient(
  x,
  times = NULL,
  traits = NULL,
  hyperpar = param_hyperpar(x$parameters)
)
```

## Arguments

- x:

  A run `DeterministicPatchRunner` object, or a `plant_run`, for the
  FF16, TF24 or TF24f model, on the birth-date coordinate (TF24's
  default; `control(node_density_coordinate = "birth_date")` for FF16).

- times:

  Stand ages to take the census at, increasing; `NULL` for the state the
  run ended at.

- traits:

  Column names to differentiate with respect to; defaults to every
  differentiable trait every species declares, named as
  [`stand_gradient`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)
  names them (`"1.lma"`).

- hyperpar:

  The hyperparameter function the strategies were built with, by default
  the one
  [`add_strategies()`](https://traitecoevo.github.io/plant/reference/add_strategies.md)
  uses; or `NULL` for partial derivatives. See
  [`stand_gradient`](https://traitecoevo.github.io/plant/reference/stand_gradient.md).

## Value

A list with `value`, the node census; `gradient`, an array indexed by
the census's row, its quantity and the trait; `refusal`, the reason the
gradient was refused (its entries are then `NaN`) or `NULL`; and
`control`, the entries the gradient was taken at
([`gradient_control`](https://traitecoevo.github.io/plant/reference/gradient_control.md)).

## Details

The derivative is the run's, at the steps it took, as for
[`stand_gradient`](https://traitecoevo.github.io/plant/reference/stand_gradient.md);
the birth dates are the schedule's and do not move with the traits. At
several stand ages, one walk reads every age on its way, so they cost
what the last does.
