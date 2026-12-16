# Gradient of a summary of the size distribution with respect to traits.

The trait gradient of `sum(seed * census)`, where `census` is the
numeric part of
[`node_census`](https://traitecoevo.github.io/plant/reference/node_census.md)
and `seed` holds a summary's derivative with respect to each of its
entries: by the chain rule, the summary's own trait gradient. One
reverse sweep of the recorded run, at the cost of one census metric in
[`stand_gradient`](https://traitecoevo.github.io/plant/reference/stand_gradient.md),
whatever the number of cohorts and whatever the summary, and for every
model `stand_gradient` differentiates.
[`size_class_counts`](https://traitecoevo.github.io/plant/reference/size_class_counts.md)
gives the seed for counts of stems by size.

## Usage

``` r
node_census_seeded_gradient(
  x,
  seed,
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

- seed:

  A numeric matrix with one row per row of `node_census(x, times)` and a
  column for each quantity the summary reads, named as `node_census`
  names them; a quantity it does not read may be left out, and counts as
  zero.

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

A list with `gradient`, a named vector over the traits; `refusal`, the
reason the gradient was refused (its entries are then `NaN`) or `NULL`;
and `control`, the entries the gradient was taken at. It carries no
value: `sum(seed * census)` is the summary's linearisation, not the
summary, unless the summary is linear.

## Details

At several stand ages the sweep runs back from the last and takes each
earlier age's share of the seed on as it passes, so a summary over every
age, such as a loss summed over inventories, costs one sweep too.
