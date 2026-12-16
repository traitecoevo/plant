# The size distribution of a solved stand, cohort by cohort.

The terms a census sums
([`stand_census`](https://traitecoevo.github.io/plant/reference/stand_census.md))
before they are summed: one row per column of each species' size
distribution, which is each cohort, then the boundary node that closes
the quadrature grid at the current time, then, where the absorbing top
layer holds density, the layer. A summary of the size distribution that
no census metric expresses, such as the number of stems in a diameter
class, is a function of these rows, and
[`node_census_gradient`](https://traitecoevo.github.io/plant/reference/node_census_gradient.md)
and
[`node_census_seeded_gradient`](https://traitecoevo.github.io/plant/reference/node_census_seeded_gradient.md)
differentiate it.

## Usage

``` r
node_census(x, times = NULL)
```

## Arguments

- x:

  A run `DeterministicPatchRunner` object, or a `plant_run`, for the
  FF16, TF24 or TF24f model, on the birth-date coordinate (TF24's
  default; `control(node_density_coordinate = "birth_date")` for FF16).

- times:

  Stand ages to take the census at, increasing; `NULL` for the state the
  run ended at.

## Value

A data frame with one row per column of the size distribution at each
age: `time`, the stand age; `species`, its index; `kind`, one of
`"node"`, `"boundary"` and `"top"`; `birth_date`, the quadrature
abscissa (`NA` for the top layer); `density`; then each census metric
([`stand_census`](https://traitecoevo.github.io/plant/reference/stand_census.md))
and each per-plant quantity the model declares (`height` and
`diameter_stem`), for one plant.

## Details

A cohort's and the boundary node's `density` are per unit of birth date,
so a census metric is the trapezium integral of `density` times the
metric over `birth_date`, within each species, plus the top layer's
term. The top layer's `density` is a count per unit ground area: a point
mass outside the grid, holding the oldest cohorts' plants as one
representative plant.

At several stand ages, the rows of each age follow one another. An age
is read off the run's recorded steps, so the run must have landed on it:
every run lands on its node introductions, its events and its end, and a
[`census`](https://traitecoevo.github.io/plant/reference/events.md)
event makes it land on any other time. Like any event, a census is a
stop for the integrator, and so moves the adaptive steps a little
everywhere; schedule the censuses on the run whose gradient is taken. A
run that kept no states (one run without `record = "states"`) is run
again to keep them, as for
[`stand_gradient`](https://traitecoevo.github.io/plant/reference/stand_gradient.md).

## See also

[`size_class_counts`](https://traitecoevo.github.io/plant/reference/size_class_counts.md)
for counts of stems by size.
