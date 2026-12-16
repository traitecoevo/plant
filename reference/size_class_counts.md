# Counts of stems by size, with their derivatives.

The number of stems per unit ground area in each size class, from a node
census, and each count's derivative with respect to every entry of the
census it reads: the seed
[`node_census_seeded_gradient`](https://traitecoevo.github.io/plant/reference/node_census_seeded_gradient.md)
takes to give the count's trait gradient, or the weights that give it
from
[`node_census_gradient`](https://traitecoevo.github.io/plant/reference/node_census_gradient.md)'s
table by the chain rule.

## Usage

``` r
size_class_counts(
  census,
  breaks,
  by = "diameter_stem",
  species = NULL,
  time = NULL
)
```

## Arguments

- census:

  A node census, as
  [`node_census`](https://traitecoevo.github.io/plant/reference/node_census.md)
  gives.

- breaks:

  Increasing class edges; the classes are `[breaks[i], breaks[i + 1])`.
  The last may be `Inf`.

- by:

  The quantity the classes are of, a column of `census`.

- species:

  Species indices to count; all by default.

- time:

  The stand age to count at, one of the ages the census was taken at;
  may be left out when it was taken at one. An age at which no counted
  species has cohorts counts zero.

## Value

A list with `value`, the count in each class, named for the class; and
`seed`, a list of matrices, one per class, each with one row per row of
`census` (zero at other ages) and the columns `density` and `by`: the
count's derivative with respect to each. Seeds of counts at several ages
add, so a loss over all of them takes one sweep.

## Details

Between two neighbouring cohorts the density and the size are taken as
linear in birth date, the density as the census's trapezium takes it. A
class edge between them then falls at the birth date where the
interpolated size crosses it, and that birth date moves with the sizes.
Its movement is the derivative a count takes through the sizes: a count
that tested each cohort against the edge would have none, since a
cohort's test does not change as its size moves a little, and its
gradient would be missing that term. The top layer is one plant of one
size, so its stems fall in one class or another, and that count has no
derivative through the layer's size.
