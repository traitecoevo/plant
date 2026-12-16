# The chain rule from a node census gradient to a summary's.

A summary's trait gradient from
[`node_census_gradient`](https://traitecoevo.github.io/plant/reference/node_census_gradient.md)'s
table and the summary's derivative with respect to each entry of the
census, such as one of
[`size_class_counts`](https://traitecoevo.github.io/plant/reference/size_class_counts.md)'
seeds. The same number
[`node_census_seeded_gradient`](https://traitecoevo.github.io/plant/reference/node_census_seeded_gradient.md)
computes by a reverse sweep.

## Usage

``` r
node_census_chain_rule(g, seed)
```

## Arguments

- g:

  A result of
  [`node_census_gradient`](https://traitecoevo.github.io/plant/reference/node_census_gradient.md).

- seed:

  A seed, as
  [`node_census_seeded_gradient`](https://traitecoevo.github.io/plant/reference/node_census_seeded_gradient.md)
  takes.

## Value

A named vector over `g`'s traits.
