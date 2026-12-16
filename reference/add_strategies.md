# Add strategies (or a mutant) to Parameters

Add strategies to a `Parameters` object. `add_strategies` appends the
new strategies to any existing residents (controlled by
`keep_existing`); `add_mutant` introduces strategies as mutants (i.e.
replacing the resident set). Both translate trait values into strategies
via
[`generate_strategy`](https://traitecoevo.github.io/plant/reference/generate_strategy.md)
and are pipe-friendly (the `Parameters` object is the first argument).

## Usage

``` r
add_strategies(
  p,
  traits,
  hyperpar = param_hyperpar(p),
  birth_rate = 1,
  keep_existing = TRUE
)

add_mutant(p, traits, hyperpar = param_hyperpar(p), birth_rate = 1)
```

## Arguments

- p:

  A `Parameters` object.

- traits:

  A matrix of traits corresponding to the new strategies to introduce
  (see
  [`trait_matrix`](https://traitecoevo.github.io/plant/reference/trait_matrix.md)).

- hyperpar:

  Trade-off (hyperparameter) function to use. Defaults to the one `p`
  carries (`param_hyperpar(p)`, see
  [`default_parameters`](https://traitecoevo.github.io/plant/reference/default_parameters.md));
  `NULL` is the explicit identity.

- birth_rate:

  Birth rate(s), one per row of `traits`. See
  [`generate_strategy`](https://traitecoevo.github.io/plant/reference/generate_strategy.md).

- keep_existing:

  Should existing resident strategies be retained?

## Examples

``` r
p <- default_parameters("FF16", quiet = TRUE)
# Two residents, differing in leaf mass per area
p <- add_strategies(p, trait_matrix(c(0.06, 0.12), "lma"), birth_rate = c(1, 1))
length(p$strategies)
#> [1] 2
# Several traits at once: one column per trait
tr <- trait_matrix(c(0.0825, 600), c("lma", "rho"))
p2 <- add_strategies(default_parameters("FF16", quiet = TRUE), tr)
# A mutant replaces the residents, for run_mutant()
pm <- add_mutant(p, trait_matrix(0.09, "lma"))
length(pm$strategies)
#> [1] 1
```
