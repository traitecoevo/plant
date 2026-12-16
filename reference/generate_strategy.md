# Generate strategies from traits

Convert a matrix of trait values into a list of strategies
(`<Name>_Model` objects), one per row, by applying the hyperparameter
function and inserting the resulting parameters into a copy of the
default strategy.

## Usage

``` r
generate_strategy(p, traits, hyperpar = param_hyperpar(p), birth_rate = 1)
```

## Arguments

- p:

  A `Parameters` object containing a default strategy to modify. The
  trade-off function it carries in `p$hyperpar` (see
  [`default_parameters`](https://traitecoevo.github.io/plant/reference/default_parameters.md))
  is applied unless `hyperpar` is given.

- traits:

  Trait values as a *matrix*, with column names corresponding to traits
  (see
  [`trait_matrix`](https://traitecoevo.github.io/plant/reference/trait_matrix.md));
  one row per strategy. A column may name a field of the strategy's
  `pars`, a trait the trade-off function reads, or a numeric top-level
  strategy field (TF24t's thermal parameters);
  [`parameter_table`](https://traitecoevo.github.io/plant/reference/parameter_table.md)
  lists them.

- hyperpar:

  Trade-off (hyperparameter) function to use: a closure
  `f(m, s, filter = TRUE)` that translates ecological traits (e.g.
  `lma`, wood density) into the low-level strategy parameters, encoding
  the model's trade-offs. Defaults to the one `p` carries
  (`param_hyperpar(p)`); `NULL` is the explicit identity, which writes
  every trait straight to the strategy. A `p` carrying none is treated
  as the identity too, and said so once per session.

- birth_rate:

  Birth rate(s) for each row of `traits`: a scalar or vector (constant
  birth rate, set as `strategy$birth_rate_y`) or a list with `x`, `y`
  control points (a varying birth rate, which also sets
  `strategy$birth_rate_x` and `is_variable_birth_rate = TRUE`).

## Examples

``` r
p <- default_parameters("FF16", quiet = TRUE)
s <- generate_strategy(p, trait_matrix(c(0.06, 0.12), "lma"), birth_rate = c(1, 1))
length(s)
#> [1] 2
s[[1]]$pars$k_l   # derived from lma by the attached trade-off
#> [1] 3.513398
```
