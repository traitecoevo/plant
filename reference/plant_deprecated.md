# Deprecated strategy constructors

Old names for
[`generate_strategy`](https://traitecoevo.github.io/plant/reference/generate_strategy.md),
[`add_strategies`](https://traitecoevo.github.io/plant/reference/add_strategies.md)
and
[`add_mutant`](https://traitecoevo.github.io/plant/reference/add_strategies.md).
They are no longer exported, warn that they are deprecated, and call the
new names; code that still uses them can reach them as
`plant:::strategy_list()` and so on while it migrates.

## Usage

``` r
strategy_list(
  x,
  parameters,
  hyperpar = param_hyperpar(parameters),
  birth_rate_list = 1
)

expand_parameters(
  trait_matrix,
  p,
  hyperpar = param_hyperpar(p),
  birth_rate_list = 1,
  keep_existing_strategies = TRUE
)

mutant_parameters(
  trait_matrix,
  p,
  hyperpar = param_hyperpar(p),
  birth_rate_list = 1,
  keep_existing_strategies = FALSE
)
```

## Arguments

- x, trait_matrix:

  Use `traits`.

- parameters:

  Use `p`.

- birth_rate_list:

  Use `birth_rate`.

- p, hyperpar:

  As for
  [`add_strategies`](https://traitecoevo.github.io/plant/reference/add_strategies.md).

- keep_existing_strategies:

  Use `keep_existing`.
