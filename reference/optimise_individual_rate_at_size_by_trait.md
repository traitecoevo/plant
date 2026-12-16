# \`optimise_individual_rate_at_size_by_trait\` solves for the maximum of some rate (e.g. growth rate) at a specified height within the interval of the bounds of a given trait

\`optimise_individual_rate_at_size_by_trait\` solves for the maximum of
some rate (e.g. growth rate) at a specified height within the interval
of the bounds of a given trait

## Usage

``` r
optimise_individual_rate_at_size_by_trait(
  type = "FF16",
  bounds,
  log_scale = TRUE,
  tol = 0.001,
  size = 1,
  size_name = "height",
  rate = size_name,
  params = default_parameters(type, quiet = TRUE),
  env = Environment(type),
  hyperpars = param_hyperpar(params),
  set_state_directly = FALSE
)
```

## Arguments

- type:

  The type of model to use (e.g. "FF16"). Defaults to "FF16"

- bounds:

  A vector giving the lower and upper bounds of the trait

- log_scale:

  Should the trait be optimised on a log scale? Defaults to TRUE

- tol:

  The tolerance for the optimisation

- size:

  The size of the individual to optimise the rate at

- size_name:

  The name of the size variable specified by `size`

- rate:

  The name of the rate to optimise. Defaults to `size_name`

- params:

  The parameters of the model. Defaults to plant's testing set,
  [`default_parameters`](https://traitecoevo.github.io/plant/reference/default_parameters.md)`(type, quiet = TRUE)`,
  so that the trade-offs apply to the trait being optimised.

- env:

  The environment of the model

- hyperpars:

  The trade-off function; defaults to the one `params` carries
  (`param_hyperpar(params)`)

- set_state_directly:

  If TRUE, set the state directly to the size, otherwise grows the plant
  to that size. Defaults to FALSE

## Author

Isaac Towers, Daniel Falster and Andrew O'Reilly-Nugent
