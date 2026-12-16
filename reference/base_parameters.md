# A model's bare parameters

A model's bare `Parameters`: its defaults, with no strategies and no
trade-offs attached, so a trait given to
[`add_strategies`](https://traitecoevo.github.io/plant/reference/add_strategies.md)
is written straight to `pars`.
[`default_parameters`](https://traitecoevo.github.io/plant/reference/default_parameters.md)
attaches plant's testing trade-offs to the same object. The environment
named here only picks the template; a run takes its `Environment`
separately (see
[`run`](https://traitecoevo.github.io/plant/reference/run.md)).

## Usage

``` r
base_parameters(type = NA, env = environment_type(type))
```

## Arguments

- type:

  Any model name as a string, e.g.: `"FF16"`.

- env:

  The environment type's name; by default the model's own.

## Value

A `Parameters` object.

## Author

Rich FitzJohn

## Examples

``` r
p <- base_parameters("FF16")
p$max_patch_lifetime
#> [1] 105.32
# With no trade-offs attached, a trait is written straight to `pars`
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
#> No trade-off function is attached to these Parameters, so traits are written straight to the strategy. default_parameters(model) attaches plant's testing trade-offs; the fieldtrial package has the recommended ones and curated species/site sets. This message is shown once per session.
#> This message is displayed once per session.
p$strategies[[1]]$pars$lma
#> [1] 0.0825
```
