# Plant's testing parameter set: today's defaults plus frozen trade-offs

`default_parameters(model)` is
[`base_parameters`](https://traitecoevo.github.io/plant/reference/base_parameters.md)`(model)`
with plant's *testing* trade-off function attached as `p$hyperpar`. It
exists so that every test and golden in plant is self-contained: the
trade-offs it attaches are the ones plant's defaults were tuned with,
frozen as they stood when they moved out of the model files, and they
are **not** a recommended parameterisation of any species or site.
Curated species and site parameter sets, and the recommended, living
trade-off functions, are in the fieldtrial package. Changing the frozen
copy here means re-blessing plant's goldens.

## Usage

``` r
default_parameters(model, quiet = FALSE)

default_hyperpar(model, ...)

param_hyperpar(parameters)
```

## Arguments

- model:

  A model name: `"FF16"`, `"TF24"`, `"TF24f"`, `"TF24t"`, `"TF24w"` or
  `"K93"`.

- quiet:

  If `FALSE` (the default), warn that this is a testing set.

- ...:

  For `default_hyperpar`, coefficient overrides passed to the frozen
  maker (`B_kl1`, `B_Hv1`, `narea`, ...; see
  [`frozen_FF16_hyperpar`](https://traitecoevo.github.io/plant/reference/frozen_FF16_hyperpar.md)
  and
  [`frozen_TF24_hyperpar`](https://traitecoevo.github.io/plant/reference/frozen_TF24_hyperpar.md)
  for the lists). For tests and diagnostics only: with a coefficient
  moved the result is no longer the testing set. K93 accepts none.

- parameters:

  A `Parameters` object.

## Value

For `default_parameters`, a `Parameters` object with `hyperpar` set.

For `default_hyperpar`, the frozen trade-off closure for `model`. TF24's
serves TF24, TF24f, TF24t and TF24w, which share `TF24_Pars`; K93 has no
trade-offs and gets the identity function. The closure carries
`attr(f, "traits")` (every trait-matrix column it reads),
`attr(f, "input_traits")` (those that are not fields of `pars`) and
`attr(f, "coefficients")` (the coefficients it was built with, overrides
applied).

For `param_hyperpar`, the trade-off function `parameters` carries in
`$hyperpar`, or the identity when it carries none.

## Details

A `Parameters` object carries its own trade-offs in `p$hyperpar`: an R
closure satisfying the contract `f(m, s, filter = TRUE)` (a trait matrix
in, the matrix with derived parameter columns appended out, with
`filter = TRUE` dropping columns that sit at the strategy's defaults;
optionally carrying `attr(f, "input_traits")`, the traits it reads that
are not fields of `pars`), or `NULL`.
[`generate_strategy`](https://traitecoevo.github.io/plant/reference/generate_strategy.md),
[`add_strategies`](https://traitecoevo.github.io/plant/reference/add_strategies.md),
[`add_mutant`](https://traitecoevo.github.io/plant/reference/add_strategies.md),
[`stand_gradient`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)
and
[`fixed_point_fitness`](https://traitecoevo.github.io/plant/reference/fixed_point_fitness.md)
read it through `param_hyperpar(p)` as their default, so a set built by
fieldtrial, regnans or by hand works through one API; passing
`hyperpar =` explicitly still overrides, and `hyperpar = NULL` is the
explicit identity. The slot is a field of the C++ `Parameters`, held
opaquely, so it survives
[`validate()`](https://traitecoevo.github.io/plant/reference/validate.md),
[`run`](https://traitecoevo.github.io/plant/reference/run.md) (including
the result's `scenario$p`) and a saved object.

The bare `base_parameters(model)` attaches no trade-offs: a trait named
in a trait matrix is written straight to `pars`, and `generate_strategy`
says so once per session.

## See also

[`base_parameters`](https://traitecoevo.github.io/plant/reference/base_parameters.md),
[`parameter_table`](https://traitecoevo.github.io/plant/reference/parameter_table.md),
[`generate_strategy`](https://traitecoevo.github.io/plant/reference/generate_strategy.md)

## Examples

``` r
p <- default_parameters("FF16", quiet = TRUE)
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
p$strategies[[1]]$pars$k_l   # derived from lma by the attached trade-off
#> [1] 2.03812

p0 <- base_parameters("FF16")
is.null(p0$hyperpar)          # TRUE: nothing attached
#> [1] TRUE
```
