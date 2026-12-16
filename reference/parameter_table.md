# Every parameter of a model, grouped by how a user reaches it

One table of everything a model can be told, so the options are visible
in one place (`#698`). Rows are grouped:

- `trait`:

  what the trade-off function reads from a trait matrix: the ecological
  traits. A trait that is not itself a field of `pars` (FF16's `narea`)
  has no default here.

- `derived`:

  what the trade-off function derives from the traits. Naming one of
  these in a trait matrix is refused, because the trade-off would
  overwrite it; set the trait it comes from, or build the strategies
  with `hyperpar = NULL`.

- `parameter`:

  the remaining fields of `pars`: settable as traits, with no trade-off
  attached to them.

- `strategy`:

  numeric fields a strategy carries at its top level, beside `pars`
  (TF24t's thermal parameters, TF24f's acclimation settings). A trait
  matrix reaches these too.

- `control`:

  [`Control`](https://traitecoevo.github.io/plant/reference/Control.md)'s
  numerical settings, which govern how the model is solved rather than
  what is solved.

Which rows are `trait` and `derived` depends on the trade-off function:
with none attached every field of `pars` is a `parameter`. The
coefficients of the trade-offs themselves (slopes and intercepts) are
not model parameters and are not listed; they are documented with the
trade-off functions (fieldtrial's coefficient tables, or
[`frozen_TF24_hyperpar`](https://traitecoevo.github.io/plant/reference/frozen_TF24_hyperpar.md)
for plant's frozen copy).

## Usage

``` r
parameter_table(x, hyperpar = NULL)
```

## Arguments

- x:

  A model name (`"FF16"`, `"TF24"`, ...), or a `Parameters` object,
  whose own trade-offs are then read.

- hyperpar:

  The trade-off function to classify by. For a model name it defaults to
  plant's frozen testing trade-offs
  ([`default_hyperpar`](https://traitecoevo.github.io/plant/reference/default_parameters.md));
  for a `Parameters` object to `param_hyperpar(x)`. Pass `NULL`
  explicitly for no trade-offs (every `pars` field becomes a
  `parameter`).

## Value

A tibble with one row per parameter: `name`, `group`, `default` (the
strategy's or control's default, as text; read the exact double from
`TF24_Model()$pars` or
[`Control()`](https://traitecoevo.github.io/plant/reference/Control.md)),
`description`, `symbol` (LaTeX, in `$`) and `unit` (Unicode, `"–"` for a
dimensionless one), from the model's entries in the
[`plant_registry`](https://traitecoevo.github.io/plant/reference/plant_registry.md)
and those of the models it extends. These are `NA` where the registry
holds no entry: the `control` rows, a trait the trade-off reads that is
not a field of the model (FF16's `narea`), and a linked leaf parameter
when phylloptim is not installed.

## See also

[`default_parameters`](https://traitecoevo.github.io/plant/reference/default_parameters.md),
[`generate_strategy`](https://traitecoevo.github.io/plant/reference/generate_strategy.md),
[`trait_matrix`](https://traitecoevo.github.io/plant/reference/trait_matrix.md),
[`plant_registry`](https://traitecoevo.github.io/plant/reference/plant_registry.md)

## Examples

``` r
tab <- parameter_table("TF24")
table(tab$group)
#> 
#>   control   derived parameter     trait 
#>        33        12        55         6 
tab[tab$group == "derived", "name"]
#> # A tibble: 12 × 1
#>    name           
#>    <chr>          
#>  1 k_l            
#>  2 d_I            
#>  3 TF24_cost_scale
#>  4 k_s            
#>  5 r_s            
#>  6 r_b            
#>  7 a_f3           
#>  8 r_l            
#>  9 stem_c         
#> 10 stem_P50       
#> 11 stem_b         
#> 12 psi_crit       
```
