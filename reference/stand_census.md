# Metrics of a solved stand.

`stand_census` reports the census metrics: the trapezium integral of
\\n_k \psi(\mathrm{state}\_k)\\ over the size distribution, for each
per-plant quantity \\\psi\\, summed over the species. The grid is the
coordinate the density is carried in – the birth date, or the height –
and the inflow boundary node closes it, so the interval between it and
the smallest cohort is in the sum.

## Usage

``` r
stand_census(x)

stand_fitness(x)
```

## Arguments

- x:

  A run `DeterministicPatchRunner` object, or a `plant_run`, for the
  FF16, TF24 or TF24f model, on the birth-date coordinate (TF24's
  default; `control(node_density_coordinate = "birth_date")` for FF16).

## Value

A named numeric vector, one entry per metric.

## Details

`stand_fitness` reports, for a model that declares its fitness
differentiable (FF16, TF24 and TF24f), each species' net reproduction
ratio and offspring production, named
`"<species>.net_reproduction_ratio"` and
`"<species>.offspring_production"`. They are the same numbers as a run's
`net_reproduction_ratios` and `offspring_production`, reported under the
names
[`stand_gradient`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)
differentiates them by.

## Examples

``` r
p <- default_parameters("FF16", quiet = TRUE)
p$max_patch_lifetime <- 10
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
res <- run(p, record = "states")
stand_census(res)
#>         leaf_area mass_above_ground         area_stem 
#>       2.689636676       4.766240117       0.001025664 
```
