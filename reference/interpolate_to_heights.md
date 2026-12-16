# Interpolate data on size distributions for each species to specific heights at every time point

At each time, the state is interpolated across nodes in height with a
shape-preserving cubic (PCHIP) by default, and density through its
logarithm, so it stays between the values at neighbouring nodes. Density
can fall several hundredfold between neighbouring nodes near the
seedling end, and a natural spline through its logarithm then overshoots
by orders of magnitude.

## Usage

``` r
interpolate_to_heights(
  tidy_species_data,
  heights,
  method = "pchip",
  min_log_density = -100
)
```

## Arguments

- tidy_species_data:

  output of either \`tidy_patch\` or \`tidy_species\`

- heights:

  heights to interpolate to

- method:

  \`"pchip"\` (the default), or a method for \[stats::spline()\], such
  as \`"natural"\`, which this function used before.

- min_log_density:

  Set minimum possible value of log_density

## Value

Returns a tibble of similar format to input, but with all outputs
interpolated to specified hieghts.

## Examples

``` r
p <- default_parameters("FF16", quiet = TRUE)
p$max_patch_lifetime <- 20
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
sp <- tidy(run(p, record = "steps"))$species
head(interpolate_to_heights(sp, c(1, 2, 5)))
#> # A tibble: 6 × 15
#>   species    time  step patch_density density log_density height mortality
#>   <chr>     <dbl> <int>         <dbl>   <dbl>       <dbl>  <dbl>     <dbl>
#> 1 1       0           1         0.176    1.90       0.641  0.392    0.0107
#> 2 1       0.00001     2         0.176    1.90       0.641  0.392    0.0107
#> 3 1       0.00002     3         0.176    1.90       0.641  0.392    0.0107
#> 4 1       0.00003     4         0.176    1.90       0.641  0.392    0.0107
#> 5 1       0.00004     5         0.176    1.90       0.641  0.392    0.0107
#> 6 1       0.00005     6         0.176    1.90       0.641  0.392    0.0107
#> # ℹ 7 more variables: fecundity <dbl>, area_heartwood <dbl>,
#> #   mass_heartwood <dbl>, offspring_produced_survival_weighted <dbl>,
#> #   competition_effect <dbl>, height_inverse <dbl>,
#> #   net_mass_production_dt <dbl>
```
