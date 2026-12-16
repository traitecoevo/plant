# Interpolate data on size distributions for each species to specific time points

Each node's state is interpolated through time with a shape-preserving
cubic (PCHIP) by default, which stays between the values at neighbouring
steps: a height or a cumulative mortality never falls, and a density
never goes negative. A natural spline overshoots wherever a node's
trajectory bends sharply, as when a cohort fails to establish.

## Usage

``` r
interpolate_to_times(tidy_species_data, times, method = "pchip")
```

## Arguments

- tidy_species_data:

  output of either \`tidy_patch\` or \`tidy_species\`

- times:

  times to interpolate to

- method:

  \`"pchip"\` (the default), or a method for \[stats::spline()\], such
  as \`"natural"\`, which this function used before.

## Value

Returns a tibble of similar format to input, but with all outputs
interpolated to specified times.

## Examples

``` r
p <- default_parameters("FF16", quiet = TRUE)
p$max_patch_lifetime <- 20
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
sp <- tidy(run(p, record = "steps"))$species
head(interpolate_to_times(sp, c(5, 10, 15)))
#> # A tibble: 6 × 15
#>   species  node  time patch_density density log_density height mortality
#>   <chr>   <int> <dbl>         <dbl>   <dbl>       <dbl>  <dbl>     <dbl>
#> 1 1           1     5      0.0959     0.780      -0.248   5.49    0.0607
#> 2 1           1    10      0.0156     0.390      -0.941   9.68    0.113 
#> 3 1           1    15      0.000777   0.172      -1.76   12.4     0.204 
#> 4 1           2     5      0.0959     0.780      -0.248   5.49    0.0607
#> 5 1           2    10      0.0156     0.390      -0.941   9.68    0.113 
#> 6 1           2    15      0.000777   0.172      -1.76   12.4     0.204 
#> # ℹ 7 more variables: fecundity <dbl>, area_heartwood <dbl>,
#> #   mass_heartwood <dbl>, offspring_produced_survival_weighted <dbl>,
#> #   competition_effect <dbl>, height_inverse <dbl>,
#> #   net_mass_production_dt <dbl>
```
