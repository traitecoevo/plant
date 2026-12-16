# Tidy a run's recorded steps

Tidy a run's recorded steps

## Usage

``` r
# S3 method for class 'plant_run'
tidy(x, ...)

# S3 method for class 'plant_individual_run'
tidy(x, ...)

# S3 method for class 'plant_landscape_run'
tidy(x, ...)
```

## Arguments

- x:

  A `plant_run` run with `record = "steps"`, a single plant's run, or a
  landscape's run with `record = "steps"`.

- ...:

  Unused.

## Value

For a deterministic run, a list: the tidied patch at every step,
`steps`, `n_spp`, `species` and `env` (as
[`tidy_patch`](https://traitecoevo.github.io/plant/reference/tidy_patch.md)
gives them); then the run's `offspring_production` and
`net_reproduction_ratios`; `p`, the solver's parameters (carrying any
refined schedule); `events`, the events it was given; `event_log`, what
each event did; and `control`, the run's `Control`, which says how its
crowns cast shade
([`canopy_profile`](https://traitecoevo.github.io/plant/reference/canopy_profile.md)
reads it) where the strategies in `p` do not. For a stochastic run,
`time`, `species` (an array per species, `[variable, time, individual]`,
with an `is_alive` attribute), `env` and `control`. For a single plant,
a tibble of its state at each reported time, as
[`tidy_individual`](https://traitecoevo.github.io/plant/reference/tidy_individual.md)
gives it. For a landscape's run, a list of each patch's, by name.

## Examples

``` r
p <- default_parameters("FF16", quiet = TRUE)
p$max_patch_lifetime <- 20
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
out <- tidy(run(p, record = "steps"))
names(out)
#>  [1] "steps"                   "n_spp"                  
#>  [3] "species"                 "env"                    
#>  [5] "offspring_production"    "net_reproduction_ratios"
#>  [7] "p"                       "events"                 
#>  [9] "event_log"               "control"                
head(out$species)
#> # A tibble: 6 × 16
#>   species    time  step patch_density  node density log_density height mortality
#>   <chr>     <dbl> <int>         <dbl> <int>   <dbl>       <dbl>  <dbl>     <dbl>
#> 1 1       0           1         0.176     1    1.90       0.641  0.392    0.0107
#> 2 1       0.00001     2         0.176     1    1.90       0.641  0.392    0.0107
#> 3 1       0.00001     2         0.176     2    1.90       0.641  0.392    0.0107
#> 4 1       0.00002     3         0.176     1    1.90       0.641  0.392    0.0107
#> 5 1       0.00002     3         0.176     2    1.90       0.641  0.392    0.0107
#> 6 1       0.00002     3         0.176     3    1.90       0.641  0.392    0.0107
#> # ℹ 7 more variables: fecundity <dbl>, area_heartwood <dbl>,
#> #   mass_heartwood <dbl>, offspring_produced_survival_weighted <dbl>,
#> #   competition_effect <dbl>, height_inverse <dbl>,
#> #   net_mass_production_dt <dbl>
head(out$env)
#> $light_availability
#> # A tibble: 6,435 × 6
#>     time  step patch_density  height light_availability slope
#>    <dbl> <int>         <dbl>   <dbl>              <dbl> <dbl>
#>  1     0     1         0.176 0                        1     0
#>  2     0     1         0.176 0.00613                  1     0
#>  3     0     1         0.176 0.0123                   1     0
#>  4     0     1         0.176 0.0184                   1     0
#>  5     0     1         0.176 0.0245                   1     0
#>  6     0     1         0.176 0.0306                   1     0
#>  7     0     1         0.176 0.0368                   1     0
#>  8     0     1         0.176 0.0429                   1     0
#>  9     0     1         0.176 0.0490                   1     0
#> 10     0     1         0.176 0.0551                   1     0
#> # ℹ 6,425 more rows
#> 
```
