# Sample individuals from the size distribution

Draws a random sample of individual plants from a stand simulated by
\[run()\]: how many stand in a given ground area, and how big each one
is. Given several times, the same individuals are followed through all
of them, so each grows with its cohort and, once dead, stays dead.

## Usage

``` r
sample_size_distribution(results, area, times = NULL)
```

## Arguments

- results:

  Output of \`tidy(run(p, control = ctrl, record = "steps"))\`, run with
  density in birth date.

- area:

  Ground area to sample (m^2).

- times:

  Times at which to report the sample. Defaults to the end of the run, a
  single snapshot.

## Value

A tibble with one row per individual alive at each requested time:
\`species\`, \`individual\` (the same at every time), \`birth_time\`,
\`time\`, and each node state variable interpolated to the individual
(\`height\`, \`mortality\`, \`fecundity\`, ...).

## Details

The deterministic solver carries density per unit ground area and per
unit birth date. Individuals are drawn as a Poisson process over birth
date, at the density at the first requested time they could be seen,
interpolated between nodes with a shape-preserving cubic (PCHIP). Each
then carries a fixed hazard budget, drawn from a unit exponential, and
is dead from the first requested time at which the fall in log density
at its birth date since then exceeds that budget. In birth date a
cohort's density changes only through mortality, so at every requested
time the number of individuals is Poisson, with mean the area times the
integral of the density over birth date. The sample is exact apart from
the interpolation between nodes. The set of nodes changes from frame to
frame, so the interpolated density at a birth date can rise slightly,
and so can the newest cohort's, which takes in establishment until the
next cohort arrives; having no births to add, the sample then follows
its running minimum. Individuals of a cohort that leaves the tracked
nodes (as a continuous patch retires its oldest cohorts) drop out of the
sample. Every other state variable is interpolated to an individual's
birth date in the same way.

The run must carry density in birth date,
\`control(node_density_coordinate = "birth_date")\`. Set the seed with
\[set.seed()\] to make a sample reproducible.

## Examples

``` r
p <- default_parameters("FF16", quiet = TRUE)
p$max_patch_lifetime <- 50
p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 20)
results <- tidy(run(p, control = control(node_density_coordinate = "birth_date"),
                    record = "steps"))
set.seed(1)
trees <- sample_size_distribution(results, area = 400, times = c(10, 20, 50))
head(trees)
#> # A tibble: 6 × 13
#>   species individual birth_time  time height mortality fecundity area_heartwood
#>   <chr>        <int>      <dbl> <dbl>  <dbl>     <dbl>     <dbl>          <dbl>
#> 1 1                1       6.46    10  0.728   2.13     2.53e-21       8.48e- 8
#> 2 1                2       9.90    10  0.403   0.00196  1.23e-23       7.79e-10
#> 3 1                3       6.48    10  0.726   2.10     2.49e-21       8.39e- 8
#> 4 1                4       6.40    10  0.732   2.21     2.61e-21       8.72e- 8
#> 5 1                5       8.55    10  0.547   0.408    4.74e-22       2.07e- 8
#> 6 1                6       8.65    10  0.536   0.327    4.15e-22       1.84e- 8
#> # ℹ 5 more variables: mass_heartwood <dbl>,
#> #   offspring_produced_survival_weighted <dbl>, competition_effect <dbl>,
#> #   height_inverse <dbl>, net_mass_production_dt <dbl>
```
