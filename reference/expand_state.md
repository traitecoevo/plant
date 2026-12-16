# Add additional state variables to the species component in output of a model.

Add additional state variables to the species component in output of a
model.

## Usage

``` r
FF16_expand_state(results)

K93_expand_state(results)

expand_state(results)

TF24_expand_state(results)
```

## Arguments

- results:

  from \`tidy_patch\`

## Value

similar format to input, but with additional columns for additional
state variables

## Examples

``` r
p <- default_parameters("FF16", quiet = TRUE)
p$max_patch_lifetime <- 10
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
out <- expand_state(tidy(run(p, record = "steps")))
# Allometric quantities added beside the integrated states
head(out$species[, c("time", "node", "height", "area_leaf", "mass_leaf")])
#> # A tibble: 6 × 5
#>      time  node height area_leaf mass_leaf
#>     <dbl> <int>  <dbl>     <dbl>     <dbl>
#> 1 0           1  0.392  0.000185 0.0000153
#> 2 0.00001     1  0.392  0.000185 0.0000153
#> 3 0.00001     2  0.392  0.000185 0.0000153
#> 4 0.00002     1  0.392  0.000185 0.0000153
#> 5 0.00002     2  0.392  0.000185 0.0000153
#> 6 0.00002     3  0.392  0.000185 0.0000153
```
