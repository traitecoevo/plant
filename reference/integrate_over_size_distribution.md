# Integrate over the size distribution for each species at each time point, to give totals of each variable

A run carried in birth date (\`control(node_density_coordinate =
"birth_date")\`, the default for the TF24 models) is integrated over
birth date: the density per unit birth date, and its product with each
variable, are interpolated between nodes with a shape-preserving cubic
and integrated exactly. Across a cohort that has just formed, density
per unit height can fall several hundredfold, and a trapezium in height
overcounts there; in birth date the integrand is smooth. A run carried
in height is integrated over height with the trapezium rule.

## Usage

``` r
integrate_over_size_distribution(
  tidy_species_data,
  lower = -Inf,
  upper = Inf,
  coordinate = c("auto", "birth_date", "height")
)
```

## Arguments

- tidy_species_data:

  output of either \`tidy_patch\` or \`tidy_species\`. Integrating over
  birth date needs every step of the run, because a node's birth date is
  the time it first appears.

- lower, upper:

  heights bounding the integral; the defaults integrate over the whole
  size distribution. Over birth date, a bound cuts where the
  interpolated height of the cohorts crosses it. Over height, a bound
  that falls between two nodes takes the integrand by linear
  interpolation, as the trapezium rule already assumes. Either way,
  totals over adjacent ranges sum to the total over their union. For a
  finer height grid, interpolate with \`interpolate_to_heights()\`
  first.

- coordinate:

  \`"auto"\` (the default) integrates over birth date when the run
  carries density in birth date, and over height otherwise;
  \`"birth_date"\` and \`"height"\` choose one. \`"height"\` gives the
  trapezium totals this function returned before it integrated over
  birth date.

## Value

a tibble whose columns provide metrics on integrated totals for each
variable for each species at each time. \`min_height\` is the lowest
height in the integrated range, and is \`NA\` when the range holds no
individuals (the totals are then zero).

## Examples

``` r
p <- default_parameters("FF16", quiet = TRUE)
p$max_patch_lifetime <- 20
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
out <- expand_state(tidy(run(p, record = "steps")))
stand <- integrate_over_size_distribution(out$species)
tail(stand[, c("time", "species", "density", "area_leaf")])
#> # A tibble: 6 × 4
#>    time species density area_leaf
#>   <dbl> <chr>     <dbl>     <dbl>
#> 1  10.0 1          4.40      2.69
#> 2  12.0 1          5.59      2.52
#> 3  14.0 1          7.04      2.43
#> 4  16.0 1          8.47      2.48
#> 5  18.0 1          9.45      2.70
#> 6  20   1          8.67      2.87
```
