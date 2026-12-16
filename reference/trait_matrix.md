# Create trait matrix

Helper function to create trait matrices suitable for
[`generate_strategy`](https://traitecoevo.github.io/plant/reference/generate_strategy.md)
and
[`add_strategies`](https://traitecoevo.github.io/plant/reference/add_strategies.md).

## Usage

``` r
trait_matrix(x, trait_name)
```

## Arguments

- x:

  Values

- trait_name:

  Name of a single trait

## Author

Rich FitzJohn

## Examples

``` r
trait_matrix(c(0.06, 0.12), "lma")
#>       lma
#> [1,] 0.06
#> [2,] 0.12
# Two species, each with its own lma and wood density
trait_matrix(c(0.06, 0.12, 600, 700), c("lma", "rho"))
#>       lma rho
#> [1,] 0.06 600
#> [2,] 0.12 700
```
