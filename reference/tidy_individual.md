# Turn \`results\` of plant solver, when solving individuals into a tidy data object

Turn \`results\` of plant solver, when solving individuals into a tidy
data object

## Usage

``` r
tidy_individual(results)
```

## Arguments

- results:

  plant solver output.

## Value

a tibble with the step, the time, and one column per state the model
integrates, named as the model names them
