# Turn \`species\` component of plant solver output into a tidy data object

Turn \`species\` component of plant solver output into a tidy data
object

Turn \`env\` component of solver output into a tidy data object

Turns output of plant solver into a tidy data object

## Usage

``` r
tidy_species(results)

tidy_env(results)

tidy_patch(results)
```

## Arguments

- results:

  the patch's state at each step, as
  `lapply(res$solver$history, "[[", "state")` gives it for a run with
  `record = "steps"`

## Value

a list, containing outputs of plant solver in tidy format
