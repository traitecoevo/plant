# Check performance on current system using package bench

Check performance on current system using package bench

## Usage

``` r
run_plant_benchmarks(strategy_types = list(FF16 = FF16_Model), iterations = 1)
```

## Arguments

- strategy_types:

  A list of name strategy types to be tests

- iterations:

  The number of iterations to be run

## Value

A dataframe of results

## Details

For branch-to-branch performance comparisons, run \`make\` before
\`devtools::load_all(quiet = TRUE)\` so compiled code is rebuilt with
the package's intended optimization flags.
