# Periodic node introduction times

Node introduction times on a uniform grid, for a run that introduces a
cohort periodically rather than on the front-loaded default schedule of
[`node_schedule_times_default`](https://traitecoevo.github.io/plant/reference/node_schedule_times_default.md):
the continuous patch (plant issue \#519). Times run from `start` in
steps of `by`. By default they stop short of `end`, so consecutive spans
tile without repeating a time: `periodic(0, 100, 1)` and
`periodic(100, 200, 1)` meet at 100 once. A cohort introduced at a run's
`max_patch_lifetime` would never be integrated either.

## Usage

``` r
node_schedule_times_periodic(start, end, by, include_end = FALSE)
```

## Arguments

- start:

  First introduction time.

- end:

  The span's end.

- by:

  Spacing between introductions, in years.

- include_end:

  Whether a time landing on `end` is kept.

## Value

A numeric vector of introduction times, for one species of
`p$node_schedule_times`.

## Details

A schedule for a
[`fitness_window`](https://traitecoevo.github.io/plant/reference/fitness_window.md)
over `[start, end]` is the other case: the window weighs a cohort at
each end, so a schedule ending at `end` needs `include_end = TRUE` to
have the cohort there that the resident has. Without it the window
average misses the last arrival (2 % low for a copy of the resident over
ten). It must start before `start`: on the birth-date coordinate a
species' first cohort takes establishment only from its birth on, so
[`run_mutant`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
refuses a window that weights an invader's first cohort.

## See also

[`fitness_window`](https://traitecoevo.github.io/plant/reference/fitness_window.md)
