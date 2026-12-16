# Tidy a run's snapshots

Flatten the thinned record of a run. With `x$snapshot_interval` set
before the run, the deterministic runner keeps one summary per interval
instead of a copy of the whole patch per leg: per species the node
counts, the tallest cohort carrying density, the trapezium of the
carried density over the birth-date grid and every node's lifetime
offspring output, plus the environment's own state.

## Usage

``` r
tidy_snapshots(x)
```

## Arguments

- x:

  A `DeterministicPatchRunner` or `plant_run` that was run with a
  positive `snapshot_interval`.

## Value

A list of three: `species`, a data frame with one row per snapshot and
species (`time`, `species`, `n_nodes`, `n_live`, `n_retired`,
`height_max`, `density`, which includes what the absorbing top layer
carries, and `top_density`); `environment`, a data frame with one row
per snapshot of `time` and the environment's state entries (`env_1`,
...); and `fecundity`, a list over snapshots of lists over species of
each node's lifetime offspring output.

## Details

Read on the birth-date coordinate, which a continuous patch runs on:
`density` is the trapezium of the carried density over the nodes' birth
dates, a number of individuals per unit area, without the closing
interval to the boundary node that a census adds; on the height
coordinate it is the same trapezium over birth dates of a density in
height, which is not a count. `n_retired` counts the nodes carrying no
density, frozen or not, so it is `n_nodes - n_live`. The per-node
`fecundity` vectors grow with the node list, so their memory grows with
the square of the run's length (about 6 MB at a snapshot a year over
1000 years of one species); a coarser interval cuts it.

## See also

[`run_until_converged`](https://traitecoevo.github.io/plant/reference/run_until_converged.md)
