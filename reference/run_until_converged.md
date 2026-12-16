# Run until the stand's block means settle

Run a patch until its stand has settled, judged on block means of its
snapshots: the burn-in of a continuous patch (plant issue \#519), paid
once and then exported with
[`export_patch_state`](https://traitecoevo.github.io/plant/reference/export_patch_state.md).

## Usage

``` r
run_until_converged(
  x,
  block = 20,
  tol = 0.02,
  t_max = x$parameters$max_patch_lifetime,
  statistics = c("density", "height_max", "environment"),
  snapshot_interval = 1,
  environment_entries = NULL,
  window = 3,
  tol_abs = 0
)
```

## Arguments

- x:

  A `plant_run` stopped before its end (`run(p, until = 0)`), or a
  `DeterministicPatchRunner` built and not yet run to the end, as
  `run(p, ..., until = 0)$solver` is, whose schedule reaches `t_max`.
  Its `snapshot_interval` is set to `snapshot_interval` if it is zero.

- block:

  Years per block.

- tol:

  Relative range of the last `window` block means below which a
  statistic counts as settled.

- t_max:

  Time to give up at; defaults to the run's `max_patch_lifetime`.

- statistics:

  Which of `"density"` (the species' carried density summed),
  `"height_max"` (the tallest cohort with density over the species),
  `"n_live"` (cohorts with density, summed) and `"environment"` (entries
  of the environment's state) to judge. The default leaves out
  `"height_max"` when the absorbing top layer is on, since the layer
  pins it at the absorbing height whatever the stand does.

- snapshot_interval:

  Years between snapshots when the deterministic runner has none set.

- environment_entries:

  Which entries of the environment's state the `"environment"` statistic
  reads. `NULL` (the default) reads every entry but the cumulative flux
  accumulators (TF24's last five), which grow without bound, so that
  their relative change shrinks with time whether or not anything has
  settled.

- window:

  Number of consecutive block means that must agree.

- tol_abs:

  Absolute range below which a statistic counts as settled whatever its
  size: for one that settles at or near zero. Zero, the default, judges
  every statistic relatively.

## Value

A list: `converged`, `time` (where the run stands), and `trace`, a data
frame with one row per block of the block means and the relative range
of each over the window ending there (`rel_*`, `NA` until `window`
blocks have run). Given a `plant_run`, also `run`, the result where the
run now stands.

## Details

The run advances one block at a time with `x$run_to()`. After each block
the mean over that block's snapshots is taken of the chosen statistics,
and the run is converged once the last `window` block means of every
statistic agree: their range is below `tol` times the largest of them in
magnitude, or below `tol_abs`. Judging the range over a window rather
than the change between neighbouring blocks is what lets a steady drift
accumulate into the test instead of passing block by block. It stops
regardless at `t_max`, or when the schedule is consumed, and says which
it was; a last block shorter than `block` runs the patch on to `t_max`
without being tested. Under a stochastic driver the block has to span
several of the driver's correlation times, or the test measures the
driver and not the stand. A statistic that is `NA` in a block – the
tallest cohort of a stand with none alive – cannot settle, and the
function warns which.

A settled stand statistic is not a settled fitness. A drift slower than
`tol` per `window * block` years passes, and an invader's fitness can be
far more sensitive to the stand than the statistic is: a TF24 stand
under constant rain at its equilibrium birth rate was still gaining 0.1
% density a century at year 5000, and the resident's fitness read off it
at years 300 and 500 differed sixfold. Check the quantity you will use
at two times.

## See also

[`tidy_snapshots`](https://traitecoevo.github.io/plant/reference/tidy_snapshots.md),
[`export_patch_state`](https://traitecoevo.github.io/plant/reference/export_patch_state.md)
