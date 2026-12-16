# Weight arrivals by a window

Weight arrivals by a window of the run: the continuous patch's regime
(plant issue \#519). Where the default `fitness_weighting = "patch_age"`
weights a cohort by the density of patches at its age under a Weibull
disturbance regime, this weights it by when it arrived in one long run:
a cohort born inside `[start, end]` carries the tabulated weight at its
birth date and a cohort born outside carries zero. The net reproduction
ratio is then the weighted mean, over the cohorts the run introduced, of
a cohort's lifetime output: the trapezium over birth dates of output
times weight, divided by the trapezium of the weight on the same grid,
so a uniform window is the exact mean however its edges sit against the
introduction grid. Patch survival is one.

## Usage

``` r
fitness_window(p, start, end, weight_x = numeric(0), weight_y = numeric(0))
```

## Arguments

- p:

  A `Parameters` object.

- start, end:

  The window, in years of the run.

- weight_x, weight_y:

  Optional knots of the weight over the window; `weight_x` increasing,
  `weight_y` non-negative. Omit both for a uniform window.

## Value

The modified `Parameters` object, with `fitness_weighting = "window"`.

## Details

With no knots the window is uniform, each birth date weighted
`1 / (end - start)`. Knots give a piecewise-linear weight, constant at
the end knots' values beyond them: a germination opportunity built from
the same rainfall series that drives the run, say.

The run must extend past `end` by the longest lifespan that matters, or
the last arrivals' output is truncated; and the window should open after
the stand's burn-in, which
[`export_patch_state`](https://traitecoevo.github.io/plant/reference/export_patch_state.md)
lets a run pay once.

The window is closed at both ends, because the trapezium over
`[start, end]` needs a cohort at each. Invaders introduced only inside
the window need one at `end` too:
`node_schedule_times_periodic(start, end, by, include_end = TRUE)`.

## See also

[`node_schedule_times_periodic`](https://traitecoevo.github.io/plant/reference/node_schedule_times_periodic.md)
