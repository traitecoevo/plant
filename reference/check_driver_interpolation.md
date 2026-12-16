# Check how a driver's control points survive interpolation

Extrinsic drivers are interpolated with a monotone (shape-preserving)
cubic Hermite spline, so an interpolated series stays between its
neighbouring control points and a non-negative series never evaluates
negative. What the interpolation does change is the integral: between
two control points the curve is a cubic, not the series' own shape, so a
daily record of discrete depths is smeared across each interval and the
total it delivers departs from the sum supplied. For intermittent
forcing such as daily rainfall,
[`rainfall_pulse`](https://traitecoevo.github.io/plant/reference/rainfall_pulse.md)
events are the faithful route; this check is for deciding whether a
continuous driver is acceptable before committing to a long run.

## Usage

``` r
check_driver_interpolation(
  environment,
  driver_name,
  x,
  y,
  n_eval = 20001,
  warn = TRUE,
  tol_integral = 0.01
)
```

## Arguments

- environment:

  An `Environment` object with the driver already set (via
  `environment$extrinsic_drivers_set_variable(driver_name, x, y)`).

- driver_name:

  Name of the driver to check, e.g. `"rainfall"`.

- x, y:

  The control points that were supplied for this driver. Used to compute
  the intended integral and value range to compare against.

- n_eval:

  Number of points on the fine evaluation grid.

- warn:

  If `TRUE` (default), raise a warning when the interpolated series goes
  negative or its integral departs from the supplied series by more than
  `tol_integral`.

- tol_integral:

  Relative tolerance on the integral mismatch before warning.

## Value

Invisibly, a list with the evaluated `min`, `max`, `frac_negative`, the
`integral_supplied` and `integral_evaluated` (trapezoid), their
`integral_rel_error`, and `negative_area` — the amount spuriously
removed by undershoot. Printed as a short summary as a side effect.

## Details

This runs that inspection: it evaluates the driver on a fine grid and
compares the result against the control points you supplied. The
negative excursion statistics are kept for drivers set from a series
that is itself partly negative, and as a guard should the interpolation
ever change.

## Examples

``` r
e <- TF24_Environment()
t <- seq(0, 2, length.out = 730)
# intermittent daily rainfall: wet season only, most days dry
set.seed(1)
y <- ifelse((t %% 1) > 0.5 & runif(length(t)) < 0.3, 5, 0)
e$extrinsic_drivers_set_variable("rainfall", t, y)
check_driver_interpolation(e, "rainfall", t, y)
#> driver 'rainfall': evaluated range [0, 5] vs supplied [0, 5]
#>   negative at 0.0% of points (area -0)
#>   integral 1.41289 vs supplied 1.41289 (-0.00%)
```
