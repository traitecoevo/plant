# A strategy's crown shape

The vertical distribution of a plant's leaf area, as the model computes
it through its crown shape (`CanopyShape`): `Q`, the fraction of the
leaf area above relative height `u = z / H`, which is the shade the
plant casts at `u`; and `q = -dQ/du`, the leaf area's density in `u`.
For FF16, TF24 and K93 alike this is the Yokozawa profile set by
`pars$eta`. K93's profile spreads basal area over stem diameter rather
than leaf area over height.

## Usage

``` r
canopy_profile(strategy, u = seq(0, 1, length.out = 101), control = NULL)
```

## Arguments

- strategy:

  A strategy (a `FF16_Model`, `TF24_Model`, `K93_Model`, ...), such as
  `p$strategies[[1]]`.

- u:

  Relative heights, in \[0, 1\].

- control:

  The run's `Control`, or `NULL` for the strategy's own.

## Value

A list: `profile`, a tibble of `u`, `Q` and `q`; and `eta_c`, the
Yokozawa profile's leaf-area-weighted mean of `u`.

## Details

Under FF16's `"flat-top-soft-box"` shading model `Q` is instead the
smoothed step of shade the model has the crown cast, and `q` its
density; `eta_c` is still the Yokozawa profile's, which the model's
sapwood and the step's centre read, so it is the mean of `u` under `q`
only where the step lies wholly within the crown (`eta_c > 0.5`).

The shading model is resolved from the strategy's own `control`, with
each model's default where it is empty. A strategy taken from a run's
parameters carries an empty one, so pass the run's control, which
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) keeps as
`$control`.

## See also

[`model_size`](https://traitecoevo.github.io/plant/reference/model_size.md)

## Examples

``` r
crown <- canopy_profile(FF16_Model(), u = seq(0, 1, by = 0.25))
crown$profile
#> # A tibble: 5 × 3
#>       u     Q          q
#>   <dbl> <dbl>      <dbl>
#> 1  0    1     0         
#> 2  0.25 1.000 0.00000572
#> 3  0.5  1.000 0.0117    
#> 4  0.75 0.938 0.982     
#> 5  1    0     0         
crown$eta_c
#> [1] 0.8861538
```
