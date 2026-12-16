# A rainfall pulse for TF24.

TF24's resources are its soil layers, so a rainfall pulse is a
[`resource_pulse`](https://traitecoevo.github.io/plant/reference/events.md)
of water into one of them. This is the motivating case for the event
mechanism (#522): TF24 otherwise takes rainfall as a smooth cubic
spline, which smears out exactly the variability that matters — large
pulses.

## Usage

``` r
rainfall_pulse(time, depth, layer = 1, env = NULL)
```

## Arguments

- time:

  Event time(s), in years of patch age.

- depth:

  Depth of water delivered, in m — so 13 mm is `0.013`.

- layer:

  Soil layer to deliver it to. The default, 1, is the surface, i.e.
  rain. A deeper layer is irrigation, or a water table rising into the
  profile.

- env:

  Optionally, the `Environment` the run will use, or a scenario's recipe
  of one. When given, `rainfall_pulse()` warns if that environment still
  carries a non-zero continuous `rainfall` driver — pulses *add to* the
  continuous forcing rather than replacing it, so supplying both
  silently double-counts the water. Set the driver to zero to model
  rainfall as pulses alone.

## Value

Event rows, to be combined with
[`events`](https://traitecoevo.github.io/plant/reference/events.md).

## Details

The surface layer accepts what its free capacity allows and sheds the
rest, which is not a corner case: a realistic dryland event (~13 mm)
already exceeds a moderately wet layer's capacity. `solver$event_log`
reports how much of each pulse landed and how much was shed.

## See also

[`events`](https://traitecoevo.github.io/plant/reference/events.md),
[`resource_pulse`](https://traitecoevo.github.io/plant/reference/events.md)

## Examples

``` r
p <- default_parameters("TF24", quiet = TRUE)
p <- add_strategies(p, trait_matrix(1, "lma"))
ev <- events(
  events_default(p),
  rainfall_pulse(time = c(1.5, 3.2), depth = c(0.013, 0.050))
)
```
