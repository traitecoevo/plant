# Create a TF24t Plant or Node

TF24t is TF24 with phylloptim's lasting leaf thermal-damage and
acclimation layer switched on (#566). It adds four ODE states after
TF24's: `acclim_thermostab`, `impaired`, `damaged` and `mean_leaf_temp`.
Its thermal parameters sit at the top level of
[`TF24t_Model`](https://traitecoevo.github.io/plant/reference/TF24t_Model.md),
with every rate constant per day. The Penman-Monteith energy balance is
always on, so the `leaf_temp` driver is read as air temperature.

## Usage

``` r
TF24t_Individual(s = TF24t_Model())
```

## Arguments

- s:

  A
  [`TF24t_Model`](https://traitecoevo.github.io/plant/reference/TF24t_Model.md)
  object
