# Sensitivity of the stand metrics to the ODE state at the current time.

One row per metric – the census metrics, then for a model that declares
its fitness differentiable each species' net reproduction ratio and
offspring production, named as
[`stand_gradient`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)
names them – and one column per ODE state entry, in the order
`x$patch$ode_state` writes. This is what the reverse pass starts with.
On the birth-date coordinate, the only one the gradient runs on, the
trapezium weights are constants, so the cohort-height columns carry the
integrand's response alone.

## Usage

``` r
stand_census_state_adjoint(x)
```

## Arguments

- x:

  A run `DeterministicPatchRunner` object, or a `plant_run`, for the
  FF16, TF24 or TF24f model, on the birth-date coordinate (TF24's
  default; `control(node_density_coordinate = "birth_date")` for FF16).

## Value

A numeric matrix, metrics by ODE state entries.
