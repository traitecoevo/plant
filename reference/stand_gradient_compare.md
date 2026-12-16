# Compare two stand gradients.

Two gradients are comparable only if they were taken at the same
`Control`: five of the six entries change the trajectory and so change
the function being differentiated, and the sixth,
`gradient_curvature_floor`, decides which rows exist. See
[`gradient_control`](https://traitecoevo.github.io/plant/reference/gradient_control.md).

## Usage

``` r
stand_gradient_compare(a, b)
```

## Arguments

- a, b:

  Results of `stand_gradient`.

## Value

The element-wise difference `a$gradient - b$gradient`, over the metrics
and traits both carry.
