# Which of a gradient's metrics were refused.

Refusal is metric-level: a sum has no defined value with an undefined
term, so a refused metric's whole row is `NaN` and one reason serves it.

## Usage

``` r
stand_gradient_refused(g)
```

## Arguments

- g:

  A result of `stand_gradient`.

## Value

A named logical, one entry per metric.
