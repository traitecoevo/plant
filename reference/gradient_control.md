# The `Control` entries a census gradient depends on.

The entries inside a rate evaluation and the schedule that move the
gradient. Three are tolerances of a model's inner solves: the leaf's
(`GSS_tol_abs`, `ci_abs_tol`) and a newborn's height
(`offspring_height_tol`). One is a finite-difference step
(`node_gradient_eps`) and one the schedule's refinement tolerance
(`schedule_eps`). The sixth, `gradient_curvature_floor`, moves no
forward number and still decides which rows exist, by refusing a collar
response the profit curvature is too small to support. The list is the
same for every model, so it holds entries a model does not read (FF16
reads neither leaf tolerance nor the floor): two of its gradients that
differ only there are refused although they are equal, and no two that
differ in one are compared. The ODE integrator's tolerances and step
bounds move the trajectory too, and are the run's own `Control`, not
listed here. `stand_gradient` records these and `stand_gradient_compare`
refuses a pair that disagrees.

## Usage

``` r
gradient_control(x)
```

## Arguments

- x:

  A run `DeterministicPatchRunner` object, or a `plant_run`, for the
  FF16, TF24 or TF24f model, on the birth-date coordinate (TF24's
  default; `control(node_density_coordinate = "birth_date")` for FF16).

## Value

A named numeric vector of length six.
