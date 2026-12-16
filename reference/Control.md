# Control parameters

The numerical settings of a run: the stepper's tolerances, schedule
refinement, the leaf solves and the canopy approximation. None of them
is biology, and the defaults suit most runs;
[`control()`](https://traitecoevo.github.io/plant/reference/control_presets.md)
changes a few fields, and
[`control_accurate()`](https://traitecoevo.github.io/plant/reference/control_presets.md)
and
[`control_tf24()`](https://traitecoevo.github.io/plant/reference/control_presets.md)
are presets for high accuracy and for TF24.

## Usage

``` r
Control(..., values = list(...))
```

## Arguments

- ..., values:

  Values to initialise the struct with (either as variadic arguments, or
  as a list, but not both).

## Fields

Every field, with its default as the C++ constructor sets it.

- `function_integration_rule`:

  Default `21` (points). The Gauss-Kronrod rule (15, 21, 31, 41 or 51
  points) used for every integral over a crown or a leaf profile. When
  to change it: Rarely; raise it only to check that a result does not
  depend on it.

- `shading_model`:

  Default `""`. How a crown is lit: "deep-crown" integrates
  photosynthesis over the crown's depth, "mean-light" photosynthesises
  once at the crown's mean light, "crown-centre" once at its centre, and
  "ppa" uses discrete light layers (FF16 only). Empty means each model's
  own choice, deep-crown for FF16 and mean-light for TF24. When to
  change it: To compare canopy approximations. "ppa" is experimental.

- `ppa_layer_optical_depth`:

  Default `0.5` (optical depth). With "ppa" shading, the thickness of
  one light layer; 0.5 is one unit of leaf area index at FF16's default
  extinction coefficient. When to change it: Only with "ppa" shading.

- `ppa_layer_smoothing`:

  Default `0.3` (fraction of a layer). With "ppa" shading, the share of
  each layer over which light ramps smoothly to the next; towards 0 the
  profile becomes a hard step the adaptive stepper cannot integrate.
  When to change it: Only with "ppa" shading.

- `offspring_height_tol`:

  Default `1e-12` (m, or canopy openness). Tolerance of two root-finds:
  a newborn's height (in m), and the light compensation point (in canopy
  openness, from 0 to 1). Fitness magnifies the error in the height, so
  it is kept far below what the height itself needs. When to change it:
  Rarely; loosening it makes fitness differences at small trait steps
  jump.

- `node_gradient_eps`:

  Default `1e-06` (m). Step of the finite difference of a cohort's
  growth rate with respect to height, which the height coordinate's
  density rate needs. When to change it: Only when running in the height
  coordinate.

- `node_gradient_direction`:

  Default `-1`. Direction of that difference: -1 backward, 1 forward, 0
  central. When to change it: Only when running in the height
  coordinate.

- `node_gradient_richardson`:

  Default `FALSE`. Whether that difference is refined by Richardson
  extrapolation. When to change it: Only when running in the height
  coordinate.

- `node_gradient_richardson_depth`:

  Default `4` (steps). How many Richardson steps refine it. When to
  change it: Only when running in the height coordinate.

- `node_density_coordinate`:

  Default `"auto"`. The coordinate a cohort's density is carried in:
  "birth_date", "height", or "auto" for the model's own choice. The two
  agree only for a model whose growth depends on size alone. When to
  change it: To compare the coordinates; leave it at "auto" otherwise.

- `absorb_epsilon`:

  Default `0` (fraction). With a value above zero, a cohort that has
  reached the height at which it puts all but this fraction of its
  maximum into reproduction is absorbed into one top cohort per species,
  so a stand that runs on can settle. Zero absorbs nothing. When to
  change it: For a continuous patch (experimental).

- `ode_step_size_initial`:

  Default `1e-06` (years). The stepper's first step. When to change it:
  Rarely.

- `ode_step_size_min`:

  Default `1e-06` (years). The smallest step the stepper takes. It is a
  floor, not a refusal: a step that would need to be smaller is taken at
  this size. When to change it: Lower it if a stiff stand needs smaller
  steps than this; raising it trades accuracy for time.

- `ode_step_size_max`:

  Default `5` (years). The largest step the stepper takes. When to
  change it: Lower it to resolve drivers that change faster than the
  steps would otherwise follow.

- `ode_tol_rel`:

  Default `1e-05` (relative). Relative error tolerance of each step,
  read in the root-mean-square norm over the whole state. When to change
  it: The main accuracy setting, with ode_tol_abs. control_accurate()
  tightens both.

- `ode_tol_abs`:

  Default `1e-05` (state units). Absolute error tolerance of each step.
  When to change it: With ode_tol_rel.

- `ode_a_y`:

  Default `1`. Weight of the state itself in the error scale of each
  step. When to change it: Rarely.

- `ode_a_dydt`:

  Default `0`. Weight of the step times the state's rate in the error
  scale of each step. When to change it: Rarely.

- `ode_soil_substep`:

  Default `FALSE`. Whether TF24's soil is substepped where a step is
  past the stepper's stability limit on it. A step that spans a change
  in rain is substepped whatever this is. When to change it: For TF24
  runs whose soil forces very small steps; control_tf24() sets it.

- `ode_soil_substep_tol`:

  Default `1e-09` (relative). The relative tolerance that chooses the
  soil's substeps; the absolute is 1e-4 of it. When to change it: Only
  with ode_soil_substep.

- `ode_tol_scale_soil`:

  Default `3` (multiplier). Multiplies the tolerance on TF24's soil
  layers, so above 1 loosens it. When to change it: Set it to 1 for a
  run whose soil water is the result of interest; control_accurate()
  does.

- `ode_soil_uptake_response`:

  Default `TRUE`. Whether a step that substeps TF24's soil lets the
  uptake from each layer follow the layer's own water through the
  substeps, using the slopes each plant's leaf gives. Off, the uptake is
  held on a line in time across the step, and roots that move water
  between dry layers hold the step to about a day. When to change it:
  Leave it on, but off for a run to be differentiated, which the
  gradient refuses with it on; off also reproduces runs made before
  plant 3.0.0.

- `fixed_time_step`:

  Default `0` (years). Above zero, the deterministic runner takes
  forward Euler steps of this size instead of adaptive steps. Zero means
  adaptive. When to change it: To compare with a fixed-step model
  (experimental).

- `schedule_nsteps`:

  Default `20` (passes). The most passes schedule refinement makes. When
  to change it: Raise it if run(refine_schedule = TRUE) stops before the
  schedule meets schedule_eps.

- `schedule_eps`:

  Default `0.02` (relative). Schedule refinement splits the interval
  below any cohort whose error exceeds this. When to change it: Lower it
  for a more accurate fitness; control_accurate() does.

- `schedule_verbose`:

  Default `FALSE`. Whether schedule refinement reports each pass. When
  to change it: To watch a refinement that is slow.

- `gradient_curvature_floor`:

  Default `0.001`. The smallest leaf profit curvature a TF24 stand
  gradient divides by; below it the water rows of the gradient are
  refused. When to change it: Rarely.

- `GSS_tol_abs`:

  Default `0.001` (MPa). Tolerance of the leaf's golden-section fallback
  search (TF24). When to change it: Rarely.

- `vulnerability_curve_ncontrol`:

  Default `800` (points). Control points of the spline over a TF24
  leaf's vulnerability curve; phylloptim's default. When to change it:
  Rarely.

- `ci_abs_tol`:

  Default `0.001`. Tolerance of the leaf's solve for internal CO2 on
  phylloptim's Medlyn route; TF24's own leaf solve does not read it.
  When to change it: Rarely.

- `ci_niter`:

  Default `1000` (iterations). The most iterations of that solve, on the
  same route. When to change it: Rarely.

- `stochastic_death_interval`:

  Default `0.01` (years). The stochastic runner draws deaths at every
  multiple of this interval; between draws a plant that has died still
  shades the living. When to change it: Lower it when shade-driven
  deaths matter (experimental runner).

- `stochastic_patch_area`:

  Default `100` (m^2). The ground area of a stochastic patch. Its mean
  differs from the deterministic stand by more the smaller the area.
  When to change it: Raise it to bring the stochastic mean closer to the
  deterministic stand (experimental runner).

## See also

[`control`](https://traitecoevo.github.io/plant/reference/control_presets.md),
[`control_accurate`](https://traitecoevo.github.io/plant/reference/control_presets.md)

## Examples

``` r
ctrl <- Control()
ctrl$ode_tol_rel
#> [1] 1e-05
ctrl <- Control(ode_tol_rel = 1e-6, ode_tol_abs = 1e-6)
```
