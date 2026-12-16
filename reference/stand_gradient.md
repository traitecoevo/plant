# Gradient of a stand's metrics with respect to traits.

Doubles in and doubles out: the active scalar is created and destroyed
inside one call and never crosses into R.

## Usage

``` r
stand_gradient(
  x,
  metrics = NULL,
  traits = NULL,
  hyperpar = param_hyperpar(x$parameters),
  mode = c("auto", "reverse", "forward")
)
```

## Arguments

- x:

  A run `DeterministicPatchRunner` object, or a `plant_run`, for the
  FF16, TF24 or TF24f model, on the birth-date coordinate (TF24's
  default; `control(node_density_coordinate = "birth_date")` for FF16).
  The sweep reads the state at every step. A run that kept none (one run
  without `record = "states"`) is run again inside this call to keep
  them, which costs as much as the run did and gives the same numbers;
  the solver keeps them afterwards (`x$keep_states` is then `TRUE`), so
  a second call does not repeat it. Run with `record = "states"` to pay
  for the run once.

- metrics:

  Metric names to differentiate; defaults to every metric the model
  declares: the census metrics
  ([`stand_census`](https://traitecoevo.github.io/plant/reference/stand_census.md))
  and, for a model that declares its fitness differentiable, each
  species' `"<species>.net_reproduction_ratio"` and
  `"<species>.offspring_production"`
  ([`stand_fitness`](https://traitecoevo.github.io/plant/reference/stand_census.md)).
  The steps are recorded once for all the metrics asked for, and each
  further metric adds only a walk back over them, a small part of the
  first metric's cost; under the sweep, asking for fewer traits saves
  nothing (see `mode`).

- traits:

  Column names to differentiate with respect to; defaults to every
  differentiable trait every species declares. A column is named for its
  species and its parameter, as `"1.lma"`.

- hyperpar:

  The hyperparameter function the strategies were built with, by default
  the one
  [`add_strategies()`](https://traitecoevo.github.io/plant/reference/add_strategies.md)
  uses; or `NULL` for partial derivatives. See the section on traits and
  parameters.

- mode:

  How the gradient is computed. `"reverse"` sweeps back over the
  recorded steps once per metric, at the same cost whatever the number
  of traits. `"forward"` walks forward over the same steps carrying one
  direction per trait column, up to eight in a walk, so its cost grows
  with the columns and does not depend on the number of metrics. It is
  for FF16 only, and an error for any other model. `"auto"`, the
  default, takes the forward route where it can when fewer than nine
  columns are needed, and the sweep otherwise. The two routes give the
  same shape, names and refusals; a partial derivative agrees to
  rounding (about 1e-15 of the metric's largest entry), and a total
  through a hyperparameter function can lose more to cancellation in the
  chain rule. Under a hyperparameter function the columns counted are
  the ones the chain rule reads: the traits asked for and each parameter
  derived from them that moves with one (FF16's lma adds `k_l` and
  `r_l`).

## Value

A list with `value`, the metrics at the end of the run; `gradient`, a
metrics-by-traits matrix; `refusal`, one entry per metric holding the
reason and the species it was found in (`NA` where it belongs to none),
or `NULL` where the metric answered; and `control`, the entries the
gradient was taken at.

Refused outright, with an error: a run on the height coordinate or in a
constant field; with the absorbing top layer on, a run with a harvest or
climate extreme that reached any cohort; a strategy no gradient exists
for whatever its run (TF24's deep-crown shading or sapwood acclimation,
`a_sw > 0`), refused before a run that kept no states is repeated; and a
trade-off that derives a parameter an equation reads and that has no
column.

A run resumed from
[`export_patch_state()`](https://traitecoevo.github.io/plant/reference/export_patch_state.md)
is differentiated from its resume time, with the exported state held
fixed: how that state depends on the traits is not in the gradient. For
an invader of a resumed resident that is exact, since the invader's own
cohorts all start after the resume. For the resident it is an
approximation, to be stated beside any resident gradient taken that way.
With the absorbing top layer on (`Control$absorb_epsilon`), which
cohorts are absorbed is held as the run chose it, and what they carry
into the layer and the height it is pinned at move with the traits.

## Details

Two terms, because a census reads the traits as well as the state. The
reverse pass starts on the states the census reads at the end of the run
and runs back over the steps the adaptive pass resolved; added to it is
the census's own reading of the traits at that state, which is not a
sensitivity of the state and so no sweep produces it.

## Traits and parameters

A column is the derivative as its trait moves through the construction
that built the strategy, which is what a difference through
[`add_strategies()`](https://traitecoevo.github.io/plant/reference/add_strategies.md)
measures. The hyperparameter function derives some parameters from the
traits (TF24's testing trade-offs, `default_hyperpar("TF24")`, which
sets twelve parameters, among them `k_l`, `r_l`, `d_I`, `a_f3` and the
stem curve, from six traits including `lma`), so a trait's column is its
own partial plus each derived parameter's partial times that parameter's
derivative with respect to the trait. The function is closed-form, so
that derivative is a central difference of the function itself, and
costs no model run.

Every derived parameter leaves the columns, as
`colnames(hyperpar(matrix(numeric(0), 1, 0), s, filter = FALSE))` lists
them for a strategy `s`. Each requested species' derived parameters are
checked against its traits first: a strategy built by hand (TF24's
default is not on its trade-off), edited after it was built, built at an
input it does not keep (FF16's `narea`), or built through another
function, is refused rather than differentiated along a trade-off it
does not lie on. Pass the function it was built with, or
`hyperpar = NULL`.

With `hyperpar = NULL` every parameter the model can differentiate has a
column, and each is a partial derivative with every other parameter
fixed.

A column can be zero because of another parameter's value. FF16, TF24
and TF24f offer the coarse-root pool's `a_cr1`, `r_cr` and `k_cr`. At
the default `a_cr1 = 0` the pool is empty, so the columns of its
respiration and turnover rates, `r_cr` and `k_cr`, are exact zeros by
construction, not findings about the pool; `a_cr1`'s own column is live
there. Set `a_cr1 > 0` to read the other two.

A refused metric's whole row is `NaN`: a sum has no defined value with
an undefined term, so refusal is metric-level and carries no
localisation within a metric. Every other number is one the sweep
computed, an exact zero included — a parameter no gradient exists for
cannot be asked for, so it never reaches a column. `psi_crit` and
`root_psi_crit` are two such: each is derived from its curve's
`(P50, c)` pair, which `phylloptim` derives for itself, so setting one
reaches no equation and asking for its gradient errors rather than
returning a zero.

## An invader against a recorded resident

After `x$run_mutant(p)`, a gradient is of the invaders' metrics in the
residents' recorded field, which the invaders read at each rate
evaluation and do not move, so it carries no derivative: the rare-mutant
derivative. A run of `x$run_mutant_constant()` is refused. An invasion
that kept no states is run again, as an invasion, to keep them; set
`x$keep_states <- TRUE` before it to save that run. Several invaders in
`p` share one run and each has its own columns, and the sweep's cost
grows with their cohorts, so a set of invaders costs about what running
them one at a time does. An invader of a resumed resident starts at the
resume time, as `run_mutant` requires.

## The birth rate

For a species run at a constant birth rate the column
`"<species>.birth_rate"` is the derivative with respect to that rate,
which reaches the density every cohort is born at and the offspring
integral. A species with a variable birth rate has no such column.

## A single entry can dominate a second moment

A gradient taken where the run crosses an unresolved event — a cohort
reaching `hmat` between two steps, say — is a derivative of the
trajectory's step placement rather than of the model, and it can be two
orders larger than its neighbours. One measured cell was 211 times the
median of its grid.

Do not average such a grid, and do not form a covariance from one. A
single outlying cell dominates any second moment, which is the first
thing an active-subspace or sensitivity workflow computes, so the
reduction inherits the step placement instead of the ecology. Treat a
gradient far outside its neighbourhood as a diagnostic: nudge the trait
a fraction of a percent and take the answer that is stable, or resolve
the event by forcing a step at the crossing.

## Examples

``` r
p <- default_parameters("FF16", quiet = TRUE)
p$max_patch_lifetime <- 10
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
# Gradients need density carried in birth date
res <- run(p, control = control(node_density_coordinate = "birth_date"),
           record = "states")
# Columns are named by species index and trait
g <- stand_gradient(res, traits = "1.lma")
g$value
#>                leaf_area        mass_above_ground                area_stem 
#>             2.691094e+00             4.768415e+00             1.026243e-03 
#> 1.net_reproduction_ratio   1.offspring_production 
#>             1.606533e-11             1.606533e-11 
g$gradient
#>                                 1.lma
#> leaf_area                4.900112e+00
#> mass_above_ground        1.233756e+01
#> area_stem                1.546753e-03
#> 1.net_reproduction_ratio 2.137716e-10
#> 1.offspring_production   2.137716e-10
```
