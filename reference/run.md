# Run plant

One verb for a run, whatever describes it:

## Usage

``` r
run(x, ...)

# S3 method for class 'plant_scenario'
run(
  x,
  ...,
  until = NULL,
  from = NULL,
  record = character(0),
  refine_schedule = FALSE,
  method = c("deterministic", "stochastic"),
  threads = getOption("plant.threads", 1L)
)

# S3 method for class 'Parameters'
run(x, env = NULL, control = plant::control(), events = NULL, ...)

# S3 method for class 'plant_run'
run(x, ..., until = NULL)

# S3 method for class 'Individual'
run(x, env = NULL, ..., times = NULL, sizes = NULL, size_name = "height")

# S3 method for class 'plant_landscape'
run(
  x,
  ...,
  until = NULL,
  from = NULL,
  record = character(0),
  refine_schedule = FALSE,
  method = c("deterministic", "stochastic"),
  threads = getOption("plant.threads", 1L)
)
```

## Arguments

- x:

  What to run: a scenario, a `Parameters` object, a `plant_run` to
  continue, an `Individual`, or a landscape.

- ...:

  For a `Parameters` object, the arguments below. For an `Individual`
  grown to `sizes`: `time_max`, the time to stop at if a size is never
  reached (default `Inf`); `warn`, whether to warn when sizes are
  dropped (default `TRUE`); and `filter`, whether to drop sizes not
  reached from the result (default `FALSE`).

- until:

  Where to stop: `NULL` runs the whole patch lifetime, and a time stops
  at the first step boundary at or past it. A time at or before the
  start builds the run without taking a step, for a caller that drives
  it:
  [`run_until_converged`](https://traitecoevo.github.io/plant/reference/run_until_converged.md),
  or `run(res, until = )`. Continue with `run(res)`.

- from:

  Where to start: `NULL` starts the patch empty; a state exported with
  [`export_patch_state`](https://traitecoevo.github.io/plant/reference/export_patch_state.md),
  or a `plant_run` (exported where it stands), resumes from it. The
  resumed run introduces nodes on the scenario's own schedule from the
  export on, and applies the events the state still had to come, so no
  pulse or harvest pending at the export is lost. Those events are the
  run's: a scenario given with `from` must carry none of its own. The
  schedule is `p$node_schedule_times`, so a run whose introductions came
  from its own `events` instead resumes on `p`'s; set
  `p$node_schedule_times` to its times.

- record:

  What to keep beyond the outputs every run reports: `"steps"`, the
  patch at every step, which
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) reads; and
  `"states"`, the ODE state at every step, which a gradient sweeps
  ([`stand_gradient`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)).

- refine_schedule:

  Refine the node-introduction schedule before the run, bisecting the
  intervals whose nodes' error exceeds `control$schedule_eps`, up to
  `control$schedule_nsteps` times. The result is a run of the refined
  schedule: if the last pass still bisected, that schedule is run once
  more. An interval halved down to adjacent doubles cannot be bisected
  again; refinement leaves it, stops once nothing it flags can be split,
  and warns, the solver's `unsplittable_node_times` naming the node
  above each such interval. The schedule is in the result's
  `scenario$p`, with the ODE schedule that run took (`ode_times`,
  `ode_step_sizes`, `ode_soil_input_slopes`, `ode_soil_substep_ends`),
  so a later run of those parameters takes those steps exactly; where
  the scenario's events name the introductions, as a resumed run's do,
  their introductions are the refined schedule too, and a run of it
  steps to those ODE times, which agrees to rounding. A resumed run
  refines only the introductions still to come, and not the interval
  before the first of them. With `record = "states"`, refinement's own
  passes keep no states, and the run the result reports keeps them; if
  the refinement converged, that is one more run.

- method:

  `"deterministic"` (the default) or `"stochastic"`.

- threads:

  How many threads rate a patch's cohorts, 1 by default or
  `getOption("plant.threads")` where that is set. A run's result does
  not depend on it: every count gives the same states, steps and
  outputs, to the last bit. More than one pays for a long run of TF24 or
  one of its variants, whose time goes on one leaf solve for each cohort
  at each stage of each step; a few times faster on four to six threads
  is typical. FF16 and K93 rate their cohorts on one thread whatever is
  asked, as do the stochastic solver, a gradient's sweep, a patch with
  too few cohorts to share out, and a process forked from another
  ([`parallel::mclapply`](https://rdrr.io/r/parallel/mclapply.html),
  `future`'s multicore plan). A scenario, a `Parameters` object and a
  landscape take it; a run that is continued keeps the count it was
  started with, and a single plant's run has no cohorts to share. Leave
  it at 1 when many runs already fill the machine's cores.

- env, control, events:

  For a `Parameters` object, as
  [`scenario`](https://traitecoevo.github.io/plant/reference/scenario.md)
  takes them. For an `Individual`, `env` is the `Environment` it grows
  in, or a recipe of one, by default its model's.

- times, sizes:

  For an `Individual`, the times to report it at, finite and not before
  the environment's time, or the sizes to grow it to; either increasing.
  Give one.

- size_name:

  The size `sizes` are of.

## Value

A `plant_run`: a list with `scenario` (what was run, its `p` the
solver's, carrying any refined schedule), `time` and `complete` (where
the run stands), `offspring_production` and `net_reproduction_ratios`
(per species, at `time`), `event_log` (what each event did), `mutants`
(the invaders' `Parameters` for a
[`run_mutant`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
result, else `NULL`), `method`, and `solver`, the live
`DeterministicPatchRunner`. The solver's `ode_times` are its start and
the times of the steps it accepted, and its `ode_rejections` the step
attempts it rejected and retried smaller, each costing a step's rate
evaluations, so a run not pinned to ODE times attempted
`length(ode_times) - 1 + ode_rejections` steps; under `fixed_time_step`
none is rejected. A run pinned to its own steps rejects none of them.
Both describe the solver's last run from its start: with
`refine_schedule`, the run of the refined schedule and none of the
passes before it; for a resumed run, the part after the export; for a
result continued with `run(res)`, the whole run so far; after
[`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md),
the invaders' run, pinned to the residents' steps, or with
`constant = TRUE` adaptive on their own schedule. A finished run that
kept no states is run again to keep them by a gradient, and by
[`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
on its own steps; either takes the steps the run took, and leaves both
as they were. A stochastic result's fitness values are `NULL`, its
`event_log` holds what its events did (a removal reports individuals
drawn for, and those removed per unit area), its `steps` hold what
`record = "steps"` kept, and its solver is a `StochasticPatchRunner`. An
`Individual`'s run returns a `plant_individual_run` instead: a list with
`time` (the times given, or when each size was reached, `NA` for one
that was not), `state` (the ODE state at each time, as a matrix),
`individual` (a list of the plant at each) and `env`, and when grown to
sizes `trajectory`, the time and state at every step taken, the steps
landed on each size among them.

A landscape's run returns a `plant_landscape_run`: a list with
`landscape` (as given, so `run(res$landscape)` runs it again), `patches`
(a `plant_run` per patch, by name; a patch's `scenario` is what that
patch ran, including what reached it down the flows), `transfers` (a
data frame of every amount passed between patches: `time`, `from`, `to`,
`type`, `out_of`, `into` and `amount`, the amount that reached `to`, per
unit of its area), `offspring_production` (per species, the seed
produced per unit of the landscape's area: the patches' values, each
weighted by its patch's share of the area), `net_reproduction_ratios`
(per species, the dominant eigenvalue of the next-generation matrix, in
which a seed arriving in a patch leaves that patch's own ratio of
offspring and the landscape's offspring flows say where those land. With
no offspring flows, seed lands evenly, and the value is the patches'
ratios weighted by their shares of the area. It means what the patches'
ratios mean: under the `"patch_age"` and `"window"` weightings, the
factor by which a species' seed multiplies over a generation across the
landscape; under `"none"`, where a patch's ratio is its seed output over
the whole run per unit of birth rate, a value that grows with the run's
length and compares strategies on one landscape. It is `NA` for a
species whose ratio is not finite in some patch. Both are given only
where every patch holds the same strategies, in the same order, under
the same fitness weighting, and are `NULL` otherwise, as for a
stochastic run. Patches may differ in birth rate. Nothing here finds the
birth rates at which the residents replace themselves), `mutants` (for a
[`run_mutant`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
result, the invaders' `Parameters` in each patch, else `NULL`) and
`method`. [`tidy()`](https://generics.r-lib.org/reference/tidy.html) of
it is a list of each patch's.

A result holds until its solver moves. Whatever moves it – `run()`
continuing it,
[`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md),
[`run_until_converged()`](https://traitecoevo.github.io/plant/reference/run_until_converged.md)
– returns the result that describes it, and every function that takes a
result refuses one whose solver has moved on since.
[`fixed_point_fitness()`](https://traitecoevo.github.io/plant/reference/fixed_point_fitness.md)
uses a result up, so give it every invader in one trait matrix.

[`saveRDS()`](https://rdrr.io/r/base/readRDS.html) keeps everything but
the solver: the values are copies and the scenario holds its environment
as a recipe. A deterministic result read back runs again from its
scenario: `run(res, until = res$time)` rebuilds it where it stood,
taking the same steps, and `run(res)` carries on to the end. That
repeats the run's work. An invaders' result is rebuilt by running its
resident again and then
[`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md).

## Details

- a
  [`scenario`](https://traitecoevo.github.io/plant/reference/scenario.md),
  the bundle of everything a run takes;

- a `Parameters` object, with the rest given as arguments
  (`run(p, env = env)` is `run(scenario(p, env))`);

- a previous result, which continues it to `until`;

- an `Individual`, a single plant grown on its own;

- a
  [`landscape`](https://traitecoevo.github.io/plant/reference/landscape.md),
  several patches and the flows that link them.

`method` chooses the solver: `"deterministic"`, by the method of
characteristics, or `"stochastic"`, the finite population of
individuals, arriving at random and each establishing and dying by
chance. The stochastic run takes the scenario's `p`, `env` and `control`
and runs the whole lifetime. Arrivals are drawn from each species' birth
rate (the curve the deterministic run's inflow reads) over the patch's
area, as a Poisson process in continuous time, not from
`p$node_schedule_times`; the result's `scenario$p` carries the times
drawn. Introductions named in `events` replace them, one arrival per
time.

A stochastic patch is a finite stand of `control$stochastic_patch_area`
m2, 100 by default, set in the run's `control` as in
`control = control(stochastic_patch_area = 400)`. Its mean is not the
deterministic answer: the environment is a nonlinear function of a
random population, so once the canopy closes a small patch's mean stand
departs from the deterministic one, which is its limit as the area
grows. For FF16's default strategy at age 40, the mean density is 50%
below the deterministic density at 5 m2, 28% at 20, 14% at 80 and 3% at
320. Run time grows faster than the area. Averaging many small patches
narrows the noise but not this gap, so a comparison with the
deterministic run needs a large area. The deterministic run has no area:
its state is a density per m2.

The stochastic run has no fitness integral, so its result's fitness
values are `NULL`, and it refuses `until`, `from`, `refine_schedule` and
`record = "states"`. It takes `events`' harvests, resource pulses and
climate extremes, drawing each individual's removal by chance. Its
deaths are drawn every `control$stochastic_death_interval` years, 0.01
by default, which is set in the run's `control`, as in
`control = control(stochastic_death_interval = 0.05)`. Survival is exact
at any interval, but a plant that has died shades the living until the
next draw. Where shade is what kills, a longer interval runs faster and
leaves fewer plants than continuous checks would: in a closing FF16
canopy about 2% fewer at 0.05 and 0.5% at 0.01. Seed R's random number
generator to repeat one.

A single plant is grown by `run(individual, times = )`, which reports it
at each time, or `run(individual, sizes = )`, which grows it to each
size: the time a size is reached is located on the step that crosses it,
and the run lands there, so the time, state and plant reported for a
size describe the same instant. A plant grown on its own sees the
environment it is given, not a patch's shading.

A landscape is run patch by patch. Each patch is run whole, as its own
scenario would be, after the patches that feed it; what those passed
down their flows is added to its scenario first. `record`,
`refine_schedule` and `method` apply to every patch, and `until` and
`from` are refused.

## See also

[`scenario`](https://traitecoevo.github.io/plant/reference/scenario.md),
[`run_mutant`](https://traitecoevo.github.io/plant/reference/run_mutant.md),
[`export_patch_state`](https://traitecoevo.github.io/plant/reference/export_patch_state.md),
[`stand_gradient`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)

## Examples

``` r
# A stand of one FF16 species, run for 20 years
p <- default_parameters("FF16", quiet = TRUE)
p$max_patch_lifetime <- 20
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
res <- run(p, record = "steps")
res$offspring_production
#> [1] 9.798418e-06
head(tidy(res)$species)
#> # A tibble: 6 × 16
#>   species    time  step patch_density  node density log_density height mortality
#>   <chr>     <dbl> <int>         <dbl> <int>   <dbl>       <dbl>  <dbl>     <dbl>
#> 1 1       0           1         0.176     1    1.90       0.641  0.392    0.0107
#> 2 1       0.00001     2         0.176     1    1.90       0.641  0.392    0.0107
#> 3 1       0.00001     2         0.176     2    1.90       0.641  0.392    0.0107
#> 4 1       0.00002     3         0.176     1    1.90       0.641  0.392    0.0107
#> 5 1       0.00002     3         0.176     2    1.90       0.641  0.392    0.0107
#> 6 1       0.00002     3         0.176     3    1.90       0.641  0.392    0.0107
#> # ℹ 7 more variables: fecundity <dbl>, area_heartwood <dbl>,
#> #   mass_heartwood <dbl>, offspring_produced_survival_weighted <dbl>,
#> #   competition_effect <dbl>, height_inverse <dbl>,
#> #   net_mass_production_dt <dbl>

# One plant, grown in full light
pl <- run(FF16_Individual(), times = c(1, 5, 10))
pl$state[, "height"]
#> [1] 0.8192984 4.7027446 9.8996909
```
