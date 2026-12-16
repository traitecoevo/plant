# Changelog

## plant 3.0.0

The first release since 2.0.0 (February 2021), and the first to build on
odelia and phylloptim, which it pins by tag: odelia 0.13.1 and
phylloptim 0.42.4. The interface has changed throughout, so code written
for 2.0.0 needs migrating. Every interface change is listed under
“Breaking changes” below as an `old -> new` mapping, and the
`plant-update-interface` skill in this repository reads that list to
apply it to a downstream repository. Which models and runners the family
stands behind, and which are experimental, is set out in plant-meta’s
[support
tiers](https://github.com/traitecoevo/plant-meta/blob/main/governance/support-tiers.md).

### Breaking changes

These change the R-facing interface and require updating downstream
code. Each entry gives the `old -> new` migration; the
`plant-update-interface` skill
(`.claude/skills/plant-update-interface/`) reads this section to migrate
products using plant.

- **TF24’s substepped soil now takes the uptake at each substep’s own
  water ([\#954](https://github.com/traitecoevo/plant/issues/954)).** A
  new `Control` field, `ode_soil_uptake_response`, on by default, hands
  the soil’s substeps the slope of each layer’s uptake in each layer’s
  water, from the leaf’s derivative, so the soil’s fast response to its
  own water is integrated inside the substeps and no longer limits the
  step. Where a run substeps the soil (with `ode_soil_substep = TRUE`,
  or where the rain is a series), it takes fewer steps and its numbers
  move within the tolerance: on fieldtrial’s alpine ash, 7,921 attempts
  where it took 18,415, and offspring within 0.1% of a tight reference.
  A run that never substeps the soil is unchanged bit for bit. TF24f
  takes no slopes, its collar being held rather than optimised. The
  stand gradient refuses a run whose substeps took the slopes, because
  it would hold them fixed while they move with every trait. This is a
  **semantic** change to an unchanged call. Migration:

  - a substepped TF24 run, to reproduce the earlier numbers -\> add
    `ode_soil_uptake_response = FALSE` to its `Control`
  - a substepped TF24 run that is then differentiated
    ([`stand_gradient()`](https://traitecoevo.github.io/plant/reference/stand_gradient.md),
    `census_trait_gradient()`, the tangents) -\> run it with
    `ode_soil_uptake_response = FALSE`

- **Twenty-six internal names are no longer exported
  ([\#953](https://github.com/traitecoevo/plant/issues/953)).** They are
  classes and helpers a user does not construct, constructors that
  [`base_parameters()`](https://traitecoevo.github.io/plant/reference/base_parameters.md)
  and
  [`Individual()`](https://traitecoevo.github.io/plant/reference/Individual.md)
  already cover, and deprecated entry points; each is still reachable as
  `plant:::name` while code migrates. Migration:

  - [`FF16_Parameters()`](https://traitecoevo.github.io/plant/reference/FF16_Parameters.md),
    [`K93_Parameters()`](https://traitecoevo.github.io/plant/reference/FF16_Parameters.md),
    [`TF24_Parameters()`](https://traitecoevo.github.io/plant/reference/TF24_Parameters.md),
    [`TF24f_Parameters()`](https://traitecoevo.github.io/plant/reference/TF24f_Parameters.md),
    [`TF24t_Parameters()`](https://traitecoevo.github.io/plant/reference/TF24t_Parameters.md),
    [`TF24w_Parameters()`](https://traitecoevo.github.io/plant/reference/TF24w_Parameters.md)
    -\> `base_parameters("FF16")` (and so on), then set fields on the
    result
  - `TF24f_Individual(s)`, `TF24t_Individual(s)`, `TF24w_Individual(s)`
    -\> `Individual("TF24f", "TF24_Env")(s)` (and so on)
  - [`TF24f_Individual()`](https://traitecoevo.github.io/plant/reference/TF24f_Individual.md),
    with no strategy -\>
    `Individual("TF24f", "TF24_Env")(TF24f_Model())` (and so on)
  - `TF24f_expand_state(x)`, `TF24t_expand_state(x)`,
    `TF24w_expand_state(x)` -\> `expand_state(x)`
  - [`FF16_Pars()`](https://traitecoevo.github.io/plant/reference/FF16_Pars.md),
    [`K93_Pars()`](https://traitecoevo.github.io/plant/reference/K93_Pars.md),
    [`TF24_Pars()`](https://traitecoevo.github.io/plant/reference/TF24_Pars.md)
    -\> read or set `s$pars` on a strategy from
    [`FF16_Model()`](https://traitecoevo.github.io/plant/reference/FF16_Model.md)
    (and so on)
  - `environment_type(model)` (removed from exports) -\> no equivalent;
    `base_parameters(model)` and `Environment(model)` take the model’s
    name
  - `Schedule(n)`,
    [`Disturbance_Regime()`](https://traitecoevo.github.io/plant/reference/Disturbance_Regime.md),
    [`No_Disturbance()`](https://traitecoevo.github.io/plant/reference/No_Disturbance.md)
    (removed from exports) -\> no equivalent; a run builds its own, and
    [`Weibull_Disturbance_Regime()`](https://traitecoevo.github.io/plant/reference/Weibull_Disturbance_Regime.md)
    stays exported
  - `strategy_list(x, parameters)` -\>
    `generate_strategy(parameters, x)`
  - `expand_parameters(trait_matrix, p)` -\>
    `add_strategies(p, trait_matrix)`
  - `mutant_parameters(trait_matrix, p)` -\>
    `add_mutant(p, trait_matrix)`
  - [`plant_log_console()`](https://traitecoevo.github.io/plant/reference/plant_log_console.md)
    (removed from exports) -\> nothing; it had no effect
  - [`run_plant_benchmarks()`](https://traitecoevo.github.io/plant/reference/run_plant_benchmarks.md)
    -\> `plant:::run_plant_benchmarks()`
  - `registry_values(registry, model)` -\>
    `plant:::registry_values(registry, model)`
  - `Leaf(...)` -\> `plant:::Leaf(...)`, which keeps every member;
    plant’s binding clashed with phylloptim’s
  - `Leaf(...)` -\> `phylloptim::Leaf(...)` only where none of plant’s
    own member names below is used. The two bindings take the same
    constructor arguments and wrap the same C++ class, but name some
    members differently:
    - `leaf$set_leaf_states_rates_from_psi_stem(...)` -\>
      `leaf$set_leaf_states_rates_from_psi_leaf(...)`
    - `leaf$transpiration_to_psi_stem(...)` -\>
      `leaf$transpiration_to_psi_leaf(...)`
    - `leaf$find_psi_stem_from_psi_root(...)` -\>
      `leaf$find_psi_leaf_from_psi_root(...)`
    - `leaf$psi_stem_to_ci(...)` -\> `leaf$psi_leaf_to_ci(...)`
    - `leaf$hydraulic_cost_TF(...)` -\> `leaf$hydraulic_cost_TF24(...)`
    - `leaf$profit_psi_stem_TF(...)` -\>
      `leaf$profit_psi_leaf_TF24(...)`
    - `leaf$profit_psi_stem_Sperry(...)` -\>
      `leaf$profit_psi_leaf_ProfitMax(...)`
    - `leaf$lambda_` -\> `leaf$CF77_lambda_`
    - `leaf$psi_stem`, `leaf$opt_ci_`, `leaf$f_r`, `leaf$count` -\> no
      equivalent in phylloptim’s binding; keep `plant:::Leaf()`
    - `leaf$transpiration(psi_stem = )`,
      `leaf$transpiration_full_integration(psi_stem = )`,
      `leaf$stom_cond_CO2(psi_stem = )`,
      `leaf$assim_minus_stom_cond_CO2(psi_stem = )` -\> the same methods
      with `psi_leaf =`; positional calls are unaffected

- **`model_registry()` is
  [`plant_registry()`](https://traitecoevo.github.io/plant/reference/plant_registry.md),
  so it no longer masks phylloptim’s
  ([\#953](https://github.com/traitecoevo/plant/issues/953)).**
  phylloptim exports `model_registry()` for its own registry, and
  attaching both packages hid one of them. The object and its class
  (`plant_model_registry`) are unchanged. Migration:

  - `plant::model_registry(path)` -\> `plant::plant_registry(path)`

- **TF24’s results move, and its `scientific_version` goes from 18 to
  19.** Four changes were stored up in one batch
  ([\#923](https://github.com/traitecoevo/plant/issues/923)) and land
  together: fine roots spread down the profile by default
  ([\#924](https://github.com/traitecoevo/plant/issues/924)), a looser
  tolerance on the soil layers by default
  ([\#926](https://github.com/traitecoevo/plant/issues/926)), odelia’s
  coupling estimate for a substepped soil
  ([\#925](https://github.com/traitecoevo/plant/issues/925)) and TF24w’s
  bare column while crowns cover the ground
  ([\#931](https://github.com/traitecoevo/plant/issues/931)), each
  described below. Each moves output for identical inputs, so TF24f,
  TF24t and TF24w move with TF24 (to 19.3, 19.6 and 19.2) and every
  `logpile` cache of the four TF24 models is invalidated. FF16 and K93
  are bit-identical. On the default-baseline TF24 stand (5 years)
  offspring production falls from 2.22e-7 to 2.53e-8, almost all of it
  from the root profile (the soil’s tolerance moves it by 3e-5 of
  itself), since that stand’s rain is constant and it is not TF24w.
  Migration: rerun TF24-family results before comparing; the entries
  below say which runs each change moves.

- **TF24’s fine roots default to `root_depth_shape_eta = 1`, so root
  density is finite at the surface
  ([\#924](https://github.com/traitecoevo/plant/issues/924)).**
  Fine-root mass over depth follows `(1 - u^eta)^2`, whose density is
  unbounded at the surface for any `eta` below 1. At the old default of
  0.2 about two thirds of fine roots (rooted to 1.5 m) sat in the top 2
  cm, and at 1 about 3% do. A run on a thin surface layer was limited by
  that layer’s stability rather than by accuracy, and offspring did not
  converge as the soil was layered more finely
  ([\#905](https://github.com/traitecoevo/plant/issues/905)). On
  fieldtrial’s alpine ash set over 105 years, solver attempts fall from
  about 274,000 to 29,500 at `eta = 1`, and to 21,200 with odelia 0.12.9
  as well ([\#920](https://github.com/traitecoevo/plant/issues/920)).
  The stands change too. On the default-baseline stand the tallest
  cohort is 6% shorter at five years, which is the onset of
  reproduction, so offspring production falls ninefold; and stands under
  small storms or dry pulses reproduce much less than they did, because
  rain that wets only the surface reaches a smaller share of the roots.
  Migration:

  - to keep an earlier run’s root profile -\> set
    `s$pars$root_depth_shape_eta <- 0.2` on each TF24-family strategy
  - a run that leaves it at the default -\> rerun before comparing

- **Semantic: the soil layers’ tolerance is three times the other
  states’ by default
  ([\#926](https://github.com/traitecoevo/plant/issues/926)).**
  `Control()$ode_tol_scale_soil` is 3, not 1, so a TF24 run’s step
  control loosens on the soil, which takes fewer attempts and moves
  results at tolerance level. On fieldtrial’s three sets over 105 years
  at `eta = 1` it saves 13 to 23% of the attempts, and offspring moves
  by at most 0.96%
  ([\#920](https://github.com/traitecoevo/plant/issues/920)). On a
  20-year TF24 stand under seasonal rain attempts fall from 1,038 to 840
  and offspring moves by 0.26%; under constant rain, by 4e-6.
  [`control_accurate()`](https://traitecoevo.github.io/plant/reference/control_presets.md)
  sets the scale to 1, so it is as accurate as before. FF16 and K93 hold
  no soil and do not move. The stochastic runner, which holds the soil
  to the common tolerance, now warns only at a scale other than 1 or the
  default. The gradient ladder keeps 1, the scale its reference was
  captured at. Migration:

  - to keep an earlier run’s step control -\>
    `control(ode_tol_scale_soil = 1)`, or
    [`control_accurate()`](https://traitecoevo.github.io/plant/reference/control_presets.md)
  - a TF24 run that leaves it at the default -\> rerun before comparing

- **plant links odelia 0.12.10, and TF24 runs whose soil is substepped
  move at tolerance level
  ([\#925](https://github.com/traitecoevo/plant/issues/925)).** odelia
  0.12.9 weighs a substepped soil’s coupling error by 1/6 and controls
  the steps it sets at order 3 (traitecoevo/odelia#115), so a TF24 run
  whose soil is substepped, which is any run under time-varying rain,
  takes fewer attempts and its results move at the level of the ODE
  tolerance; it also refuses a step grown without bound
  (traitecoevo/odelia#114). Runs under constant rain never substep the
  soil and are bit-identical, as are FF16 and K93, so the default
  baseline does not move. On the default-baseline TF24 stand under
  seasonal rain, accepted steps fall from 286 to 257, rejected attempts
  from 129 to 52, and offspring production moves by 0.2%. The
  differenced gradient reference is re-captured on its `seasonal`
  regime, whose step grid moved. It lands in TF24’s v19 batch (above).
  odelia 0.12.10 adds a piecewise-linear driver (traitecoevo/odelia#117)
  and moves no existing number. Migration: install odelia 0.12.10; a
  TF24 run under time-varying rain -\> rerun before comparing.

- **C++ only: an environment’s drivers are read through
  `extrinsic_drivers()` and shared between its copies
  ([\#928](https://github.com/traitecoevo/plant/issues/928)).** The
  member was a copy of every driver’s interpolant, and an environment is
  copied with the patch at every step `record = "steps"` keeps: a
  105-year daily record is 16 MB of splines, nearly all of each recorded
  step, and a run peaked at several times its history while copying it.
  Every copy now reads one set, and the setters replace it rather than
  write through it, so a copy taken before a set keeps its drivers. On
  fieldtrial’s alpine ash stand over 105 years a step now holds 0.35 MB
  rather than 16.6, and the run’s peak resident memory falls from 10.6
  GB to 0.45 GB. Results are bit-identical. Migration, for C++ that
  reads an environment’s drivers:

  - `env.extrinsic_drivers.evaluate(...)` (or `.knots`, `.get_names`)
    -\> `env.extrinsic_drivers().evaluate(...)`
  - `env.extrinsic_drivers.set_constant(...)` or `.set_variable(...)`
    -\> `env.extrinsic_drivers_set_constant(...)` or
    `env.extrinsic_drivers_set_variable(...)`, which were already the
    only writers that kept a saved scenario’s recipe in step

- **A TF24w stand that thins back through cover 1 no longer stops, and
  its bare column follows the columns’ mean while crowns cover the
  ground ([\#931](https://github.com/traitecoevo/plant/issues/931)).**
  When the ground reopens, the land transfer relaxes the bare column
  toward the released land at `bare'/bare`, and it was switched on at a
  bare fraction of 1e-6. Crowns shedding leaves drop the cover by 2 to 6
  a year, so that rate started near 4.5e6 a year, beyond what Cash-Karp
  integrates stably even at the default minimum step of 1e-6 years. The
  gap the bare column carried was amplified, layer 1 reached 3.8e6, and
  the run stopped. That gap was 0.13: while the ground was covered the
  column owned no ground and evolved as rootless soil under its own rain
  and drainage. Two changes fix this. The floor below which the transfer
  and the mixing treat the bare ground as none is now 1e-5, so a step at
  the minimum stays stable until the cover falls by about 37 a year;
  this alone lets both failing stands finish. And below the floor the
  bare column now moves with the columns’ mean rate, scaled by its room
  to saturation (or to zero) against the mean’s so that it crosses
  neither, plus a relaxation at 10 a year toward the mean, so the gap at
  reopening is below 1e-2 rather than 0.13. That relaxation does not
  limit the step, and replacing the covered column’s own soil dynamics
  saves steps: a closed canopy under constant rain takes 295 steps where
  develop took 503. The bare column’s content counts for nothing while
  the ground is wholly covered, so the water budget is unchanged there,
  and it moves by at most 1e-5 of the replaced fluxes while the bare
  fraction is below the floor. It lands in TF24’s v19 batch (above).
  Migration:

  - a TF24w run whose cover reaches 1 -\> rerun before comparing; a run
    that never covers its ground is bit-identical

- **A harvest or climate extreme now adds introductions around it, and
  seed output after one moves
  ([\#913](https://github.com/traitecoevo/plant/issues/913)).** A
  removal kills part of a cohort standing at it and spares one born just
  after, so a cohort’s lifetime output jumps at that birth date, and the
  trapezium over birth dates spread the jump over the interval reaching
  back to the cohort before: seed that arrived there, most of it killed,
  was scored as if it had arrived after. A removal of almost everything
  also starts the stand again, and the first cohorts after it shade out
  those born a little later, which the schedule at that age was too
  coarse to resolve. The deterministic solver now introduces each
  species whose introductions span a removal 1e-6 years before it, at
  it, and then as the default schedule introduces it from a patch’s
  birth, for as long as that is finer than its own schedule there;
  refinement leaves the edge before a removal alone. On
  [\#913](https://github.com/traitecoevo/plant/issues/913)’s case (a
  0.999 harvest of stems below 2 m at 0.875 years) a vanishing-rain
  invader’s output falls from 0.295 to 0.00168, against 0.00169 on a
  schedule eight times as fine, and the resident’s rises from 5221 to
  5442 (5482 fine); each such removal costs about 80 introductions per
  species there. No `scientific_version` changes. Migration:

  - a run with a harvest or climate extreme -\> rerun before comparing;
    runs without either are bit-identical
  - code that compares a run’s `events`, or its parameters’
    `node_schedule_times`, with those requested -\> allow the added
    introductions; rerunning a run’s own parameters adds none
  - [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
    introduces the invaders around the residents’ removals wherever the
    residents were, so invaders built from the scenario’s parameters or
    from the run’s score alike

- **C++ only: `<plant/solvers/schedule_utils.h>` and
  `<plant/solvers/stochastic_utils.h>` are folded into the headers
  beside them
  ([\#915](https://github.com/traitecoevo/plant/issues/915)).** No
  function changes its name, signature or behaviour. Migration, for C++
  that includes either header:

  - `#include <plant/solvers/schedule_utils.h>` -\>
    `#include <plant/solvers/events.h>`, which includes `schedule.h`.
    [`node_schedule_times_default()`](https://traitecoevo.github.io/plant/reference/node_schedule_times_default.md),
    `schedule_default(p)` and `make_schedule(p)` are now in
    `schedule.h`, and `make_schedule(p, events)` is in `events.h`
  - `#include <plant/solvers/stochastic_utils.h>` -\>
    `#include <plant/solvers/stochastic_patch_runner.h>`, which now
    defines `make_empty_stochastic_schedule(p)`

- **TF24’s results move, and its `scientific_version` goes from 17 to
  18; FF16’s goes from 3 to 4.** These changes were stored up in two
  batches ([\#858](https://github.com/traitecoevo/plant/issues/858) for
  TF24, [\#847](https://github.com/traitecoevo/plant/issues/847) for
  FF16) and land together. Each moves output for identical inputs, so
  TF24f, TF24t and TF24w move with TF24 and every `logpile` cache of the
  four TF24 models, and of FF16, is invalidated. On the default-baseline
  TF24 stand (5 years, lma 0.0825) offspring production falls 25%,
  almost all of it from the stem’s head. The FF16, K93 and FF16 invader,
  harvest and resume cases are bit-identical. Migration:

  - **The stem’s gravitational head is on by default
    ([\#863](https://github.com/traitecoevo/plant/issues/863)):**
    `use_stem_gravity` defaults to 1. A tall plant now pays the lift to
    its mean leaf height, about 0.09 MPa at 10 m, and assimilates less;
    on a 5-year stand the tallest cohort is 0.9% shorter and its
    fecundity 27% lower. To repeat an earlier run -\> set
    `s$pars$use_stem_gravity <- 0`. A strategy saved with
    `use_stem_gravity = 0` keeps running without the head.
  - the other TF24 changes in the batch, which need no code change -\>
    rerun before comparing: soil layers held at or below saturation
    ([\#833](https://github.com/traitecoevo/plant/issues/833)),
    production’s smoothing scaled to each plant
    ([\#620](https://github.com/traitecoevo/plant/issues/620), below),
    equal soil layers’ depths as a running sum
    ([\#857](https://github.com/traitecoevo/plant/issues/857), below), a
    layer’s root conductance smooth through its own potential
    (phylloptim 0.41.0,
    [\#871](https://github.com/traitecoevo/plant/issues/871)), and an
    invader replay that no longer dies past a refused stage
    ([\#876](https://github.com/traitecoevo/plant/issues/876)).
  - with the energy balance on (phylloptim 0.42.0,
    [\#819](https://github.com/traitecoevo/plant/issues/819)): the
    leaf’s vapour-deficit floor at the dew point is a softplus rather
    than a hard `max`, and the boundary layer’s soft floor under its
    split of the CO2 path is five times wider. TF24f’s stand gradient on
    a stand whose leaves reach those floors no longer diverges (15
    relative at five years, now under 2e-6). Energy-balance results move
    by up to about 2e-7; nothing moves with the energy balance off -\>
    rerun energy-balance runs before comparing.
  - FF16’s heartwood keeps forming at zero production
    ([\#848](https://github.com/traitecoevo/plant/issues/848), below)
    -\> rerun FF16 results before comparing; a stand with no cohort at
    zero production is unchanged.
  - on the birth-date coordinate, every model reads an establishment
    factor within 1e-8 of zero as zero
    ([\#880](https://github.com/traitecoevo/plant/issues/880)) -\> no
    rerun needed unless a stand has cells where almost no seed
    establishes; the default baseline’s cases, K93’s included, do not
    move.

- **A stochastic patch’s area is set in
  [`control()`](https://traitecoevo.github.io/plant/reference/control_presets.md),
  100 m2 by default, and `Parameters$patch_area` is retired
  ([\#816](https://github.com/traitecoevo/plant/issues/816)).** The
  deterministic patch divided its competition and uptake by the area but
  not its births, which are per m2 like its state, so any area other
  than 1 mixed units; it warned when the area was not 1. The stochastic
  patch read the same field at a default of 1 m2, a stand of a few
  plants whose mean is far from the deterministic answer: for FF16’s
  default strategy at age 40, 50% below it at 5 m2, 14% at 80 and 3%
  at 320. Its area is now `control(stochastic_patch_area = )`, beside
  `stochastic_death_interval`. A default stochastic run now holds about
  a hundred times the plants it did, and takes longer than that: run
  time grows faster than the area. Migration:

  - `p$patch_area <- a` for a stochastic run -\>
    `control(stochastic_patch_area = a)`; a stochastic run refuses a `p`
    carrying `patch_area` at any value, 1 included, saying so, rather
    than run at the default; a deterministic run refuses any value other
    than 1
  - a `Parameters` saved with `patch_area = 1`, as every deterministic
    one was -\> loads and runs unchanged; the field is ignored
  - `Parameters(..., patch_area = )` -\> refused as an unknown field;
    drop it
  - a stochastic run that relied on the old default -\> set
    `control(stochastic_patch_area = 1)` to repeat it
  - `Patch$get_area` (deterministic) -\> gone;
    `StochasticPatch$get_area` stays

- **[`expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  on TF24 and its subclasses gains a `conduit_widening_base` column
  ([\#887](https://github.com/traitecoevo/plant/issues/887)).** It is
  `D_base / D_tip = (H / L_tip)^D_c`, the conduit widening the stem’s
  widening law implies at the ground, a diagnostic to set against
  measured vessel diameters; the model itself is unchanged and no result
  moves. Migration:

  - code comparing the column set of
    [`expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md),
    [`TF24_expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md),
    `TF24f/t/w_expand_state()` or `TF24_strategy_expand_allometry()`
    exactly -\> allow the new column, appended after `huber_value_base`

- **TF24’s `theta` is renamed `theta_tip`, and `theta_c` now profiles
  the stem’s structure as well as its water path
  ([\#881](https://github.com/traitecoevo/plant/issues/881)).**
  `theta_tip` is the Huber value of the stem’s terminal segment, and the
  stem’s Huber value rises from it towards the base as
  `(L/L_tip)^theta_c`. A non-zero `theta_c` is no longer refused. It now
  sets basal sapwood and bark area, stem diameter, heartwood formation,
  sapwood and bark mass (and so respiration, turnover, storage capacity
  and coarse roots), and the cost of new leaf area. `theta_c` defaults
  to 0, a uniform stem, where `theta_tip` is the whole-stem value and
  **no result moves**; `theta_c` also gains a stand-gradient column. The
  rename is deliberate: a measured whole-stem or basal Huber value must
  not be read as a tip value once `theta_c` is set, so the old name is
  refused rather than reinterpreted. Migration:

  - `s$pars$theta`, `trait_matrix(x, "theta")` on TF24 or a subclass -\>
    `s$pars$theta_tip`, `trait_matrix(x, "theta_tip")`. The old name is
    refused beside the new one, and as a trait. **A read is not
    refused:** `s$pars$theta` returns `NULL`, because R’s partial
    matching finds both `theta_tip` and `theta_c`, so search downstream
    code for reads of the old name. **Semantic:** with `theta_c != 0`
    the value is the tip’s, not the whole stem’s; a measured value says
    which it is before it is used. FF16’s `theta` is unchanged
  - a TF24 strategy or `pars` list saved before this change -\> read as
    before: its `theta` is taken as `theta_tip` when its `theta_c` is 0,
    which it always is. With any other `theta_c` it is refused
  - `TF24_strategy_expand_allometry()` (internal) and
    [`TF24_expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
    gain a `huber_value_base` column, the resting Huber value at the
    base of the flow path; `area_sapwood` and `area_bark` are the basal
    areas
  - C++: `TF24_Model::area_sapwood(A)` and `area_sapwood(A, psi)` -\>
    `area_sapwood(A, psi, height)`; `area_bark(A)` -\>
    `area_bark(A, height)`; `area_heartwood_dt(A, psi)` -\>
    `area_heartwood_dt(A, psi, height)`

- **TF24 and its subclasses gain a `maintenance_flux` auxiliary
  variable, so their `aux_size` grows by one
  ([\#620](https://github.com/traitecoevo/plant/issues/620)).** It is
  appended after `sapwood_marginal_return`: respiration plus turnover
  (kg yr^-1), the plant’s own carbon cost, over a share of which net
  production’s positive part is now smoothed. Every name lookup is
  unchanged. Migration, for code that indexes auxs by position or
  asserts their count:

  - `aux_size` `15` -\> `16`; with `collect_all_auxiliary`, `16` -\>
    `17`
  - `auxs[[16]]` (`area_sapwood`, `collect_all_auxiliary` only) -\>
    `auxs[[17]]`, or better `ind$aux("area_sapwood")`
  - no other slot moves; `ind$aux(<name>)` needs no change anywhere

- **[`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
  refuses a fitness window that weights an invader species’ first cohort
  born after the residents’ first, and refuses TF24w.** On the
  birth-date coordinate a cohort’s density carries establishment
  averaged over the intervals beside it, and a species’ first cohort has
  none before it, while the residents’ cohort born at that date does.
  Under rain pulses a copy of the resident scored that cohort 10-20%
  off, and the window’s ratio moved with it. TF24w’s private water is
  not in the field a replay reads, so a copy of a TF24w resident was 60%
  off on its first cohort. Migration:

  - invaders introduced from the window’s start,
    `p$node_schedule_times <- list(node_schedule_times_periodic(start, end, by, TRUE))`
    with `fitness_window(p, start, end)` -\> introduce them from at
    least one introduction earlier,
    e.g. `node_schedule_times_periodic(start - by, end, by, TRUE)`, or
    from the residents’ first
  - a resumed resident, with the window opening at or before the
    invaders’ first introduction after the resume -\> open the window
    after that introduction, or export the burn-in one introduction
    earlier
  - [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
    on TF24w -\> run the invaders beside the residents, as a second
    species at a low birth rate
  - `fitness_weighting = "none"` and the patch-age weighting are
    unchanged

- **`Node` and `Species` are read-only from R
  ([\#873](https://github.com/traitecoevo/plant/issues/873)).** They are
  bound so a patch’s contents can be read (`patch$species`, `$nodes`,
  `$new_node`), and an object read that way is a copy: a method that
  changed one changed the copy and left the patch as it was. Their
  mutating methods and setters are gone, along with `Species$node_at()`
  and `Species$compute_competition_effect_by_nodes_error()`, which
  duplicated `$nodes[[i]]` and a `Patch` method. Every getter stays, as
  do `compute_competition()` on both and `Node$growth_rate_gradient()`.
  Neither class was exported. Migration:

  - `sp$introduce_new_node()`, `sp$compute_rates(env, ...)`,
    `sp$clear()` on a standalone `Species` -\> build a `Patch` and use
    `patch$introduce_new_node(i, time)`, `patch$set_ode_state(y, time)`,
    `patch$reset()`; read `patch$species[[i]]` afterwards. On the
    birth-date coordinate each introduction needs its own time: the
    patch refuses two nodes of one species sharing one, where the
    no-argument call stamped every node with the same time
  - `node$compute_initial_conditions(env, pr_patch_survival, birth_rate)`
    -\> `patch$species[[i]]$new_node`, which a patch seeds in its own
    environment, at its own patch survival and the strategy’s birth
    rate. Seeding in an arbitrary environment, survival or birth rate
    has no equivalent; for the plant’s own rates in an environment, use
    `node$individual` (an `Individual`) and its `compute_rates(env)`
  - `node$compute_rates(env, ...)` -\> `node$ode_rates` on a node read
    from a patch, rated in the patch’s own field. Rating a node in
    another environment has no equivalent
  - `sp$heights <- h`, `sp$ode_state <- y`, `node$ode_state <- y` -\>
    write the patch’s state: `patch$set_ode_state(y, patch$time)`. On a
    species read from a patch these assignments never reached the patch;
    they now stop with “is read-only”
  - `sp$set_birth_state(times, density, survival)` -\> no equivalent for
    arbitrary values. A patch takes node birth times from an initial
    state, `p <- set_initial_state(p, state)` with `state$node_times`,
    and computes each node’s patch density and survival at birth from
    its own disturbance regime at those times; the `patch_density` and
    `pr_patch_survival` a state carries set only their lengths
  - `sp$node_at(i)` -\> `sp$nodes[[i]]`
  - `patch$species[[i]]$compute_competition_effect_by_nodes_error(patch$compute_competition(0))`
    -\>
    `patch$compute_competition_effect_error_by_node_for_species_i(i)`.
    For any other scale `scal`, including the former default of one,
    multiply that by `patch$compute_competition(0) / scal`: the error is
    divided by its scale

- **A single plant is grown in C++, and the `OdeRunner` and
  `IndividualRunner` R6 classes are gone
  ([\#869](https://github.com/traitecoevo/plant/issues/869)).**
  `run(individual, times = )` now lands on each requested time in turn.
  It used to shadow a free-stepping solver with a second one that
  re-integrated each step a time fell in, so its states move within the
  ODE tolerance, and it now agrees to the bit with
  `run(individual, sizes = )` at the times that run reports.
  `run(individual, sizes = )` is unchanged. Unsorted, `NA` or non-finite
  `times` are refused, as is a time before the environment’s own time
  (`env$time`): the run starts there, where the old loop integrated from
  zero whatever `env$time` was. Migration:

  - `OdeRunner(x)(IndividualRunner(x, e)(ind, env))`, stepped with
    `$step()` up to a time -\> `run(ind, times = t, env = env)`, with
    the plant there at `$individual[[1]]`; a plant can no longer be
    stepped one step at a time from R
  - `$advance_adaptive()`, `$advance_to_size()` or `$history_steps()` on
    a runner -\> `run(ind, times = )` or `run(ind, sizes = )`, whose
    `$trajectory` holds every step
  - `<Model>_oderunner_individual_internals(runner)` (internal) -\>
    `res$individual[[i]]$internals`
  - a run to times saved before this change -\> run it again before
    comparing; values move within the ODE tolerance

- **`TF24_Pars` gains `use_stem_gravity`, a gate for the stem’s
  gravitational head, off by default (on from TF24 v18; see the entry
  for v18 above).** With it on (any non-zero value), the leaf must hold
  its water `rho*g*H*eta_c` above the collar, the lift to the
  leaf-area-weighted mean leaf height, on top of the friction: a shut
  leaf on wet soil sits at `psi_soil + rho*g*(z + H*eta_c)`, the predawn
  gradient, where it sat at the collar. The head is a separate term
  rather than part of the resistance, because it is paid at zero flow;
  it uses phylloptim’s `gravity_head`, the constant the soil layers’
  heads already use. It enters as a raise of every soil layer’s
  potential before the leaf sees them
  (`TF24_Model::soil_potential_at_leaf_height`), so the vulnerability
  curves are read up to the head drier than the local potential, about
  0.09 MPa at 10 m. The `opt_root_psi` reading stays the real collar.
  Like `use_energy_balance` it is a gate with no gradient column; the
  head carries height’s rows, and a stand gradient with it on agrees
  with pinned-step differences. Off, nothing is formed and no number
  moves; TF24, TF24f, TF24t and TF24w’s scientific surface lists the new
  default, and no `scientific_version` changes. This is Phase 3 of the
  height-hydraulics epic
  ([\#615](https://github.com/traitecoevo/plant/issues/615)); turning it
  on by default moves every TF24 result and waits for the next TF24
  re-bless batch. Migration:

  - a TF24 strategy or `pars` list saved before this change -\> add
    `use_stem_gravity = 0`; without it, building an individual or
    running a stand from it fails with
    `Index out of bounds: [index='use_stem_gravity']`
  - code indexing `TF24_Model()$pars` by position -\> index it by name;
    the new field is last

- **A refined run whose events name its introductions, as a resumed
  run’s do, carries the refined schedule in its events, and a resumed
  run can be refined
  ([\#865](https://github.com/traitecoevo/plant/issues/865)).**
  `run(..., refine_schedule = TRUE)` wrote the refined schedule only to
  `p`, while a run takes its introductions from events that name any, so
  `run(res$scenario)` reran the old introductions with the refined run’s
  ODE times, silently (FF16 over 10 years at `schedule_eps = 5e-4`: 122
  nodes refined, 93 rerun; offspring production 1.6091e-11 -\>
  1.6044e-11). The result’s `scenario$events` now hold the refined
  introductions beside their actions, and a rerun matches to rounding:
  with events, a run steps to `p$ode_times` rather than replaying their
  step sizes. Refining a resumed run read past the end of its schedule
  and usually failed with “A species cannot be introduced twice at one
  time”; it now refines the introductions still to come, all but the
  interval before the first of them, which reaches back past the resume.
  A run’s `p$node_schedule_times` is now the introductions its events
  name, where they name any, rather than the `p` it was given.
  [`node_introductions()`](https://traitecoevo.github.io/plant/reference/events.md)
  gives no rows for a species introduced at no time, where it failed
  with “‘time’ must be length 1 or 1, not 0”, so a run resumed after a
  species’ last introduction runs. Migration:

  - `res$scenario$p$node_schedule_times` read as the schedule given, in
    a run whose events name introductions -\> read the `p` you passed;
    the result’s holds what was introduced
  - `run(res$scenario)` of such a refined result compared with one saved
    before this change -\> rerun; it now introduces the refined schedule

- **A schedule refinement that runs out of passes runs the schedule its
  last bisection made, so its result describes the schedule in its `p`
  ([\#861](https://github.com/traitecoevo/plant/issues/861)).** It used
  to stop after that bisection: the outputs came from the schedule
  before it, and `p` paired the new schedule with the old run’s ODE
  times, so `run(res$scenario)`, refining again and
  [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
  failed. **Numbers move** for such a refinement without
  `record = "states"`, to what the same refinement with
  `record = "states"` already reported (FF16 over 10 years at
  `schedule_eps = 1e-6`, `schedule_nsteps = 1`: offspring production
  1.6044e-11 -\> 1.6083e-11). A refinement that converges, which it
  usually does at the defaults, is unchanged, and so are the outputs of
  any run with `record = "states"`; an unconverged one’s `p` now carries
  the ODE times of that run rather than the one before. It costs one
  more run when refinement does not converge. `schedule_nsteps = 0` now
  runs the schedule it is given rather than nothing. Migration:

  - clearing `ode_times`, `ode_step_sizes`, `ode_soil_input_slopes` and
    `ode_soil_substep_ends` before running or refining such a `p` -\> no
    longer needed
  - an unconverged refinement’s outputs compared with ones saved before
    this change -\> refine again; the outputs now match the finer
    schedule

- **Equal soil layers’ depths are the running sum of their widths, as
  unequal layers’ are, and a TF24 environment’s recipe no longer carries
  `layer_depths`
  ([\#857](https://github.com/traitecoevo/plant/issues/857)).**
  `set_soil_number_of_depths(n)` built the bottom of layer `i` as
  `i * (depth / n)`, which differs from the running sum of the widths in
  the last bits for 86 of the 260 columns of 0.5 to 3 m in 1 to 10
  layers (layers 6 and 7 of 1.2 m in seven, for one). The depths feed
  the root distribution and the gravitational head, so the same column
  gave TF24 different numbers by which setter built it. Now both build
  them as the running sum, so the recipe sets every column from its
  widths and its `depth`. `depth` stays the total the caller stated.
  TF24 results on the default column (1.5 m in five) do not move; on
  equal-layer columns where the two constructions differ, the layer
  depths move in the last bit and results with them (offspring
  production by 2e-11 relative at 1.2 m in seven). No
  `scientific_version` changes here; the bump is batched in
  [\#858](https://github.com/traitecoevo/plant/issues/858). Migration:

  - `environment_recipe(env)$layer_depths` (or `sc$env$layer_depths`)
    -\> `Environment(sc$env)$get_soil_depths()`; a recipe saved with
    `layer_depths` is still accepted, and the field is ignored
  - a TF24 result on an equal-layer column other than the default,
    compared bit for bit with one from before -\> re-run it

- **The clamp counts, their site names and the diagnostics reset take
  the model’s name, as the operating-point readers do, and the four
  `_tf24` readers are gone.** `census_clamp_counts_tf24()`,
  `census_clamp_counts_differentiated_tf24()` and
  `census_clear_diagnostics_tf24()` read and reset TF24’s runs alone,
  while FF16 and TF24f report the same sites.
  `census_clamp_counts(x, model, differentiated = FALSE)` returns the
  species-by-site matrix with the sites as its column names,
  `census_clamp_names()` the sites in that order, and
  `census_clear_diagnostics(x, model)` resets every tally the run
  reports, for FF16 (its clamps and the environment’s) as well as TF24
  and TF24f. No number moves. Migration (internal, reached as
  `plant:::`):

  - `census_clamp_counts_tf24(scm)` returned a list with one unnamed
    vector per species; `census_clamp_counts(scm, "TF24")` returns a
    species-by-site matrix with the sites as column names, so a species’
    row `[[i]]` -\> `[i, ]`; `"TF24f"` or `"FF16"` for their runs
  - `census_clamp_counts_differentiated_tf24(scm)[[1]]` -\>
    `census_clamp_counts(scm, "TF24", differentiated = TRUE)[1, ]`
  - `census_clamp_names_tf24()` -\> `census_clamp_names()`
  - `census_clear_diagnostics_tf24(scm)` -\>
    `census_clear_diagnostics(scm, "TF24")`

- **A scenario keeps its environment as a recipe, so a saved scenario or
  result runs after [`readRDS()`](https://rdrr.io/r/base/readRDS.html)
  ([\#824](https://github.com/traitecoevo/plant/issues/824)).**
  [`scenario()`](https://traitecoevo.github.io/plant/reference/scenario.md)
  stores plain values for everything a run reads from the environment
  (for TF24, the soil column, its parameters, the starting soil water
  and the drivers), and each run builds the environment from them. A
  result read back runs again from its scenario:
  `run(res, until = res$time)` rebuilds it where it stood, taking the
  same steps, and `run(res)` carries it on to the end. **Semantic
  change:** a scenario is now a value, so a change made to an
  environment after
  [`scenario()`](https://traitecoevo.github.io/plant/reference/scenario.md)
  was given it no longer reaches the scenario. Migration:

  - `sc$env` / `res$scenario$env` is a `plant_environment_recipe`, not
    an `Environment`; a method call on it,
    `res$scenario$env$get_soil_depths()` -\>
    `Environment(res$scenario$env)$get_soil_depths()`. Reading a TF24
    field (`$soil_moist_sat`, `$K_sat`, `$depth`, …) works on the recipe
    unchanged
  - `sc <- scenario(p, env); env$...<- / env$set_...()`, relying on the
    change reaching `sc` -\> configure `env` before
    [`scenario()`](https://traitecoevo.github.io/plant/reference/scenario.md),
    or call
    [`scenario()`](https://traitecoevo.github.io/plant/reference/scenario.md)
    again
  - a result read back, on which
    [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
    [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
    or a gradient refused “run its scenario again” -\>
    `res <- run(res, until = res$time)` first; an invaders’ result is
    rebuilt by running its resident again and then
    [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)

- **FF16’s heartwood keeps forming at zero or negative net production;
  only height growth and fecundity are cut there.** At
  `net_mass_production_dt <= 0` FF16 set the height, fecundity and
  heartwood rates to zero. Height and fecundity reach zero there anyway,
  so for them the cutoff is a kink; the heartwood rates (`k_s` times the
  sapwood area and mass) jumped to zero, so a suppressed cohort crossing
  the cutoff moved the run by a step its stand gradient did not carry.
  The heartwood rates now run whatever the sign of production, as TF24’s
  do: heartwood formation converts sapwood rather than adding growth.
  FF16 holds live mass at zero or negative production, so the converted
  sapwood is replaced at no cost, and a suppressed cohort’s above-ground
  mass and stem area keep rising while its production is negative (a 5 m
  plant at 2% of full light gains 0.088 kg of heartwood a year). The
  `area_sapwood` auxiliary is likewise reported there, where it was left
  unset. The cutoff is still counted as `production_cutoff`, now for a
  kink. Results move only where a cohort runs at zero or negative
  production, which is suppressed cohorts under a closed canopy: the
  shipped default stand at a birth rate of 1 (`k_I = 0.5`, 105 years)
  never reaches the cutoff, so the default-baseline cases are
  bit-identical, as are five-year stands at `k_I` 0.5 and 1. At a birth
  rate of 12 to 20 over the default lifetime the cutoff binds and
  offspring production moves by 1e-6 to 6e-6, with the stepper taking 5
  to 8% fewer steps (258 -\> 238 on the one-species offspring-arrival
  stand, 250 -\> 236 on the two-species one). On five-year stands at
  `k_I = 2` `mass_above_ground` moves by 1.2e-4 and `area_stem` by
  2.3e-4 (`leaf_area` and offspring production by under 1e-9); at
  `k_I = 4` by 2.0e-4 and 3.1e-4; over ten years at `k_I` 4 and 40 by
  1e-5 to 2e-5, with offspring production by 4e-6 to 5e-6. The stand
  gradient at `k_I = 4` now agrees with a pinned-step difference of
  `a_p1` at a relative step of 1e-4 to 3e-7 (`mass_above_ground`) and
  1e-6 (`area_stem`), where it missed by 5% and 19%.
  `scientific_version`: FF16 3 -\> 4. Migration:

  - an FF16 result pinned or cached under `FF16@v3` -\> re-run; one with
    no cohort at zero or negative production reproduces to the bit
  - a `production_cutoff` count read as evidence of a jump in the run
    -\> it now marks a kink; a gradient taken where it binds is the
    run’s one-sided derivative, not an estimate across a step

- **[`gradient_control()`](https://traitecoevo.github.io/plant/reference/gradient_control.md)
  lists `offspring_height_tol`, so a stand gradient records six
  `Control` entries where it recorded five.** The tolerance of a
  newborn’s height moves every census model’s trajectory, and gradients
  taken at different values were compared as if they were of one
  function. The list stays one for every model, and its documentation
  now says what is in it and why. No number moves. Migration:

  - a gradient saved before this change, passed to
    [`stand_gradient_compare()`](https://traitecoevo.github.io/plant/reference/stand_gradient_compare.md)
    with one taken after -\> refused as “different Control entries”;
    take both again, or add `offspring_height_tol` (the run’s `Control`
    value) to the saved one’s `control`
  - code indexing
    [`gradient_control()`](https://traitecoevo.github.io/plant/reference/gradient_control.md)
    by position -\> index it by name; the new entry is last

- **TF24’s rooting depth saturates smoothly at `rooting_depth_max`, and
  a leaf in deep shade is solved at the light it stands in; three clamp
  sites are gone.** The rooting depth was
  `min(height, rooting_depth_max)`, whose slope in height jumps from 1
  to 0 at the cap. It is now the smooth minimum
  `x_max - w * softplus((x_max - h) / w)` with `w = 0.05 * x_max`
  (`TF24_Model::rooting_depth_at`): it departs from the min only within
  a few `w` of the cap (by `w ln 2`, 5 cm at the default 1.5 m, at the
  cap itself), and its slope falls smoothly from 1 to 0. Canopy openness
  was floored at 1e-4 before it reached the leaf, at each crown point of
  the mean-light integral and at the light handed to the leaf (so on
  every shading model). The leaf answers at zero light, with finite
  outputs and no carboxylation (with the energy balance off its stomata
  shut; with it on, in wet soil, they stay slightly open), so the floor
  is removed and a shaded leaf is solved at its own light. With no kink
  and no floor, the clamp counters `rooting_depth`, `light_floor` and
  `light_floor_crown` count nothing and are removed. Every TF24 result
  moves: offspring production by 8e-5 relative on the default baseline
  stand, and by 4e-5 to 2.4e-4 on the gradient ladder’s wet, drought and
  darkest stands. Their stand-gradient columns (those above 1e-3 of
  their row’s largest) move by under 6e-4 on the default, wet and
  darkest stands. On the drought stand some move by up to 20%
  (`omega`’s), but that column is dominated there by the step grid
  rather than the model: between ODE tolerances 1e-8 and 1e-9 it moves
  as far on either version, and the difference between versions changes
  sign with the tolerance. The whole-run reference regimes moved by a
  median of 5e-5 (wet) to 6% (the darkest, where the floor bound most).
  `scientific_version`: TF24 16 -\> 17, so TF24f 17.3, TF24t 17.6 and
  TF24w 17.2. Migration:

  - a TF24 result pinned or cached under `TF24@v16` (or `TF24f@v16.3`,
    `TF24t@v16.6`, `TF24w@v16.2`) -\> re-run
  - `census_clamp_names_tf24()` and the clamp counts no longer have
    `"rooting_depth"`, `"light_floor"` or `"light_floor_crown"`; code
    indexing the counts by position -\> index them by name
  - `rooting_depth_max <= 0` (or `NaN`) -\> refused when the strategy is
    prepared; it was never meaningful

- **A TF24 or TF24f stand gradient has columns for the coarse-root
  pool’s `a_cr1`, `r_cr` and `k_cr`, as FF16’s has.** TF24 refused all
  three, because at the default `a_cr1 = 0` the pool is empty and `r_cr`
  and `k_cr` multiply its mass; FF16 offered them. Both models now offer
  them, and
  [`?stand_gradient`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)
  says that at `a_cr1 = 0` the columns of `r_cr` and `k_cr` are exact
  zeros by construction; `a_cr1`’s is live there. Each column agrees
  with pinned-step differences to 2e-7, with the pool on and off. No
  number moves. Migration:

  - a TF24 or TF24f gradient indexed by position -\> index it by name;
    `a_cr1` sits after `a_r1`, `r_cr` after `r_r` and `k_cr` after
    `k_r`, so every column after `a_r1` moves
  - `stand_gradient(x, traits = "1.a_cr1")` (or `r_cr`, `k_cr`) on TF24,
    which was refused by name -\> it answers

- **TF24f reports its leaf solves’ operating points and its curvature
  margin, which were TF24’s alone; the readers take the model’s name.**
  TF24f’s solves were not tallied, so a run could not say how often a
  leaf was shut or a collar tracked. Each solve is now tallied by the
  kind the leaf was left in: a newborn’s optimum as TF24’s is, a tracked
  collar as `prescribed`, a leaf with no feasible interval as
  `hydraulic-shutdown`. FF16 solves no leaf and is refused by name. No
  number moves. Migration (internal, reached as `plant:::`):

  - `census_operating_point_counts_tf24(scm)` -\>
    `census_operating_point_counts(scm, "TF24")`, or `"TF24f"`
  - `census_operating_point_names_tf24()` -\>
    `census_operating_point_names()`
  - `census_curvature_margin_tf24(scm)` -\>
    `census_curvature_margin(scm, "TF24")`, or `"TF24f"`

- **The clamp counts carry three more sites, and FF16’s and TF24f’s runs
  report them too.** Three places that replace a value by a bound were
  not counted, so a row they zeroed read the same as a true zero: the
  light field’s own floor at zero (`light_field_floor`, every model),
  FF16’s growth cutoff at zero net production (`production_cutoff`) and
  TF24f’s hold of a newborn’s position to its interval
  (`seed_position`). FF16’s cutoff binds where cohorts are suppressed
  (at `k_I = 4`, not at the default); the other two fired on no stand
  measured. An internal reader,
  `plant:::census_clamp_counts(x, model, differentiated = FALSE)`,
  returns the counts for FF16, TF24 and TF24f as a species-by-site
  matrix; like the `_tf24` readers it is not exported. No number moves.
  Migration:

  - a row of `census_clamp_counts_tf24()` or
    `census_clamp_counts_differentiated_tf24()` indexed by position -\>
    index it by `census_clamp_names_tf24()`; the leaf’s sites move three
    places

- **A stand gradient of a TF24 or TF24f run with sapwood acclimation on
  (`a_sw > 0`) is refused with an error, where it returned every metric
  as not-a-number with a refusal.** No gradient exists for such a
  strategy whatever its trajectory, so it is refused before the run is
  recorded, as deep-crown shading is, and neither re-runs a run that
  kept no states only to refuse it. The message names the entry point
  and the species. No number moves. Migration:

  - [`stand_gradient()`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)
    on an `a_sw > 0` run, read through
    [`stand_gradient_refused()`](https://traitecoevo.github.io/plant/reference/stand_gradient_refused.md)
    -\> expect an error;
    [`stand_census_state_adjoint()`](https://traitecoevo.github.io/plant/reference/stand_census_state_adjoint.md)
    still answers on such a run

- **TF24 at `a_st1 = 0` is the model without storage.** Zero storage
  capacity used to leave relative reserves at 0, so growth ran at about
  27% of production (the reserve gate’s value at r = 0) and
  growth-dependent mortality sat at its maximum `a_dG1`, whatever the
  plant’s carbon balance. Now production’s positive part goes straight
  to growth and reproduction, the storage state stays at zero, and
  mortality is `d_I + a_dG1 exp(-a_dG2 P / A)`, production per leaf area
  as in FF16 and in TF24 before the pool. That form is unbounded under a
  deep deficit, which is why the pool exists, so a drought run at
  `a_st1 = 0` can fail as it did then. `a_st2` and `a_st3` are inert
  there. A stand gradient there is the model without storage’s; its
  `a_st1` column reads zero, which is not a derivative, since the switch
  has none. A negative or NaN `a_st1` is refused when the strategy is
  prepared. Results at `a_st1 > 0`, the default included, do not move.
  On the C++ side `TF24_Model::mortality_storage_dependent_dt()` is
  renamed `mortality_growth_dependent_dt()`, since it now also takes
  production per leaf area. No `scientific_version` changes.
  ([\#510](https://github.com/traitecoevo/plant/issues/510)). Migration:

  - a TF24 result run at `a_st1 = 0` -\> re-run; it is cached under the
    same `TF24@v16` id, so nothing invalidates it for you
  - C++ calling `mortality_storage_dependent_dt(r)` -\>
    `mortality_growth_dependent_dt(r)`
  - `a_st1`’s column of a
    [`stand_gradient()`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)
    at `a_st1 = 0` -\> ignore it; a small positive `a_st1` is the
    storage model, not this one

- **`run(individual, sizes = )` reports each size at the instant it was
  reached, and stops at `time_max`.** It runs once, landing on each size
  in turn, where it re-ran a root-find per size and returned the last
  trial’s state, which need not be the plant at the returned time. Times
  move by up to about 1e-4 and heights now miss their size by at most
  about 1e-5 m. The trajectory includes the step landed on each size,
  and ends at `time_max` rather than the first step past it. A size
  equal to the starting value is reached at time 0. Migration:

  - `expect_warning(..., "Time exceeded time_max")` -\>
    `"Time reached time_max"`
  - a `time_max` of `NA`, `NaN` or below zero, or a non-finite size, is
    now refused -\> give a non-negative `time_max` (`Inf` for no limit)
    and finite sizes
  - code counting the rows of a run to sizes that starts at its first
    size -\> that size is now a row, at time 0

- **A TF24f stand gradient has a column for `k_acclim`.** TF24f’s
  acclimation gain reaches the collar position’s rate, and its column
  (`"<species>.k_acclim"`, before the birth rate) is refereed against
  pinned-step differences; before, the gain was active with neither a
  column nor a reason. Migration:

  - a TF24f gradient indexed by position -\> index it by name; the birth
    rate’s column moves one place, behind `k_acclim`’s

- **The stochastic solver draws deaths every 0.01 yr by default, where
  it drew them every 0.05.** Survival is exact at any interval, but a
  plant that has died goes on shading the living until the next draw. In
  an FF16 stand closing its canopy, on 320 m² with the same seeds at
  each interval, 0.05 left 1.4% fewer plants than 0.01 at 10 years, 0.1
  left 4.1% and 0.2 left 9.1%: in proportion to the interval, so 0.05
  falls about 2% short of continuous checks and 0.01 about 0.5%. Before
  the canopy closes (5 years) the interval makes no difference, and by
  20 years 0.05 is 0.4% short of 0.01. A stochastic FF16 run takes 20 to
  30% longer. Deterministic runs do not move, and no
  `scientific_version` changes. Migration:

  - a seeded stochastic result recorded before this change -\> re-run,
    or pass `control(stochastic_death_interval = 0.05)` to reproduce it
  - to trade accuracy for speed, set `stochastic_death_interval` in the
    run’s `control`

- **TF24f tracks its collar’s position between the wet and dry ends of
  the leaf’s feasible bracket, where it tracked the collar potential;
  the state `opt_root_psi_state` is now `collar_position`.** A collar
  potential is feasible only between a wet end, where no water flows,
  and a dry end, where the stem carries all it can, and both ends move
  with the soil. A state held in MPa could be left outside them, and no
  rule for it there was sound. Left to drift (16.1), it ran to 101 MPa
  under drought and held the leaf at the dry end after rain. Clamped and
  relaxed to the bracket (16.2), it read its rate a millionth of the
  bracket inside the dry end, where the marginal profit goes like the
  log of the distance to the end, and at the wet end it read the no-flow
  marginal, an exact zero beside a finite value. So offspring production
  jumped as a trait moved: on a stand under seasonal rain its response
  to `lma` went from -1,566 to -301,097 between relative steps of 1e-7
  and 1e-6, and no derivative there could be checked. The state is now
  z, the logit of the collar’s relative position u in the bracket, with
  both ends solved to collar precision: the collar is `a + (b - a) u`,
  and `dz/dt = k_acclim [(b - a) dP/dpsi - 2 mu sinh z]`. That is
  gradient ascent on profit in u with a mobility that vanishes at either
  end, `du/dt = k_acclim u (1 - u) dP/du`, plus a log barrier
  `mu ln(u (1 - u))`, with mu = 1e-5 of `TF24_cost_scale`
  (`TF24f_Model::barrier_fraction`). Every z is a feasible collar, so
  nothing is clamped; the collar moves with the ends as the soil dries;
  and where profit still rises at an end the state settles about 1e-4
  MPa inside it. A newborn is seated at TF24’s optimum, as its position
  in the bracket, at least 1e-4 of the bracket from either end
  (`seed_margin`). `TF24f_Model::bound_relaxation_rate` is gone. The
  barrier is a fraction of `TF24_cost_scale`, so TF24f now refuses a
  cost scale that is not positive. With flexible allometry on
  (`a_pl0 > 0`), a newborn’s marginal leaf return is also taken at its
  own optimum, where it was taken at another cohort’s tracked state.
  Every TF24f result moves, and no other model’s does. Offspring
  production, 16.2 -\> 16.3, with TF24’s at an ODE tolerance of 1e-6
  beside it: on the 5-year test stand 428.8 -\> 320.4 at `k_acclim = 1`
  and 332.5 -\> 330.7 at 100 (TF24: 330.8); under dry pulses over 10
  years 10.82 -\> 26.28 at 1 and 27.55 -\> 27.25 at 100 (TF24: 27.34);
  under seasonal rain 1492.3 -\> 1344.0 at 1 and 1455.4 -\> 1449.3 at
  100 (TF24: 1454.2). Under dry pulses a run takes 394 steps where it
  took 935 at `k_acclim = 1`, and 2,382 where it took 6,674 at 100.
  `k_acclim` keeps its default of 1 but changes units, to yr⁻¹ per µmol
  m⁻² s⁻¹. `scientific_version`: TF24f 16.2 -\> 16.3. Migration:

  - `"opt_root_psi_state"` (a state name, in `ode_names`, `set_state()`,
    a tidied run’s columns) -\> `"collar_position"`. ⚠️ It is a
    dimensionless logit, not a potential: 0 is the middle of the
    bracket, and a state near 9 is a leaf held at its dry end. The
    collar potential in MPa is still the aux `opt_root_psi`
  - `ind$set_state("opt_root_psi_state", psi)`, seating a potential by
    hand -\> drop it: a fresh individual holds 0, a feasible collar in
    any soil
  - a `k_acclim` chosen on 16.1 or 16.2 -\> choose it again: the same
    number tracks differently, and its units changed
  - a TF24f result pinned or cached under `TF24f@v16.1` or `TF24f@v16.2`
    -\> re-run
  - C++ reading `TF24f_Model::bound_relaxation_rate` (removed) -\> no
    equivalent; the barrier’s weight is `TF24f_Model::barrier_fraction`

- **plant’s figures move to
  [plantpress](https://github.com/traitecoevo/plantpress):
  `plot_size_distribution()`, `TF24_plot_diagnostics()` and
  `FF16_generate_stand_report()` are removed, with the report template
  `inst/reports/`.** plant runs a stand; drawing it is plantpress’s job,
  which reads a run’s tidied output and labels each model’s own size and
  units. The Suggests only these used go too: `ggplot2`, `ggridges`,
  `patchwork`, `kableExtra`, `knitr` and `rmarkdown`. No number moves.
  ([\#809](https://github.com/traitecoevo/plant/issues/809)). Migration
  (install with
  `remotes::install_github("traitecoevo/plantpress", upgrade = "never")`;
  plantpress pins a plant commit, and without `upgrade = "never"`
  installs it over the plant you have):

  - `plot_size_distribution(res$species)` -\>
    `plantpress::plot_size_distribution(res$species)`, the same name and
    argument; it also takes the run itself,
    `plot_size_distribution(res)`, which labels K93’s axis in stem
    diameter
  - `TF24_plot_diagnostics(results, x, y)` -\>
    `plantpress::plot_water(results)`, which reads rainfall from the
    run’s own fluxes, so the driver’s `x` and `y` are not passed; its
    size-distribution panel is `plantpress::plot_size_distribution()`,
    and its patch-leaf-area panel is closest to
    `plantpress::plot_stand_totals()`’s leaf area index, drawn per
    species rather than for the patch
  - `FF16_generate_stand_report(results, output_file)` -\> no report
    yet; `plantpress::stand_figures(results)` returns each figure that
    applies to the run, and a report built from them is planned in
    plantpress

- **A newborn’s height is found by TOMS748 to a root tolerance of 1e-12,
  where it was bisected to 1e-8; the setting is
  `Control$offspring_height_tol`, where it was
  `offspring_production_tol`, and `offspring_production_iterations` is
  gone.** It never governed offspring production: it is the tolerance of
  the root-finds for a newborn’s height and the light compensation
  point, and the old name hid that
  ([\#653](https://github.com/traitecoevo/plant/issues/653)). The
  seed-height root-find’s error moves in steps as a trait moves, and
  fitness magnifies it: on
  [\#653](https://github.com/traitecoevo/plant/issues/653)’s FF16 stand,
  a 3.9 cm seedling, log R0 moved by 6,400 per metre of seed-height
  error (an elasticity of about 250), so errors of up to 4e-9 m moved it
  by up to 4e-5. So a difference of fitness at a relative step of 1e-4
  jumped by about 0.2, often enough to put false sign changes into a
  selection gradient
  ([\#653](https://github.com/traitecoevo/plant/issues/653)). At 1e-12
  the jumps go; TOMS748, which phylloptim uses for its smooth residuals,
  leaves such a difference 17 times smoother than bisection did, at no
  measurable cost. The iteration cap could never refuse, because Boost
  reports the iterations it used, which never exceed it
  ([\#799](https://github.com/traitecoevo/plant/issues/799)); odelia’s
  TOMS748 (`odelia::root::toms748`) keeps a cap of its own and refuses a
  search whose bracket misses the tolerance. Results move by at most
  7e-9 relative in offspring production (K93 not at all), runs take no
  measurable longer, and no `scientific_version` changes. Migration:

  - `control(offspring_production_tol = x)` -\>
    `control(offspring_height_tol = x)`; the old name is refused as an
    unknown field
  - ⚠️ `ctrl$offspring_production_tol <- x` -\>
    `ctrl$offspring_height_tol <- x`. Assigning the old name to a
    `Control` is NOT refused: it adds a list element the solver never
    reads, so the run takes the default silently, and reading it back
    returns what was assigned
  - `control(offspring_production_iterations = n)` -\> drop it; it is
    refused as an unknown field, and
    `ctrl$offspring_production_iterations <- n` is ignored silently
  - a result pinned or cached before this change differs in about the
    eighth figure -\> re-run; the old numbers cannot be reproduced,
    since the method changed
  - code that set the tolerance to 1e-12 to referee a gradient can drop
    it

- **`TF24_K_s_from_whole_stem()` is removed.** It converted a whole-stem
  conductivity to the terminal-segment `K_s` that gives the same
  resistance at `TF24_H_ANCHOR`. Its one use was to derive TF24’s
  default `K_s`, which `TF24_Pars` holds as a literal, and a test checks
  that literal against the stem path integral directly; nothing in the
  plant family called it. No number moves. Migration:

  - `TF24_K_s_from_whole_stem(1)` -\> `TF24_Model()$pars$K_s`, the
    default it derived (0.3357738)
  - `TF24_K_s_from_whole_stem(K_s, ...)` for another value (removed) -\>
    no equivalent; recover it from git history before its removal

- **A run’s tidied output carries what a plotting package needs, so it
  need not re-derive it.** For plantpress (traitecoevo/standViz#9),
  which takes over plant’s figures.
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) of a run
  adds `$control`, the run’s `Control`: the strategies in `$p` carry an
  empty `shading_model`, so without it a tidied run could not say how
  its crowns cast shade. K93’s environment record held the time where it
  should hold the competition field (`K93_Environment::r_get_state()`);
  it now holds the field, as FF16’s does. TF24’s records add `soil_psi`,
  each layer’s water potential from its own retention curve, floor and
  cap, which it records without counting a clamp.
  [`K93_expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  returned its input; it adds `diameter_stem` (m) and `area_stem` (m²),
  K93’s size state and basal area in FF16’s and TF24’s units. New:
  `canopy_profile(strategy, u, control)`, a strategy’s crown (`Q`, `q`
  and `eta_c`) read through its `CanopyShape` and shading model;
  `model_size(x)`, what each model’s size state and competitive size
  are, with units, from new fields in the model registry. No run’s
  numbers move.
  [`expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  also paired each species with the wrong strategy from the tenth
  species on, because it split the species rows on a character column,
  so “10” came before “2”; it now pairs them by number. Migration:

  - `names(tidy(res))` -\> gains `"control"` last, for a deterministic
    and a stochastic run
  - `tidy(res)$env$light_availability` for K93 (one column of times) -\>
    the competition field by size, with `height`, `light_availability`
    and `slope` columns, as for FF16
  - `tidy(res)$env` for the TF24 family -\> gains `soil_psi`, in the
    layout of `soil_moist`
  - `expand_state(res)$species` for K93 -\> gains `area_stem` and
    `diameter_stem`
  - `expand_state(res)$species` for a run of ten or more species -\>
    re-compute: before this change the derived columns of species 2
    onwards could come from another species’ strategy (with eleven
    species, species 10 read species 2’s and species 2 read species 4’s)
  - `inst/model-registry.yml`: a model that extends none must state
    `size`, `size_units`, `competitive_size` and
    `competitive_size_units`; `model_registry()$models` gains those
    columns
  - `1.78e-3 * (soil_moist / 0.428)^-6.57`, the default retention curve,
    which `TF24_plot_diagnostics()` used for its soil-potential panel
    -\> `tidy(res)$env$soil_psi`, right for any retention parameters and
    with plant’s floor and cap; the panel now plots it

- **The deterministic solver `SCM` is `DeterministicPatchRunner`, and
  the functions that took one name their argument `x`.** “SCM” was an
  acronym nothing in the package expanded. The new name pairs with
  `StochasticPatchRunner`, with which it shares the base `PatchRunner`,
  and with `run(method = "deterministic")`. A run’s `$solver` is the
  same object under the new class. No number moves
  ([\#684](https://github.com/traitecoevo/plant/issues/684)). Migration:

  - `stand_gradient(scm = res)` -\> `stand_gradient(res)` or
    `stand_gradient(x = res)`; likewise
    [`stand_census()`](https://traitecoevo.github.io/plant/reference/stand_census.md),
    [`stand_census_state_adjoint()`](https://traitecoevo.github.io/plant/reference/stand_census_state_adjoint.md),
    [`stand_fitness()`](https://traitecoevo.github.io/plant/reference/stand_census.md),
    [`gradient_control()`](https://traitecoevo.github.io/plant/reference/gradient_control.md),
    [`export_patch_state()`](https://traitecoevo.github.io/plant/reference/export_patch_state.md),
    [`tidy_snapshots()`](https://traitecoevo.github.io/plant/reference/tidy_snapshots.md),
    [`run_until_converged()`](https://traitecoevo.github.io/plant/reference/run_until_converged.md)
    and
    [`fixed_point_fitness()`](https://traitecoevo.github.io/plant/reference/fixed_point_fitness.md)
  - `inherits(res$solver, "SCM")` -\>
    `inherits(res$solver, "DeterministicPatchRunner")`; the full class
    is `DeterministicPatchRunner<FF16,FF16_Env>` where it was
    `SCM<FF16,FF16_Env>`
  - `plant:::SCM("FF16", "FF16_Env")(p, env, events, control)` -\>
    `run(p, env = env, events = events, control = control, until = 0)$solver`,
    or `plant:::DeterministicPatchRunner(...)` with the same arguments
  - [`run_plant_benchmarks()`](https://traitecoevo.github.io/plant/reference/run_plant_benchmarks.md)’s
    `scm` expression -\> `run`
  - C++: `plant::SCM<T,E>` -\> `plant::DeterministicPatchRunner<T,E>`;
    `<plant/scm.h>` -\> `<plant/deterministic_patch_runner.h>`;
    `<plant/scm_utils.h>` -\> `<plant/schedule_utils.h>`

- **The stochastic solver draws its arrivals in C++, from the model’s
  own birth-rate curve.** They were drawn in R, at a rate averaged over
  0.1 yr bins of
  [`splinefun()`](https://rdrr.io/r/stats/splinefun.html)‘s fmm spline
  through a varying birth rate. Now
  `StochasticPatchRunner$draw_arrivals()` draws each species’ arrivals
  as a Poisson process in continuous time at the rate the deterministic
  solver’s inflow reads (`birth_rate_at()`), exactly, by thinning:
  candidates at each piece’s largest rate between the rate’s knots, by
  exponential gaps, each kept with probability rate / that.
  `run(method = "stochastic")` calls it. Each arrival is still one
  individual, establishing by its own draw. The seeded stochastic
  results move (re-blessed: 101 arrivals; FF16 84 established and 1
  alive at the end, TF24 53 and 1, K93 101 and 3); deterministic runs do
  not, and no `scientific_version` changes
  ([\#601](https://github.com/traitecoevo/plant/issues/601)). Migration:

  - a seeded stochastic result recorded before this change -\> re-run;
    the draws differ
  - `obj$schedule <- stochastic_schedule(p)` (internal) -\>
    `obj$draw_arrivals()`; `stochastic_schedule()` and
    `stochastic_arrival_times()` are removed
  - `events(node_introductions(q), ...)` in a stochastic run -\>
    accepted; as in the deterministic solver, named introductions
    replace the drawn arrivals, one arrival per time, and none are drawn
  - `patch_area` that is not positive and finite, or more than 1e7
    arrivals from one draw -\> refused when drawing

- **The stochastic solver takes a run’s harvests, resource pulses and
  climate extremes.** `run(p, method = "stochastic", events = )` applies
  them by drawing per individual: a harvest removes each living
  individual in its size band with probability `fraction`, and a climate
  extreme each in its target with probability 1 - survival, the
  deterministic solver’s survival for the same dose. A pulse acts on the
  environment as it does there. Each matches the deterministic event in
  expectation. A harvest may take `fraction = 1` here, which removes
  everyone, and an event before the first arrival is applied on the way
  to it. The result’s `event_log` reports what each did; for a removal
  that is the fraction, the individuals drawn for and the individuals
  removed per unit area. Only the fraction compares with a deterministic
  log, whose third entry is a sum of cohort point densities
  ([\#601](https://github.com/traitecoevo/plant/issues/601)). Migration:

  - `run(p, method = "stochastic", events = ev)` -\> was refused; now
    applied, introductions included (see the entry on drawn arrivals
    above)
  - `res$event_log` of a stochastic run -\> an `EventLog`, where it was
    `NULL`
  - `events(harvest(time, fraction = 1))` -\> accepted, where it was
    refused; a deterministic run refuses it when built, with the same
    reason (a cohort’s density would go to -Inf)
  - a deterministic run with an events list that names no introduction,
    such as `events(harvest(...))` -\> introduces at
    `p$node_schedule_times`, where it introduced nothing and returned an
    empty patch; a list naming any introduction still replaces `p`’s

- **The stochastic solver’s death checks are entries on its schedule.**
  Whenever its schedule is set, the runner places a check at every
  multiple of `Control$stochastic_death_interval` after the first
  introduction and before the schedule’s `max_time`, and one at
  `max_time`. At an instant shared with an arrival the check comes
  first. Runs with arrivals drawn by `run(method = "stochastic")` are
  identical to before, seed for seed, unless an arrival falls within one
  rounding step below a grid point, which a drawn time does with a
  chance of about 1e-16. Hand-set arrival times change where they land
  on the grid, or just below a point of it. A check just after such an
  arrival, which was skipped, is now drawn. The row `record = "steps"`
  keeps at an arrival on a grid point shows the plants before that
  instant’s draw, not after. An arrival at `max_time` is no longer drawn
  at the end, which leaves the stand as it was (a newborn cannot die)
  but uses one random number fewer
  ([\#601](https://github.com/traitecoevo/plant/issues/601)). Migration:

  - `obj$schedule$size` and `$remaining` on a `StochasticPatchRunner`
    count the death-check instants too, and `$next_introduction` can
    name one, with no species -\> compare `obj$schedule$all_times` for
    the arrivals
  - `obj$set_node_schedule_times()` on a stochastic runner with a time
    below 0 or past `max_time` -\> refused, and the runner is left as it
    was; it was taken and failed later
  - `s$max_time <- x` on a schedule read from a stochastic runner drops
    the death checks past `x`; the runner places its own again when it
    takes the schedule
  - a stochastic runner’s `$schedule` handed to a deterministic runner
    -\> refused, since it holds death checks; build the deterministic
    schedule from `p$node_schedule_times`
  - [`events()`](https://traitecoevo.github.io/plant/reference/events.md)
    cannot ask for a `"death_check"`; the interval is
    `Control$stochastic_death_interval`
  - a `stochastic_death_interval` that would place more than 1e7 checks
    -\> refused

- **The stochastic solver draws deaths every
  `Control$stochastic_death_interval` years (default 0.05), and keeps
  each survivor’s hazard reset.** Deaths were drawn only when a seed
  arrived, so the interval was whatever the arrivals gave, and a plant
  that had died went on shading the living until the next one: at one
  arrival a year, about 8% fewer FF16 plants survived to 30 years.
  Worse, a draw in which nobody died left the solver on its own copy of
  the state, so each survivor’s reset was lost and the next draw counted
  that hazard again; in an FF16 stand with arrivals every 0.05 yr this
  left 57% fewer plants alive at 30 years. A run could also stop with
  “Start time not what was expected” when the patch’s time sat one ulp
  from the solver’s
  ([\#601](https://github.com/traitecoevo/plant/issues/601)).
  Deterministic runs do not move, and no `scientific_version` changes. A
  stochastic run takes about twice as long at the default. Migration:

  - a seeded stochastic result recorded before this change -\> re-run;
    the draws differ, so the same seed gives a different stand
  - to trade accuracy for speed, raise `stochastic_death_interval`; it
    must be positive and finite

- **On the birth-date coordinate a cohort’s density carries
  establishment averaged over its cell.** It was read at the cohort’s
  birth date, so offspring production depended on where the cohorts fell
  against the rain as well as on how many there were: TF24’s
  establishment probability rises after rain and falls as the soil dries
  within days, while cohorts are weeks to months apart. A cohort is now
  born per seed that establishes, at hazard zero and the birth rate, and
  each species carries two more ODE states that integrate establishment
  over the interval after its newest cohort, on the solver’s own steps.
  Each interval’s establishment is split between the cohorts at its two
  ends by the hat functions the trapezium weights them with, which takes
  one more integral, its first moment, and when the next cohort arrives
  the newest takes its share, as a mean over its cell, into its density,
  hazard and offspring. Every integral over birth date is the trapezium
  it was, and gradients carry the new states. On a 30-year TF24 stand
  under pulsed rain, cohorts every 0.74 years, the same schedule shifted
  by half a spacing, and both together spread by 25% before and by 2%
  after; on a 40-year stand four schedules from 108 to 429 cohorts
  spread by 1.3% where they spread by 16%, and `refine_schedule()` stops
  at 182 cohorts within 1.2% of a 429-cohort run, where it took 301 and
  stopped 6% off. The height coordinate is unchanged, and K93, which
  establishes every seed, keeps the two states at zero. Migration:

  - scientific versions are not bumped, so a result pinned or cached
    under `TF24@v16`, `TF24f@v16.1`, `TF24t@v16.6` or `TF24w@v16.2`
    before this change is stale although its version still matches -\>
    re-run, or re-bless the pin (every TF24 result moves, as TF24 runs
    in birth date)
  - likewise a result pinned or cached under `FF16@v3` from a birth-date
    run -\> re-run (FF16 on its default height coordinate does not
    move); its offspring production at the reference stand goes 17.1720
    -\> 17.1406
  - a birth-date patch state exported before this change no longer
    loads, as each species’ block now ends with the two establishment
    states -\> re-export it, or append `c(0, 0)` to each species’ block
    and set `state$established <- TRUE`, which takes the densities as
    given
  - [`make_initial_state()`](https://traitecoevo.github.io/plant/reference/make_initial_state.md)
    marks its state `established`, and
    [`set_initial_state()`](https://traitecoevo.github.io/plant/reference/set_initial_state.md)
    carries that as `p$initial_established`: on the birth-date
    coordinate the densities given are the densities carried, and only
    the cohorts the run introduces take in establishment. A state from
    [`export_patch_state()`](https://traitecoevo.github.io/plant/reference/export_patch_state.md)
    is not marked, so its newest cohort goes on taking in establishment
    and a resume continues the run
  - `Node$log_density` and `Species$log_densities_state` on this
    coordinate -\> the density a node contributes, which for the newest
    node and the boundary node includes the establishment of the
    interval still open; the ODE state’s `log_density` row takes it in
    only when the next cohort arrives
  - a fitness window’s first and last cohorts average establishment over
    their whole cells, half of each outside the window, which moves a
    window’s ratio slightly (2e-4 in the tests)

- **TF24 moves to phylloptim 0.37.0: with the energy balance on,
  transpiration cools a leaf at most 25 K below its temperature when
  shut.** phylloptim refused a well-plumbed leaf whose stem could cool
  it past the Tetens pole, which stopped TF24 stands with the energy
  balance on and `a_pl0 > 0`, and every TF24t stand with `a_pl0 > 0`,
  near year 2.25
  ([\#785](https://github.com/traitecoevo/plant/issues/785)). Those runs
  now complete. Elsewhere results move only where the stem could cool a
  leaf more than 25 K, a well-plumbed leaf in hot, still air; the
  default stands do not move. An optimum on the limit is the
  operating-point kind `boundary-cold`, with no gradient
  (traitecoevo/phylloptim#267). `scientific_version`: TF24 15 -\> 16,
  TF24f 15.1 -\> 16.1, TF24t 15.6 -\> 16.6, TF24w 15.2 -\> 16.2.
  Migration:

  - a result pinned or cached under `TF24@v15`, `TF24f@v15.1`,
    `TF24t@v15.6` or `TF24w@v15.2` -\> re-run, or re-bless the pin (only
    runs with the energy balance on can change)
  - install phylloptim 0.37.0

- **TF24 refuses `a_pl0` outside \[0, 1\].** It is the largest fraction
  of leaf and sapwood turnover a plant may leave unreplaced; above 1
  replacement went negative, and nothing refused it. No result within
  the range moves
  ([\#786](https://github.com/traitecoevo/plant/issues/786)). Migration:

  - `s$pars$a_pl0 <- x` with `x` outside \[0, 1\] -\> an error wherever
    the strategy is prepared:
    [`Individual()`](https://traitecoevo.github.io/plant/reference/Individual.md),
    [`run()`](https://traitecoevo.github.io/plant/reference/run.md),
    [`add_strategies()`](https://traitecoevo.github.io/plant/reference/add_strategies.md),
    [`add_mutant()`](https://traitecoevo.github.io/plant/reference/add_strategies.md),
    and the allometry expansion
    [`tidy()`](https://generics.r-lib.org/reference/tidy.html) uses, so
    a saved result carrying such a value no longer expands; use a value
    in \[0, 1\]

- **TF24t’s damaged leaf is diluted by the growth of the carried leaf
  area under flexible allometry (`a_pl0 > 0`).** The dilution was leaf
  turnover plus the allometric expansion implied by the height rate, so
  it left out the leaf departure’s own rate, the same omission TF24w’s
  land transfer had. A canopy withholding turnover is now diluted more
  slowly, and one rebuilding is diluted faster. At the default
  `a_pl0 = 0` no number moves. `scientific_version`: TF24t 15.5 -\>
  15.6. Migration:

  - a result pinned or cached under `TF24t@v15.5` -\> re-run, or
    re-bless the pin (only those with `a_pl0 > 0` change)

- **TF24w with flexible allometry (`a_pl0 > 0`) runs, and its land
  transfer conserves water.** It failed at its first birth: under
  flexible allometry TF24 seeds a newborn’s tracked marginal balance
  with a leaf solve, and under TF24w that solve read soil potentials not
  yet filled from the newborn’s column. It also gave each crown the
  wrong relative growth rate, taking the allometry’s slope at the
  carried leaf area and leaving out the leaf departure’s own rate, so
  land transfer leaked water. Both are fixed. At the default `a_pl0 = 0`
  no number moves. `scientific_version`: TF24w 15.1 -\> 15.2
  ([\#770](https://github.com/traitecoevo/plant/issues/770)). Migration:

  - a result pinned or cached under `TF24w@v15.1` -\> re-run, or
    re-bless the pin

- **`Parameters$patch_type` is `Parameters$fitness_weighting`, and its
  values are renamed.** The field says how a cohort’s fitness is
  weighted by its birth date. No number moves. ⚠️ A `Parameters` object
  is a list, and a name the C++ side does not know is dropped without a
  word, so `p$patch_type <- "fixed"` would run under the default
  weighting. A `p` carrying both fields, which is old code setting
  `patch_type` on a new object, is refused wherever it reaches C++
  ([`run()`](https://traitecoevo.github.io/plant/reference/run.md),
  [`add_strategies()`](https://traitecoevo.github.io/plant/reference/add_strategies.md),
  an invader’s
  [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)),
  naming the replacement. A `p` saved before the rename carries
  `patch_type` alone, and loads with its value translated. An unknown
  value is refused as “Unknown fitness_weighting”, which was “Unknown
  patch_type”. The window’s own fields, `fitness_window_start`,
  `fitness_window_end`, `fitness_window_weight_x` and
  `fitness_window_weight_y`, and
  [`fitness_window()`](https://traitecoevo.github.io/plant/reference/fitness_window.md)
  keep their names
  ([\#428](https://github.com/traitecoevo/plant/issues/428)). Migration:

  - `p$patch_type` -\> `p$fitness_weighting`
  - `p$patch_type <- "meta-population"` -\>
    `p$fitness_weighting <- "patch_age"` (the default)
  - `p$patch_type <- "fixed"` -\> `p$fitness_weighting <- "none"`
  - `p$patch_type <- "fitness_window"` -\>
    `p$fitness_weighting <- "window"`, which
    `fitness_window(p, start, end)` sets
  - `Parameters(...)(patch_type = x)` -\>
    `Parameters(...)(fitness_weighting = y)`, mapping `x` to `y` as
    above

- **The fitness values and refinement errors are read from the patch,
  not the `SCM`
  ([\#460](https://github.com/traitecoevo/plant/issues/460)).** The
  `SCM` copied them from its `Patch`, which computes them; the copies
  are removed. A removed field reads as `NULL` rather than an error, so
  search for every use. No number moves. The `plant_run` keeps its own
  `$net_reproduction_ratios` and `$offspring_production`, and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) its,
  unchanged ([\#428](https://github.com/traitecoevo/plant/issues/428)).
  Migration:

  - `scm$net_reproduction_ratios` -\>
    `scm$patch$net_reproduction_ratios`, or
    `res$net_reproduction_ratios` on the `plant_run`
  - `scm$offspring_production` -\> `scm$patch$offspring_production`, or
    `res$offspring_production` on the `plant_run`
  - `scm$net_reproduction_ratio_errors` -\>
    `scm$patch$net_reproduction_ratio_errors`
  - `scm$refinement_error_by_node` -\>
    `scm$patch$refinement_error_by_node`
  - `scm$compute_competition_effect_error_by_node_for_species_i(i)` -\>
    `scm$patch$compute_competition_effect_error_by_node_for_species_i(i)`
  - `scm$net_reproduction_ratio_for_species(i)` (removed) -\>
    `scm$patch$net_reproduction_ratios[i]`, the same number
  - here `scm` is the live solver, `res$solver` on a `plant_run`.
    `scm$patch` is a copy taken when it is read, so read it after the
    run, not before a `run_to()`

- **The old run entry points are removed:
  [`run()`](https://traitecoevo.github.io/plant/reference/run.md) is the
  one verb, and `scm_base_parameters()` is
  [`base_parameters()`](https://traitecoevo.github.io/plant/reference/base_parameters.md).**
  `run_scm()`, `run_stochastic_collect()`, `grow_individual_to_size()`,
  `grow_individual_to_height()` and `grow_individual_to_time()` are
  removed with no deprecation period, and `scm_base_parameters()` is
  renamed. No number moves:
  [`run()`](https://traitecoevo.github.io/plant/reference/run.md) drives
  the same solvers the same way. A deterministic
  [`run()`](https://traitecoevo.github.io/plant/reference/run.md)
  returns a `plant_run`, with the live `SCM` at `$solver`, and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) of one run
  with `record = "steps"` returns exactly the list
  `run_scm(..., collect = TRUE)` returned, in the same order. ⚠️
  [`run()`](https://traitecoevo.github.io/plant/reference/run.md)’s
  argument is `control`, not `ctrl`: a positional third argument still
  binds, but a named `ctrl =` is refused (“run() does not take ctrl
  here”).
  [`run()`](https://traitecoevo.github.io/plant/reference/run.md) also
  refuses a `control` that is not a `Control` and `events` that are not
  an `Events` or `NULL`, which `run_scm()` passed on
  ([\#428](https://github.com/traitecoevo/plant/issues/428)). Migration:

  - `run_scm(p, env, ctrl)` -\> `run(p, env, ctrl)$solver`, the `SCM` as
    before, except that its fitness values are now read from `$patch`
    (see the entry on
    [\#460](https://github.com/traitecoevo/plant/issues/460) above);
    `run(p, env, ctrl)` alone is the `plant_run`, whose
    `$offspring_production`, `$net_reproduction_ratios` and `$event_log`
    are the solver’s
  - `run_scm(p, ctrl = ctrl)` -\> `run(p, control = ctrl)$solver`
  - `run_scm()`’s signature changed: it was
    `run_scm(p, env, ctrl, refine_schedule, collect, keep_states, events, run)`,
    and [`run()`](https://traitecoevo.github.io/plant/reference/run.md)
    on a `Parameters` object is `run(x, env, control, events, ...)`, so
    a fourth positional argument now binds to `events` and is refused as
    not an `Events` object. Name every argument after the third. The
    same holds for
    `run_stochastic_collect(p, env, ctrl, random_schedule)`
  - `run_scm(p, ..., keep_states = flag)`, with `flag` a variable -\>
    `run(p, ..., record = if (flag) "states" else character(0))$solver`
  - `run_scm(p, ..., collect = flag)`, with `flag` a variable -\>
    `if (flag) tidy(run(p, ..., record = "steps")) else run(p, ...)$solver`,
    since the two return different things
  - `run_scm(p, ..., keep_states = TRUE)` -\>
    `run(p, ..., record = "states")$solver`
  - `run_scm(p, ..., refine_schedule = TRUE)` -\>
    `run(p, ..., refine_schedule = TRUE)$solver`; the refined parameters
    are `res$scenario$p` on the `plant_run` (also
    `res$solver$parameters`)
  - `run_scm(p, ..., events = ev)` -\> `run(p, ..., events = ev)$solver`
  - `run_scm(p, ..., run = FALSE)` -\> `run(p, ..., until = 0)$solver`,
    built and unrun; or keep the `plant_run` and drive it with
    `run(res, until = t)` (for `scm$run_to(t)`) or
    `run_until_converged(res)`
  - `run_scm(p, ..., collect = TRUE)` -\>
    `tidy(run(p, ..., record = "steps"))`, with no `$solver`; with
    `keep_states = TRUE` as well, `record = c("steps", "states")`
  - `run_scm(..., collect = TRUE)$steps`, `$n_spp`, `$species`, `$env`
    -\> `tidy(res)$steps`, `$n_spp`, `$species`, `$env` (unchanged)
  - `run_scm(..., collect = TRUE)$offspring_production`,
    `$net_reproduction_ratios` -\> `tidy(res)$offspring_production`,
    `$net_reproduction_ratios`, or the same fields of the `plant_run`
    without tidying
  - `run_scm(..., collect = TRUE)$p` -\> `tidy(res)$p`, or
    `res$scenario$p`
  - `run_scm(..., collect = TRUE)$events` -\> `tidy(res)$events`, or
    `res$solver$events`
  - `run_scm(..., collect = TRUE)$event_log` -\> `tidy(res)$event_log`,
    or `res$event_log`
  - `scm$<method>()` and `scm$<field>` on a `run_scm()` result
    (`$run_mutant()`, `$run_mutant_constant()`, `$run_to()`, `$patch`,
    `$history`, `$ode_times`, `$parameters`, …) -\>
    `res$solver$<method>()` and `res$solver$<field>`, unchanged except
    for the fitness values and error signals, which are
    `res$solver$patch$<field>`
    ([\#460](https://github.com/traitecoevo/plant/issues/460) above);
    `run_mutant(res, p)` and `run(res, until = t)` are the result-level
    forms, and
    [`stand_gradient()`](https://traitecoevo.github.io/plant/reference/stand_gradient.md),
    [`export_patch_state()`](https://traitecoevo.github.io/plant/reference/export_patch_state.md),
    [`fixed_point_fitness()`](https://traitecoevo.github.io/plant/reference/fixed_point_fitness.md)
    and
    [`run_until_converged()`](https://traitecoevo.github.io/plant/reference/run_until_converged.md)
    take the `plant_run` itself
  - `run_scm(..., run = FALSE, collect = TRUE)` and
    `run_scm(..., run = FALSE, refine_schedule = TRUE)` (refused) -\>
    `run(..., until = 0, record = "steps")` builds the run unrun and
    records as it is continued;
    `run(..., refine_schedule = TRUE, until = t)` is refused
  - `run_stochastic_collect(p, env, ctrl)` -\>
    `tidy(run(p, env, ctrl, method = "stochastic", record = "steps"))`,
    the same draws under the same seed
  - `run_stochastic_collect(...)$time`, `$species`, `$env` -\>
    `tidy(res)$time`, `$species`, `$env` (unchanged)
  - `run_stochastic_collect(p, ...)$p` -\> `p`, the input, which it
    returned unchanged; the `plant_run`’s `res$scenario$p` carries the
    arrival times drawn
  - `run_stochastic_collect(p, ..., random_schedule = FALSE)` (arrivals
    on `p$node_schedule_times`) -\> no equivalent:
    `run(p, method = "stochastic")` always draws arrivals from the birth
    rates and `p$patch_area`
  - `grow_individual_to_time(ind, times, env)` -\>
    `run(ind, times = times, env = env)`
  - `grow_individual_to_size(ind, sizes, size_name, env, time_max, warn, filter)`
    -\>
    `run(ind, sizes = sizes, size_name = size_name, env = env, time_max = time_max, warn = warn, filter = filter)`;
    name every argument, because
    [`run()`](https://traitecoevo.github.io/plant/reference/run.md)’s
    second positional argument is `env`
  - `grow_individual_to_height(ind, heights, env, ...)` -\>
    `run(ind, sizes = heights, env = env, ...)`
  - the list a `grow_individual_to_*()` call returned (`$time`,
    `$state`, `$individual`, `$env`, and `$trajectory` when grown to
    sizes) -\> the same list, of class `plant_individual_run`, which
    `tidy(res)` and `tidy_individual(res)` read; `env` may now be
    omitted for the model’s own environment
  - `scm_base_parameters(type, env)` -\> `base_parameters(type, env)`,
    the same function

- **TF24’s nine unused parameters are removed
  ([\#611](https://github.com/traitecoevo/plant/issues/611)).** No
  equation read them: `a_p1` and `a_p2` (the light-response curve the
  Farquhar leaf replaced), `beta1`, `var_sapwood_volume_cost`,
  `nmass_l`, `nmass_s`, `nmass_b`, `nmass_r` and `dmass_dN`. TF24’s
  trade-off function no longer returns `nmass_l`; it still builds `r_l`
  from leaf nitrogen, unchanged. They leave `TF24_Pars`, and so TF24f,
  TF24t and TF24w too. No number moves, and no `scientific_version`
  changes. `S_D` stays: it scales every model’s net reproduction ratio.
  Migration:

  - `s$pars$a_p1`, `$a_p2`, `$beta1`, `$var_sapwood_volume_cost`,
    `$nmass_l`, `$nmass_s`, `$nmass_b`, `$nmass_r`, `$dmass_dN` on a
    TF24-family strategy (removed) -\> no equation read them; delete the
    reads. Setting one on an existing strategy is silently ignored, and
    `TF24_Pars(values = ...)` refuses it.
  - `default_hyperpar("TF24")(...)[, "nmass_l"]` (removed) -\> leaf
    nitrogen per mass is `(narea_ls + narea_lp) / lma` from the
    trade-off’s own coefficients; nothing in plant reads it

- **The model classes are `*_Model`, not `*_Strategy`
  ([\#641](https://github.com/traitecoevo/plant/issues/641)).**
  `FF16_Strategy` named the whole rule set (growth, mortality,
  reproduction, competition), while a strategy in ecology is one
  species’ trait values, so the classes, their C++ base class and their
  header files are renamed. “Strategy” keeps that one meaning:
  `strategies`,
  [`add_strategies()`](https://traitecoevo.github.io/plant/reference/add_strategies.md),
  [`generate_strategy()`](https://traitecoevo.github.io/plant/reference/generate_strategy.md),
  `strategy_default` and `Individual$strategy` keep their names, as does
  [`run_plant_benchmarks()`](https://traitecoevo.github.io/plant/reference/run_plant_benchmarks.md)’s
  `strategy_types`. No number moves. Migration:

  - `FF16_Strategy(...)` -\> `FF16_Model(...)`, and likewise `K93_`,
    `TF24_`, `TF24f_`, `TF24t_`, `TF24w_`; class `"FF16_Strategy"` -\>
    `"FF16_Model"`, including names built as
    `paste0(model, "_Strategy")`
  - C++ (`LinkingTo: plant`): `plant::FF16_Strategy<T>` -\>
    `plant::FF16_Model<T>` and so on; `plant::Strategy<E>` -\>
    `plant::Model<E>`; `<plant/strategy.h>` -\> `<plant/model.h>`;
    `<plant/models/ff16_strategy.h>` -\> `<plant/models/ff16_model.h>`
    (and `k93_`, `tf24f_`, `tf24t_`, `tf24w_`; TF24’s is already
    `tf24_model.h`)
  - the `plant-new-strategy` skill -\> `plant-new-model`

- **`NodeSchedule` is `Schedule`
  ([\#752](https://github.com/traitecoevo/plant/issues/752)).** The
  class is plant’s queue of every scheduled event (node introductions,
  resource pulses, harvests, climate extremes), not only of nodes, so it
  is renamed, with its event type and the bindings that hold it. The
  node-introduction times keep their names (`node_schedule_times`,
  [`node_schedule_times_default()`](https://traitecoevo.github.io/plant/reference/node_schedule_times_default.md),
  [`node_schedule_times_periodic()`](https://traitecoevo.github.io/plant/reference/node_schedule_times_periodic.md)).
  No number moves. Migration:

  - `NodeSchedule(...)` -\> `Schedule(...)`; class `"NodeSchedule"` -\>
    `"Schedule"`
  - `scm$node_schedule` -\> `scm$schedule` (likewise on the stochastic
    runner)
  - `NodeScheduleEvent(...)` -\> `ScheduleEvent(...)`; class
    `"NodeScheduleEvent"` -\> `"ScheduleEvent"`
  - `plant:::make_node_schedule(p)` -\> `plant:::make_schedule(p)`;
    `plant:::node_schedule_default(p)` -\> `plant:::schedule_default(p)`

- **TF24’s leaf potential is named for the leaf, and
  [`tidy_individual()`](https://traitecoevo.github.io/plant/reference/tidy_individual.md)
  keeps every state
  ([\#746](https://github.com/traitecoevo/plant/issues/746)).** The aux
  `opt_psi_stem` and the `Leaf` field `opt_psi_stem_` hold the potential
  at the leaf, which the stem route stopped being when it became the
  leaf route; they are renamed.
  [`tidy_individual()`](https://traitecoevo.github.io/plant/reference/tidy_individual.md)
  read five states by position, which dropped TF24’s later states and
  would mislabel a model laid out differently; it now returns every
  state the model integrates, by name, and FF16’s columns are unchanged.
  Migration:

  - `aux "opt_psi_stem"` (TF24 family: `ind$aux("opt_psi_stem")`, the
    `opt_psi_stem` column of collected results) -\> `"opt_psi_leaf"`
  - `leaf$opt_psi_stem_` -\> `leaf$opt_psi_leaf_`
  - `tidy_individual(results)` returns one column per state, named by
    the model’s `ode_names`. FF16’s columns are unchanged; a TF24-family
    individual gains its later states (`storage` onwards, and each
    variant’s own), and a K93 individual, which has three states and
    failed before, now works.

- **TF24f’s finite-difference gradient is removed
  ([\#745](https://github.com/traitecoevo/plant/issues/745)).** TF24f
  tracks its collar potential by the exact gradient of profit, which has
  been the default since
  [\#527](https://github.com/traitecoevo/plant/issues/527); the centred
  finite difference that `use_ad_gradient = FALSE` selected, and its
  step `psi_fd_step`, are gone. Default runs are unchanged. ⚠️ Setting
  either name on an existing strategy is silently ignored rather than
  refused (the strategy is a list, and its converter reads only the
  fields it knows), so an old script that asked for the finite
  difference now runs the exact gradient with no error; only
  `TF24f_Strategy(values = ...)` refuses an unknown field. Migration:

  - `s$use_ad_gradient <- TRUE` (removed) -\> delete the line; the exact
    gradient is the only one
  - `s$use_ad_gradient <- FALSE` (removed) -\> no equivalent: the
    finite-difference gradient is gone
  - `s$psi_fd_step <- h` (removed) -\> delete the line; it set the step
    of the finite difference only

- **The TF24, TF24f and TF24w stand reports are removed, and
  [`plant_log_console()`](https://traitecoevo.github.io/plant/reference/plant_log_console.md)
  is deprecated
  ([\#535](https://github.com/traitecoevo/plant/issues/535)).** The
  three reports rendered templates that were never written, so every
  call failed; `FF16_generate_stand_report()` stays. plant writes
  nothing to a log, so
  [`plant_log_console()`](https://traitecoevo.github.io/plant/reference/plant_log_console.md)
  never had an effect; it now says so with a deprecation warning and
  will be removed in a later release. `logger` and `crayon` leave
  Imports. Migration:

  - `TF24_generate_stand_report(results, …)` (removed) -\> no equivalent
  - `TF24f_generate_stand_report(results, …)` (removed) -\> no
    equivalent
  - `TF24w_generate_stand_report(results, …)` (removed) -\> no
    equivalent
  - `plant_log_console(…)` (deprecated, no effect) -\> delete the call

- **Trade-offs travel with `Parameters`, and the bare defaults attach
  none ([\#731](https://github.com/traitecoevo/plant/issues/731)).** ⚠️
  A semantic change for identical inputs: `scm_base_parameters(model)`
  followed by `add_strategies(p, traits)` no longer applies the model’s
  trade-off (hyperparameter) function, so a trait such as `lma` or `K_s`
  is written straight to `pars` and the parameters it used to derive
  (`k_l`, `stem_P50`, …) stay at their defaults;
  [`generate_strategy()`](https://traitecoevo.github.io/plant/reference/generate_strategy.md)
  says so once per session. A `Parameters` object now carries its own
  trade-offs in `p$hyperpar` (a closure `f(m, s, filter = TRUE)` or
  `NULL`), which `param_hyperpar(p)` reads and which survives
  [`validate()`](https://traitecoevo.github.io/plant/reference/validate.md),
  `run_scm()` and a saved object. The recommended trade-off functions
  and curated species/site parameter sets move to the `fieldtrial`
  package, and so do plant’s driver generators; plant keeps one frozen
  *testing* copy of the trade-offs, reached only through
  `default_parameters(model)`, which warns that it is not a recommended
  parameterisation. The exported hyperpar names and the generators are
  **removed** (no deprecation period: regnans and logpile move in
  lockstep, traitecoevo/regnans and traitecoevo/logpile PRs alongside).
  No `scientific_version` bump: every golden, the default baseline and
  the scenario gateway baseline are bit-identical through
  [`default_parameters()`](https://traitecoevo.github.io/plant/reference/default_parameters.md)
  and the committed rainfall fixture. Migration:

  - `p <- scm_base_parameters(m); add_strategies(p, tr)` (relying on the
    default trade-offs) -\>
    `p <- default_parameters(m, quiet = TRUE); add_strategies(p, tr)`
  - `add_strategies(p, tr, hyperpar = TF24_hyperpar)` -\>
    `add_strategies(default_parameters("TF24"), tr)`, or
    `hyperpar = default_hyperpar("TF24")`
  - `FF16_hyperpar`, `TF24_hyperpar`, `TF24f_hyperpar`,
    `TF24t_hyperpar`, `TF24w_hyperpar`, `K93_hyperpar` (removed) -\>
    `default_hyperpar("FF16")`, `default_hyperpar("TF24")` (one closure
    serves TF24, TF24f, TF24t, TF24w), `NULL` for K93
  - `make_FF16_hyperpar(...)` (removed) -\>
    `default_hyperpar("FF16", ...)`; the coefficients used are
    `attr(f, "coefficients")`
  - `make_TF24_hyperpar(...)`, `make_TF24f_hyperpar(...)`,
    `make_TF24t_hyperpar(...)`, `make_TF24w_hyperpar(...)` (removed) -\>
    `default_hyperpar("TF24", ...)`
  - `make_K93_hyperpar(...)` (removed) -\> `hyperpar = NULL` (K93 has no
    trade-offs)
  - `make_hyperpar(type)` (removed) -\>
    `function(...) default_hyperpar(type, ...)`;
    `names(formals(make_hyperpar(type)))` -\>
    `names(attr(default_hyperpar(type), "coefficients"))`
  - `hyperpar(type)` (removed) -\> `default_hyperpar(type)`, or
    `param_hyperpar(p)` for what `p` carries
  - `pulse_series_poisson()`, `pulse_series_regular()`,
    `pulse_series_record()`, `pulse_series_fit()`,
    `pulse_series_markov()` (removed) -\>
    `fieldtrial::pulse_series_*()`, same signatures;
    [`rainfall_pulse()`](https://traitecoevo.github.io/plant/reference/rainfall_pulse.md)
    stays here
  - `soil_widths_graded()` (removed) -\>
    `fieldtrial::soil_widths_graded()`, same signature;
    [`set_tf24_soil()`](https://traitecoevo.github.io/plant/reference/set_tf24_soil.md)
    stays here
  - `plant:::solar_angle()`, `plant:::PAR_given_solar_angle()`
    (unexported, removed from `R/solar_model.R`) -\> internal to the
    frozen FF16 trade-off; `fieldtrial::solar_declination()` and friends
    for driver work
  - `param_hyperpar(p)` (name unchanged) -\> returns `p$hyperpar`, or
    the identity when none is attached; a `p` from
    `scm_base_parameters()` therefore gives the identity where it gave
    the model’s function
  - `stand_gradient(scm)` -\> its default `hyperpar` is now
    `scm$parameters$hyperpar`; a stand built from a bare `p` gets
    partial derivatives, as with `hyperpar = NULL`
  - `optimise_individual_rate_at_size_by_trait(params = scm_base_parameters(type), hyperpars = hyperpar(type))`
    -\> defaults are `default_parameters(type, quiet = TRUE)` and
    `param_hyperpar(params)` (same numbers)
  - `Parameters(...)(hyperpar = f)` (new field),
    [`default_parameters()`](https://traitecoevo.github.io/plant/reference/default_parameters.md),
    [`default_hyperpar()`](https://traitecoevo.github.io/plant/reference/default_parameters.md),
    [`parameter_table()`](https://traitecoevo.github.io/plant/reference/parameter_table.md)
    ([\#698](https://github.com/traitecoevo/plant/issues/698)) -\> new
  - `TF24_Pars` -\> gains `g_min` (residual leaf conductance, default 0,
    forwarded to the leaf; bit-identical at the default). `TF24t`’s
    thermal fields and `TF24f`’s numeric settings can be named in a
    trait matrix; `parameter_table(model)` lists them under `strategy`
  - `plant:::E_from_Soil_to_Root_Collar()`, `VC_l()`, `VC_r()`,
    `VC_sw()` (unexported, never called) -\> removed
  - [`check_driver_interpolation()`](https://traitecoevo.github.io/plant/reference/check_driver_interpolation.md)
    documentation -\> drivers are interpolated with a monotone cubic,
    not a natural spline; the function is unchanged

- **The scenario gateway’s functions are removed, and so is
  `optimise_individual_rate_at_height_by_trait()`.** The thirteen
  functions behind plant’s opt-in hydraulic scenario check were first
  made internal, and then removed with the check itself
  ([\#775](https://github.com/traitecoevo/plant/issues/775)). No package
  in the plant family calls them. Migration:

  - `build_scenario()`, `run_scenarios()`, `evaluate_scenario()`,
    `classify_scm_run()`, `read_scenario_table()`,
    `read_scenario_mapping()`, `scenario_control()`,
    `scenario_generate_report()`, `scenario_model_fingerprint()`,
    `scenario_rainfall_drivers()`, `scenario_run_metadata()`,
    `scenario_summary()`, `scenario_to_config()` (removed) -\> no
    equivalent; recover them from git history before
    [\#775](https://github.com/traitecoevo/plant/issues/775)
  - `optimise_individual_rate_at_height_by_trait(..., height = h)`
    (removed) -\>
    `optimise_individual_rate_at_size_by_trait(..., size = h, size_name = "height", set_state_directly = TRUE)`

- **[`integrate_over_size_distribution()`](https://traitecoevo.github.io/plant/reference/integrate_over_size_distribution.md)
  integrates a run carried in birth date over birth date
  ([\#722](https://github.com/traitecoevo/plant/issues/722)).** ⚠️ A
  semantic change, not a rename: for identical inputs the totals of
  every run carried in birth date move — which includes every
  TF24-family run on the default `Control` — because the density per
  unit birth date is now integrated with a shape-preserving cubic
  instead of the density per unit height with a trapezium. Runs carried
  in height (FF16 and K93 on the default `Control`) are bit-identical.
  In birth date, the height bounds `lower` and `upper` cut where the
  cohorts’ interpolated height crosses them, and the `log_density`
  column’s total is `NA`. Migration:

  - `integrate_over_size_distribution(x)` (the previous trapezium in
    height) -\>
    `integrate_over_size_distribution(x, coordinate = "height")`
  - `integrate_over_size_distribution(x)` in birth date on a table
    filtered to one step, or with nodes seeded by an initial state -\>
    an error (their birth dates cannot be recovered); pass
    `coordinate = "height"`, or keep every step: a node’s birth date is
    the time it first appears, so a table thinned to some steps gives
    coarsened birth dates

- **[`interpolate_to_times()`](https://traitecoevo.github.io/plant/reference/interpolate_to_times.md)
  and
  [`interpolate_to_heights()`](https://traitecoevo.github.io/plant/reference/interpolate_to_heights.md)
  default to a shape-preserving cubic
  ([\#722](https://github.com/traitecoevo/plant/issues/722)).** ⚠️ A
  semantic change: for identical inputs the interpolated values move,
  because `method` now defaults to `"pchip"`, which keeps every value
  between its neighbouring nodes or steps. The previous default, a
  natural spline, gave negative densities and cohorts whose height or
  mortality fell through time, and overshot log density across heights
  by orders of magnitude (to an infinite density). Migration:

  - `interpolate_to_times(x, times)` (the previous natural spline) -\>
    `interpolate_to_times(x, times, method = "natural")`
  - `interpolate_to_heights(x, heights)` (the previous natural spline)
    -\> `interpolate_to_heights(x, heights, method = "natural")`

- **TF24 moves to phylloptim 0.26.2
  ([\#714](https://github.com/traitecoevo/plant/issues/714)), then
  0.27.0, then 0.31.0.** A shut leaf is phylloptim’s ordinary evaluator
  at its wet bound, so in light it nets zero instead of `-R_d`;
  `psi_crit` is no longer a bound, so the stem follows a drying soil
  past it. Whether a leaf is held at the dry end is decided at that end
  (traitecoevo/phylloptim#205), so the forward run no longer jumps where
  the decision flipped and the stand gradient at `boundary-dry` agrees
  with a difference of whole runs. The operating-point kinds
  `boundary-crit`, `boundary-root-crit`, `determined` and `shade-death`
  are gone (`boundary-dry` replaces the first two). TF24t’s impairment
  takes Bison & Michaletz’s centred-Arrhenius kinetics.
  `scientific_version`: TF24 13 -\> 14, TF24f 13.1 -\> 14.1, TF24t 13.4
  -\> 14.5, TF24w 13.1 -\> 14.1; with 0.27.0, TF24 14 -\> 15, TF24f 14.1
  -\> 15.1, TF24t 14.5 -\> 15.5, TF24w 14.1 -\> 15.1. With 0.31.0 TF24’s
  growth books the leaf’s carbon as phylloptim bills it
  (`Leaf$carbon()`, the objective plus `shadow_cost`), bit for bit what
  it summed itself, and no result moves;
  [`Leaf()`](https://traitecoevo.github.io/plant/reference/Leaf.md) from
  R is still seated on the layered supply with TF24 on the collar route,
  which a bare phylloptim leaf no longer is. Migration:

  - `TF24t_Strategy` `impair_H`, `impair_Tmid`, `m_rep`, `t_rep_cut`,
    `k_i_Tref` -\> removed; new `k_i_Tiso`, `k_rec_Ea`, `k_mat_Ea`.
    `k_i` defaults to 276 day^-1 at `k_i_Tiso` (was 0.5 with a logistic
    switch), `k_i_Ea` to 316 kJ mol^-1.
  - `Leaf` fields `impair_H_`, `impair_Tmid_`, `m_rep_`, `t_rep_cut_`,
    `k_i_Tref_` -\> removed; new `k_i_Tiso_`, `k_rec_Ea_`, `k_mat_Ea_`.
  - `Leaf$transpiration(psi_stem, psi_upstream)` with
    `psi_stem < psi_upstream` -\> an error (was a negative flux).
  - drivers with `atm_vpd` at or above saturation -\> an error.
  - a result pinned or cached under `TF24@v13`, `TF24f@v13.1`,
    `TF24t@v13.4` or `TF24w@v13.1` -\> re-run, or re-bless the pin.
  - `Leaf$set_model(curve, "stem")` -\> `Leaf$set_model(curve, "leaf")`
    (phylloptim 0.30 renamed the route; there is no alias).

- **The density coordinate is now chosen per model, and TF24 defaults to
  birth date
  ([\#516](https://github.com/traitecoevo/plant/issues/516)).**
  `Control`’s boolean flag becomes a three-valued string, so that a
  model can carry a default a passed `Control` does not silently
  override. Migration:

  - `control(node_density_in_birth_date = TRUE)` -\>
    `control(node_density_coordinate = "birth_date")`
  - `control(node_density_in_birth_date = FALSE)` -\>
    `control(node_density_coordinate = "height")`
  - `ctrl$node_density_in_birth_date` -\> `ctrl$node_density_coordinate`
    (`"auto"`/`"birth_date"`/`"height"`)
  - *(resolved value, per species/node)* -\>
    `species$density_in_birth_date` / `node$density_in_birth_date`

  ⚠️ **This changes results for identical inputs for every TF24-family
  model run on the default `Control`**, by several times on offspring
  production. It does not bump `scientific_version`: this batch of PRs
  takes one bump once it has landed. `"auto"` is the new default and
  resolves to `"birth_date"` for TF24, TF24f, TF24t and TF24w and
  `"height"` for FF16/K93, so **FF16 and K93 are bit-identical** —
  `auto` resolves to the same `false` the old default carried, and their
  reference baselines are untouched. A run that already set the boolean
  to `TRUE` is unchanged.

  A `Control` saved with the boolean still loads: `TRUE` reads as
  `"birth_date"` and `FALSE` as `"height"`, not as `"auto"`.

  Why it is not merely a numerical preference: the height coordinate’s
  density rate carries a compression term that equals
  `d(growth)/d(height)` only when growth is a function of size alone.
  TF24’s reserve pool feeds back into growth, so the finite-difference
  probe moves height at fixed *absolute* carbon and shifts the reserve
  fraction, whereas a cohort actually grows at roughly constant reserve
  fraction — a different derivative, not a coarser one
  ([\#590](https://github.com/traitecoevo/plant/issues/590)). Refinement
  confirms it: the birth-date answers are converged at the default
  schedule while the height ones keep climbing and the exclusion ratio
  widens instead of closing.

  An unrecognised value is refused rather than read as one of the two
  coordinates, since a typo would otherwise return a plausible number.
  The empty string is accepted as a synonym for `"auto"`, matching how
  `shading_model` already spells “let the model decide”.

  ⚠️ **A `Species` built outside a `Patch` cannot use the birth-date
  coordinate.** The no-argument `introduce_new_node()` leaves every node
  carrying the same birth date, which spans zero width, so the
  competition integral collapses to exactly `0` and `log_densities` is
  `NA`. A real run cannot reach this — `Patch` checks the birth dates
  are distinct and errors — but bare-`Species` diagnostic code should
  set `node_density_coordinate = "height"` explicitly.

- **TF24 carries three more ODE states
  ([\#516](https://github.com/traitecoevo/plant/issues/516)):**
  `log_area_leaf_departure`, `log_area_sapwood_departure` and
  `leaf_marginal_return_tracked`, appended after `storage`, with two new
  aux values, `leaf_marginal_return` and `sapwood_marginal_return`.
  Every TF24-family state vector is three longer, and the states TF24f,
  TF24t and TF24w append move three slots along. Migration: index states
  by name (`state_names`, `ode_names`), not position. The
  flexible-allometry parameters `a_pl0`-`a_pl4` and `a_sw` are new
  `TF24_Pars` fields and default to the fixed allometry.

- **TF24’s soil retention-curve scale `a_psi` is in MPa, where it was in
  Pa ([\#587](https://github.com/traitecoevo/plant/issues/587)).** It
  was the one water potential in plant not held in MPa. This covers
  `TF24_Environment`’s `a_psi` field, whose default is now `1.78e-3`,
  and the per-layer values `set_soil_parameters()` and
  `set_tf24_soil(a_psi = )` take. Results move by rounding only, which a
  run amplifies to at most 2e-5 in offspring production across the
  scenario gateway, inside its tolerance; the TF24 case of the
  default-run baseline is re-blessed, with no scientific version bump.
  Migration: divide `a_psi` by `1e6`, e.g. `env$a_psi <- 1780` -\>
  `env$a_psi <- 1.78e-3`.

- **[`Control()`](https://traitecoevo.github.io/plant/reference/Control.md)’s
  `GSS_tol_abs` defaults to `1e-3`, phylloptim’s own value, where it was
  `1e-1` ([\#654](https://github.com/traitecoevo/plant/issues/654)).**
  Since phylloptim 0.16.0 it no longer sets how precisely the leaf’s
  collar potential is solved. It is the width below which the feasible
  collar interval counts as collapsed, where the leaf holds the collar
  at the interval’s midpoint without re-imposing continuity between
  collar and stem (the `determined` operating point,
  traitecoevo/phylloptim#145), so transpiration and uptake disagree
  there. At `1e-1` the seasonal parity stand reached that point in 3 of
  about 190,000 leaf solves; at `1e-3` no reference stand does, and
  those solves are pinned at the root’s critical potential instead. Its
  census moves by at most 3e-13; the other reference stands and the
  stochastic baseline do not move. The model-version snapshots and the
  scenario gateway are re-blessed, with no scientific version bump. In
  the gateway, two scenarios move and no classification changes:

  | scenario | offspring_production before | after |
  |----|----|----|
  | S01 mesic traits, arid extremely-seasonal, shallow roots | 45.0794 | 44.9227 (−0.35%) |
  | S05 xeric traits, wet extremely-seasonal, shallow roots | 8.54636e-09 | 8.54818e-09 (+0.02%) |

  Migration: `Control(GSS_tol_abs = 1e-1)` gives the old value.

- **TF24’s default stem vulnerability curve is the one `TF24_hyperpar`
  gives at the default traits
  ([\#611](https://github.com/traitecoevo/plant/issues/611)).** The bare
  `TF24_Strategy()` had `stem_P50 = 1.85` MPa and `stem_c = 1.09`, from
  a formula tying shape to P50 that nothing else used, while every
  strategy built through `TF24_hyperpar` got `stem_P50 = 2.889` and
  `stem_c = 2.04` at the same `K_s`. The default is now the latter, so
  the two share one curve; c ≈ 2 matches measured angiosperm stems.
  `stem_b` and `psi_crit` follow. TF24f and TF24t inherit the change.
  Runs built from traits do not move; runs on the bare default strategy
  do. `r_l` and `nmass_l` still differ between the two
  ([\#579](https://github.com/traitecoevo/plant/issues/579)). Migration:

  - to keep the old curve, set
    `s$pars$stem_P50 <- 1.85; s$pars$stem_c <- 1.0899851679673995`

- **Requires odelia 0.10.5 and phylloptim 0.16.0.** odelia 0.10 renames
  its reverse-mode API (traitecoevo/odelia#66) and integrates a System’s
  subsystem in substeps (TF24’s soil); phylloptim 0.16.0 follows the
  rename and moves no number. Results move with the changes below,
  within develop’s scientific versions, which are bumped once after this
  batch. Migration: install odelia 0.10.5 and phylloptim 0.16.0.

- **The words for a run’s record and an invader’s field are odelia’s.**
  What a run keeps is a recording, kept by `keep_states` as odelia’s
  `set_keep_states()` keeps it, and read by `store_recording()`. An
  invader stands in either its residents’ recorded field
  ([`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md))
  or one constant field (`run_mutant_constant()`, formerly “held”).
  Migration: `run_scm(..., record_trajectory = TRUE)` -\>
  `run_scm(..., keep_states = TRUE)`; `scm$record_trajectory` -\>
  `scm$keep_states`; `scm$store_trajectory()` -\>
  `scm$store_recording()`; `scm$run_mutant_held(p)` -\>
  `scm$run_mutant_constant(p)`; `patch$hold_field()` -\>
  `patch$use_current_field()`; `patch$release_field()` -\>
  `patch$clear_constant_field()`; `patch$holds_field` -\>
  `patch$has_constant_field`. A gradient of a constant-field run is
  refused with “this run stands in a constant field” rather than “a held
  field”.

- **A trait’s gradient follows the trade-off it was built along.**
  [`stand_gradient()`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)‘s
  columns were partials: with every parameter the hyperparameter
  function derives held fixed, `gradient[, "1.lma"]` left out `k_l` and
  `r_l`, which `TF24_hyperpar` sets from `lma`. It was 54 % off a
  central difference through
  [`add_strategies()`](https://traitecoevo.github.io/plant/reference/add_strategies.md)
  on a six-year TF24 stand at its equilibrium. `hyperpar` now defaults
  to the function
  [`add_strategies()`](https://traitecoevo.github.io/plant/reference/add_strategies.md)
  uses, `param_hyperpar(scm$parameters)`, and each trait’s column is its
  total derivative. Each requested species’ derived parameters are
  checked against its traits first, and a strategy that does not lie on
  the trade-off is refused. Every parameter the function derives (13 for
  `TF24_hyperpar`, among them `k_l`, `r_l`, `d_I`, `a_f3` and the stem
  curve;
  `colnames(hyperpar(matrix(numeric(0), 1, 0), s, filter = FALSE))`
  lists them) leaves the columns under a trade-off, and naming one is
  refused. TF24’s default strategy is not on `TF24_hyperpar`’s
  trade-off, so a stand built from it by hand needs `hyperpar = NULL`.
  The `jacobian` element is gone. Migration: `stand_gradient(scm, ...)`
  for partials -\> `stand_gradient(scm, ..., hyperpar = NULL)`;
  `stand_gradient(scm, traits, hyperpar = TF24_hyperpar)` -\>
  `stand_gradient(scm, traits)`; a column such as `"1.k_l"` -\>
  `hyperpar = NULL`, or the trait it is derived from.

- **An invader reads its residents’ field and solves its own leaf, and
  TF24’s fitness is differentiable.**
  [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
  placed every TF24 invader’s leaf at the resident’s recorded
  root-collar water potential, so the fitness it reported for another
  trait was the resident’s leaf on the invader’s body, and an invasion
  by two species failed (`expected 2, received 1`). The invaders now
  take the residents’ steps and, at each rate evaluation, read the field
  the residents made there (the light profile and the soil’s state),
  found by the evaluation’s slot and time (odelia 0.9.0). They solve
  their own operating points, in the run and in its sweep. A run that
  recorded its states keeps the field as it goes, so the first invasion
  no longer replays the residents; one that did not is run once more,
  keeping it. The invaders meet the residents’ patch-wide harvests and
  climate extremes; one aimed at a single species is refused. An
  invasion of a resumed TF24 resident is now differentiable, and
  [`run()`](https://traitecoevo.github.io/plant/reference/run.md) after
  [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
  runs the invaders as a community of their own. TF24 declares its
  fitness differentiable, as FF16 does:
  `"<species>.net_reproduction_ratio"` and
  `"<species>.offspring_production"` are stand metrics, `S_D` is a
  column (`census_undifferentiable_tf24()` no longer lists it), and a
  species run at a constant birth rate has a `"<species>.birth_rate"`
  column, last in its block, from which an equilibrium birth rate is
  found by Newton’s method.
  [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
  refuses an invader introduced where the resident introduced nothing.
  Requires odelia 0.9.0. Migration: TF24 invaders’ results change; TF24
  carries one more column per constant-birth-rate species, so index
  columns by name;
  [`stand_gradient()`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)
  on TF24 defaults to the census and the fitness metrics.

- **TF24’s soil can be stepped on its own** (`Control$ode_soil_substep`,
  default `FALSE`). A Cash-Karp step that spans a knot of a variable
  rainfall integrates the soil in substeps of its own, under the uptake
  extrapolated over the step, while the plants take the step’s stages,
  and lands a substep on each knot. With `ode_soil_substep = TRUE` a
  step also substeps the soil where it is past Cash-Karp’s stability
  limit on the soil, or where the soil’s own error held back the step
  before and the coupling error of substepping is smaller; with it
  `FALSE` only the steps across a knot do. Migration: drop the
  zero-depth
  [`rainfall_pulse()`](https://traitecoevo.github.io/plant/reference/rainfall_pulse.md)
  events that stopped a run at each knot; kept, they change nothing. A
  run on a variable rainfall record given no such stops changes: it no
  longer misses the rain between a step’s stages. The water-balance sums
  (`sum_rainfall`, `sum_infiltration`, `sum_drainage`,
  `sum_resource_depletion`) are still the main step’s, so a run whose
  budget must close to the bit keeps the stops and `ode_soil_substep`
  off.

- **A pinned ODE schedule carries each step’s record of substepping the
  soil.** Migration: `sched$set_ode_steps(times, sizes)` -\>
  `sched$set_ode_steps(times, sizes, input_slopes, substep_ends)`,
  passing a run’s `ode_soil_input_slopes` and `ode_soil_substep_ends`
  with its `ode_times` and `ode_step_sizes`, or `list(), list()` where
  the run substepped nothing; parameters carry `ode_soil_input_slopes`
  and `ode_soil_substep_ends` beside `ode_times` and `ode_step_sizes`,
  empty by default. Sizes without their records are refused at a step
  that spans a knot of the rain, and a grid of times alone at a step
  that would substep the soil, rather than replayed with the soil
  stepped past its stability limit; with `ode_soil_substep` on, carry
  the records, since a step substepped for that reason has no such
  check. Requires odelia 0.8.1; plant keeps GSL’s step-size rule
  (`Controller::gsl`), so no other step sequence moves.

- **A week is added to the relaxation time of TF24’s storage pool, and a
  stage below empty no longer refuses the step.** The new TF24 parameter
  `storage_relaxation_offset`, 7 days by default and a gradient column,
  is added to the pool’s own relaxation time
  `storage_max / (charge + drain)`, which is hours in a seedling: the
  rate is divided by
  `1 + (charge + drain) * storage_relaxation_offset / storage_max`,
  which keeps its equilibrium and its sign at each bound. A negative
  offset is refused. Once production turns negative the pool trails it
  by about the offset: on a synthetic 41-year daily rainfall record a
  seedling’s reserve falls to `1/a_dG2` of its maximum in 21.4 days,
  against 8.6 days at an offset of zero. The stage check and
  `storage_domain_tol` are gone: a stage below empty keeps finite rates,
  so the error estimate rejects the overshoot, and a step whose end
  leaves a pool below zero is still refused. On a stand on that record
  (108 introductions, birth date, `ode_tol` 1e-3) offspring production
  moves 12.417 -\> 12.662 (+2.0%), accepted steps 10517 -\> 9267, and
  invaders at `lma` x0.9, x1.2 and x2 run on the resident’s steps, where
  before each was refused, x1.2 and x2 at their first step. Migration:
  none for the interface; TF24 results change, and
  `storage_relaxation_offset = 0` gives the previous rates (a run where
  the stage check fired still steps differently).

- **FF16 and TF24 have a coarse-root pool, off by default
  ([\#349](https://github.com/traitecoevo/plant/issues/349)).** Coarse
  roots are the below-ground continuation of the sapwood cylinder,
  `m_cr = a_cr1 * m_s`, so they scale with height and the structural
  root:shoot ratio is size-invariant. They respire at `r_cr` and turn
  over at `k_cr` (defaulting to the sapwood rates), enter `mass_live`
  and `mass_total` but not `mass_above_ground`, and stay outside TF24’s
  water uptake, which reads fine roots (`a_r1`) only. The growth
  allocation stays closed-form, since
  `d m_cr / d A_l = a_cr1 * d m_s / d A_l`. At the default `a_cr1 = 0`
  every result is bit-identical and no scientific version moves. In TF24
  the three parameters carry no gradient column, as the pool is empty at
  the default. Migration: `*_expand_state()` gains a `mass_coarse_root`
  column; the strategies gain `a_cr1`, `r_cr` and `k_cr`.

- **TF24’s light driver is incoming shortwave, and the leaf absorbs its
  own light (requires phylloptim 0.13.0; pinned at 0.15.4).** The light
  chain now runs `SWdown` (incoming shortwave at the surface,
  horizontal, above the canopy, W m^-2) -\>
  `PPFD_above = 4.57 * f_PAR * SWdown` -\>
  `PPFD_int = k_I * openness * PPFD_above` (intercepted per unit leaf
  area; `k_I` carries the leaf-angle projection and is applied once)
  plus `NIR_int = k_I * openness * (1 - f_PAR) * SWdown`. The leaf takes
  the two intercepted bands and applies its own absorptances:
  `alpha_PAR = 0.85` drives photosynthesis (with `phi_J`) and the energy
  balance, `alpha_NIR = 0.20` only the energy balance. With the energy
  balance on, net radiation was `2 * PPFD / 4.57 - 40` (every
  intercepted watt absorbed) and is now
  `alpha_PAR * PPFD_int / 4.57 + alpha_NIR * NIR_int` plus a net
  longwave that follows air temperature and humidity in place of the
  constant -40 (phylloptim 0.14.0), about half the absorbed shortwave in
  daylight, so leaves run cooler. The default light moves too:
  `SWdown = 900` gives `PPFD_above = 2056.5`, where the `PPFD` driver
  defaulted to 1800. `scientific_version`: TF24 12 -\> 13, TF24f 12.1
  -\> 13.1, TF24t 12.4 -\> 13.4. Migration:

  - `env$extrinsic_drivers_set_constant("PPFD", x)` -\>
    `env$extrinsic_drivers_set_constant("SWdown", x / (0.5 * 4.57))` for
    the same light above the canopy (or the measured shortwave directly,
    e.g. PLUMBER2 `SWdown`)
  - `env$extrinsic_drivers_set_variable("PPFD", t, y)` -\>
    `env$extrinsic_drivers_set_variable("SWdown", t, y / (0.5 * 4.57))`
  - `env$get_PPFD()` -\> `4.57 * env$f_PAR * env$get_SWdown()` (PPFD
    above the canopy); new environment parameter `env$f_PAR` (PAR share
    of shortwave, energy basis, default 0.5), a fixed value like
    `env$b_infil` rather than a driver
  - `s$pars$a` -\> `s$pars$phi_J`, now per ABSORBED photon:
    `phi_J = a / 0.85` keeps the same J. The gradient column `"a"` -\>
    `"phi_J"`
  - new `s$pars$alpha_PAR` (0.85) and `s$pars$alpha_NIR` (0.20); neither
    carries a gradient column
  - `Leaf(..., a = x, ...)` -\> `Leaf(..., phi_J = x / 0.85, ...)`; a
    bare `Leaf` with `use_energy_balance_ <- TRUE` must also set
    `l$NIR_int_` (W m^-2) before `set_physiology()`, about `PPFD / 4.57`
    in daylight, or it refuses
  - a result pinned or cached under `TF24@v12`, `TF24f@v12.1` or
    `TF24t@v12.4` -\> re-run, or re-bless the pin

- **Requires phylloptim 0.12.0, and adds the TF24t model.** phylloptim
  0.12.0 adds a lasting leaf thermal-damage and acclimation layer behind
  `use_thermal_damage_`, off by default, so no FF16, K93, TF24 or TF24f
  result moves. Its dynamics live on the leaf: three fractions of leaf
  area, functional ⇌ impaired → damaged, plus acclimation, on leaf
  temperature, through `Leaf::damage_rates()`. `TF24t` turns it on: TF24
  with the energy balance forced on, four appended ODE states
  (`acclim_thermostab`, `impaired`, `damaged`, `mean_leaf_temp`)
  integrated from the leaf’s rates at the operating point, dilution of
  damaged leaf by turnover and growth, its thermal parameters at the top
  level of `TF24t_Strategy` with every rate constant per day, and the
  compound version `TF24t@v12.4`. It refuses the deep-crown shading
  model and has no stand gradient
  ([\#566](https://github.com/traitecoevo/plant/issues/566),
  traitecoevo/phylloptim#162). Migration: none for existing models;
  install phylloptim 0.12.0.

- **The adaptive stepper takes Hairer’s step-size rule, and the default
  ODE tolerances are ten times tighter to match.** odelia 0.8.0 rescales
  the step after every accepted step and reads the error in the RMS norm
  over the whole state (plant runs it without odelia’s stabilisation
  term, which costs a stand steps and buys nothing there), where the old
  rule read the worst component and kept the step unchanged while its
  error sat between 0.5 and 1.1 (traitecoevo/odelia#64). The RMS norm
  averages a stand’s few fast-changing cohorts with all the others, so
  at the same tolerance a two-species FF16 stand’s offspring production
  came out up to 90 times less accurate.
  [`Control()`](https://traitecoevo.github.io/plant/reference/Control.md)’s
  `ode_tol_rel` and `ode_tol_abs` therefore move from 1e-4 to 1e-5, and
  [`control_accurate()`](https://traitecoevo.github.io/plant/reference/control_presets.md)’s
  from 1e-6 to 1e-7. At these values, accuracy and step count over the
  default stands match the old rule’s at the old values, with up to a
  quarter fewer attempts on K93 and TF24 stands. Every adaptive run’s
  step sequence changes, so results move within the ODE tolerance, and
  `scientific_version` moves for every model: FF16 2 -\> 3, K93 2 -\> 3,
  TF24 11 -\> 12, TF24f 11.1 -\> 12.1. A single individual grown through
  `OdeRunner()` (`grow_individual_to_time()`,
  `grow_individual_bracket()`) takes the new rule too, at odelia’s
  default
  [`OdeControl()`](https://traitecoevo.github.io/plant/reference/OdeControl.md),
  stabilisation included, so its output moves as well. Requires odelia
  0.8.0, and phylloptim 0.10.3, which no longer pins odelia itself, so
  plant’s `Remotes:` is the only place odelia is named
  ([\#678](https://github.com/traitecoevo/plant/issues/678)). Migration:

  - `Control(ode_tol_rel = x, ode_tol_abs = y)` -\>
    `Control(ode_tol_rel = x / 10, ode_tol_abs = y / 10)`, to keep the
    accuracy `x` and `y` gave
  - a result pinned or cached under `FF16@v2`, `K93@v2`, `TF24@v11` or
    `TF24f@v11.1` -\> re-run, or re-bless the pin

- **An FF16 invader’s fitness is differentiable with the canopy held at
  the recorded resident.** Set `record_trajectory = TRUE` on the run
  `SCM`, call `run_mutant(p)`, then
  `stand_gradient(scm, metrics = "1.net_reproduction_ratio")`: the
  invasion replay keeps its states, every row carries the resident’s
  field it loaded, and the sweep loads it the same way, so the field is
  exogenous to the invader and carries no derivative. That is the
  rare-mutant derivative (plant#650 E2): several invaders share one
  replay, each with its own columns, though each metric is still a
  sweep, so a set of invaders costs about what running them one at a
  time does. An invader of a resumed resident starts at the resume time
  and stands in the resident’s canopy there; for TF24 that case is
  refused until its replay pairs inner solves by cohort rather than
  position. A sweep of an invasion that kept no states, or that reaches
  an instant with no recorded field, is refused by name. Requires odelia
  0.7.3 (a sweep across the steps an invader takes before its first
  cohort), and phylloptim 0.10.2, which pins the same odelia so that pak
  sees one ([\#658](https://github.com/traitecoevo/plant/issues/658)).

- **The birth rate is a gradient column for an FF16 species run at a
  constant rate**, named `"<species>.birth_rate"` and last in that
  species’ block. It reaches the inflow condition and the offspring
  integral, so `d(net_reproduction_ratio_i)/d(birth_rate_j)` over the
  species is the Jacobian of the offspring map an equilibrium solver
  iterates on (plant#650 E3). A species with a variable birth rate has
  one column fewer rather than a zero. Migration: the column count per
  FF16 species is no longer a compile-time constant; a caller indexing
  columns by position should index by name
  ([\#658](https://github.com/traitecoevo/plant/issues/658)).

- **Each FF16 species’ net reproduction ratio and offspring production
  are differentiable stand metrics.**
  [`stand_gradient()`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)
  names them `"<species>.net_reproduction_ratio"` and
  `"<species>.offspring_production"`, differentiates them by every
  column the census has, and now defaults to every metric the model
  declares (the three census metrics and, for FF16, the two fitness
  metrics per species); each metric costs one sweep, so name the ones
  wanted. New `stand_fitness(scm)` reports their values, the same
  numbers as `scm$net_reproduction_ratios` and
  `scm$offspring_production` bit for bit. `S_D` is an FF16 column now,
  since the fitness reads it directly (`census_undifferentiable_ff16()`
  lists `eta` alone). TF24’s metrics are unchanged: its fitness is
  offered once its fecundity channel is refereed.
  [`stand_census_state_adjoint()`](https://traitecoevo.github.io/plant/reference/stand_census_state_adjoint.md)
  returns the same rows, so it gains two per FF16 species after the
  census’s three, and
  [`stand_fitness()`](https://traitecoevo.github.io/plant/reference/stand_census.md)
  refuses a model that declares no fitness. A species with fewer than
  two cohorts has an undefined (`NaN`) fitness rather than an error.
  Migration: index
  [`stand_census_state_adjoint()`](https://traitecoevo.github.io/plant/reference/stand_census_state_adjoint.md)
  rows by name; `census_metric_names_tf24()` and
  `census_metric_names_ff16()` (internal) take the run
  (`census_metric_names_tf24(scm)`), because the fitness metrics are one
  pair per species, and return the names with each one’s kind
  (`"census"` or `"fitness"`) as the R names
  ([\#658](https://github.com/traitecoevo/plant/issues/658)).

- **An unknown `patch_type` is refused.** Anything but
  `"meta-population"`, `"fixed"` or `"fitness_window"` used to run as
  `"fixed"`, with no weighting, so a misspelt `"fitness-window"`
  reported a fitness for no window. Migration: use `"fixed"` (now
  `fitness_weighting = "none"`, above) for a patch with no disturbance.

- **Four runs that returned a wrong number are refused before they
  start.** With the top layer on (`Control$absorb_epsilon > 0`), a
  species with birth rate zero, whose cohorts would be frozen at birth
  and score zero per seed: give it a small positive birth rate. A resume
  with no introductions left, which stopped at its start time: keep an
  introduction ahead of the export. A
  [`fitness_window()`](https://traitecoevo.github.io/plant/reference/fitness_window.md)
  ending at or after `max_patch_lifetime`, or holding no cohort of any
  species, which read `NaN` after the run. And `SCM$run_to(NaN)`.

- **[`run_until_converged()`](https://traitecoevo.github.io/plant/reference/run_until_converged.md)
  judges the range of the last `window` block means** (new argument,
  default 3) against `tol` times their largest magnitude, where it
  judged each change against the previous block. A statistic near zero
  is judged on its own scale (it passed trivially below 1e-16), and
  `tol_abs` sets an absolute floor. By default the `"environment"`
  statistic leaves out TF24’s cumulative flux accumulators, and
  `"height_max"` is left out when the top layer is on, since both settle
  whatever the stand does. Migration: `rel_*` in the trace is now that
  range; runs may converge a block or two later.

- **[`set_initial_state()`](https://traitecoevo.github.io/plant/reference/set_initial_state.md)’s
  cohorts take their patch density and survival at birth from the
  resuming run’s regime**, not from the export
  ([\#661](https://github.com/traitecoevo/plant/issues/661)). A resume
  under the regime that made the export is unchanged. A resume under a
  different one – a Weibull regime over a longer `max_patch_lifetime`,
  or
  [`fitness_window()`](https://traitecoevo.github.io/plant/reference/fitness_window.md)
  after a burn-in – now weights and discounts the seeded cohorts as that
  regime does, where the exporter’s stamps were carried before: under a
  longer Weibull lifetime that gave twice the straight run’s ratio.
  `p$initial_patch_density` and `p$initial_pr_patch_survival` are read
  for their lengths only. Migration: none in code; the results of such
  resumes change.

- **[`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
  gives the invader its whole parameters**, not its strategies alone:
  its regime, `initial_time` and any initial state, as a run of those
  parameters would
  ([\#661](https://github.com/traitecoevo/plant/issues/661)). Parameters
  that carry an initial state are refused, since an invader starts from
  an empty patch, and an invader of a resumed resident must start at the
  resume time. Migration: build invader parameters without an initial
  state
  ([`add_mutant()`](https://traitecoevo.github.io/plant/reference/add_strategies.md)
  on resumed parameters keeps one: clear `p$initial_state` and its four
  companions), and for a resumed resident set `p$initial_time` to the
  resume time.

- **`FF16_Strategy`, `FF16_Environment` and `FF16_Pars` are class
  templates on the scalar, as TF24’s are.** The R classes keep their
  names, fields and defaults, so R code does not change; forward output
  is bit-identical on every shading model and both density coordinates.
  Migration, C++ only: `plant::FF16_Strategy` -\>
  `plant::FF16_Strategy<double>`, and the same for `FF16_Environment`
  and `FF16_Pars`. `src/ff16_strategy.cpp` is gone; the model’s body is
  in its header, one body for the double path and the differentiated one
  ([\#657](https://github.com/traitecoevo/plant/issues/657)).

- **[`stand_gradient()`](https://traitecoevo.github.io/plant/reference/stand_gradient.md),
  [`stand_census()`](https://traitecoevo.github.io/plant/reference/stand_census.md),
  [`stand_census_state_adjoint()`](https://traitecoevo.github.io/plant/reference/stand_census_state_adjoint.md)
  and
  [`gradient_control()`](https://traitecoevo.github.io/plant/reference/gradient_control.md)
  answer for FF16 as well as TF24**, choosing the model’s entry points
  off the run’s own class, and refuse K93 by name. The FF16 entry points
  mirror TF24’s with an `_ff16` suffix (`census_metric_names_ff16()`,
  `census_ff16()`, `census_trait_names_ff16()`,
  `census_undifferentiable_ff16()`, `census_trait_gradient_ff16()`,
  `gradient_control_ff16()`). No migration for a TF24 caller. FF16’s
  census is the same three metrics; its columns are every `FF16_Pars`
  entry bar `eta` and `S_D`; the PPA stepped light profile is refused,
  since a staircase has no derivative to carry. Refereed against a
  central difference of the perturbed runs pinned to the recorded steps,
  which is the discretisation the sweep transposes: a difference that
  lets the stepper re-choose its steps scatters at the percent level and
  is not the right referee for any model
  ([\#657](https://github.com/traitecoevo/plant/issues/657)).

- **Requires odelia 0.7.1 and phylloptim 0.10.1** (the latter only
  re-pins odelia, so that pak sees one odelia). 0.7.0 filled a run’s
  first recorded row from the next seeding while that row’s state was
  empty, and FF16’s is empty for real before its first cohort, so the
  row was overwritten and the sweep could not reconcile the run’s start;
  it also refused the transpose of a map with no state inputs, which
  that first insertion is. TF24 was never affected: its soil state keeps
  the first row non-empty
  ([\#657](https://github.com/traitecoevo/plant/issues/657)).

- **`Control$save_RK45_cache` is gone, and
  [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
  no longer needs it.** Migration: delete the setting. It was the opt-in
  for the invasion-fitness recorder, set on the RESIDENT run one call
  before the one that needed it – so a resident that had not set it
  recorded nothing, and the
  [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
  after it failed with a message about the competitive landscape rather
  than about the flag.
  [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
  now keeps what it needs when it is called, so there is nothing to
  arrange beforehand and no way to ask for an invasion run and not get
  one.

  What it keeps is the same field, at the same address – per (step,
  stage) – but in odelia’s own store/load channel rather than three
  solver hooks that odelia’s rewrite deleted. And it keeps the NUMBERS a
  replay evaluates rather than the environment holding them: the light
  interpolant’s knots, values and slopes, and the environment’s own ODE
  state. That is what makes an invasion sweep affordable – a replay
  costs less than the resident run it stands in (0.06 s against 0.07 s
  on a lifetime-30 FF16 stand), where copying whole environments per
  sub-step put the old cache at 6.8 GB and out of memory past ~10 years.

  ⚠️ **`SCM$environment_history` and `SCM$patch_step_history` were never
  on the R interface**, whatever the
  [\#362](https://github.com/traitecoevo/plant/issues/362)/#379 note
  below says: neither is in `RcppR6_classes.yml` on `develop`.
  `save_RK45_cache` is the one published name this removes, and its
  removal had gone unrecorded here until now.

- **An unknown trait name is now an error
  ([\#636](https://github.com/traitecoevo/plant/issues/636)).**
  [`generate_strategy()`](https://traitecoevo.github.io/plant/reference/generate_strategy.md)
  (and
  [`add_strategies()`](https://traitecoevo.github.io/plant/reference/add_strategies.md)
  /
  [`add_mutant()`](https://traitecoevo.github.io/plant/reference/add_strategies.md),
  which route through it) refuse a trait whose name is not a parameter
  of the model, naming the offenders and their nearest valid matches.

  It used to be silent, and not by dropping the name:
  `pars[["typo"]] <- x` APPENDS to a list, so the junk element reached
  the generated `Rcpp::as<*_Pars>`, which reads only the fields it
  knows. The strategy then built, solved and reported at the **default**
  value of the parameter the caller meant to vary, with nothing in the
  output to say so — a trait sweep running its whole length at one
  point.

  ⚠️ **A hyperpar’s own arguments are not traits.** `B_kl1`, `B_ks1`,
  `B_lf4` and the rest parameterise the trade-offs once, when the
  hyperpar is *built*; pass them to `make_FF16_hyperpar()`, not in a
  trait matrix. Naming one as a trait has never done anything, and now
  says so. `tests/testthat/test-ode-individual-runner.R` had been
  passing nine of them for years to no effect; removing them leaves that
  test’s strategy bit-identical, measured.

  ⚠️ **A trait the hyperpar consumes without assigning is still
  accepted.** FF16’s `narea` derives `a_p1`, `a_p2` and `r_l` and is not
  a parameter of any model, so a `pars`-only check would have rejected a
  sweep that works. Hyperpars declare such traits themselves through a
  new `input_traits` attribute
  (`attr(make_FF16_hyperpar(), "input_traits") == "narea"`). A
  **caller-supplied** hyperpar carrying no declaration gets the
  `pars`-only set, since nothing can know what an arbitrary closure
  reads — attach the attribute if yours consumes a non-parameter trait.

  Consumed traits are also no longer appended to `pars`, so a strategy
  no longer compares unequal to a default one over an element the model
  never reads.

  Known gap, unchanged here: top-level strategy fields are not traits.
  TF24f’s `k_acclim`, `psi_fd_step` and `use_ad_gradient` are real
  settable fields that the trait mechanism cannot reach, and naming one
  is now an error rather than silence — which is the honest report, not
  the fix.

- **Soil layers can have different widths
  ([\#626](https://github.com/traitecoevo/plant/issues/626)).** New
  `TF24_Environment$set_soil_layer_widths(widths)`, taking the WIDTH of
  each layer top down; `depth` becomes their total. Soil evaporation
  needs a very thin layer at the top of the profile, which a layer count
  cannot express. Width is the input, not depth, because “depth 0.3” is
  ambiguous between a top, a midpoint and a bottom while “width 0.3” is
  not.

  `set_soil_number_of_depths(n)` is unchanged, in signature and in
  arithmetic, and is still the way to ask for equal layers. Also newly
  exposed: `get_soil_layer_widths()`, `get_soil_depths()`,
  `get_soil_mid_depths()`, and a `soil_layer_width` element in
  `get_state()` (so
  [`tidy_env()`](https://traitecoevo.github.io/plant/reference/tidy_patch.md)
  reports it).

  Two R helpers: `soil_widths_graded(depth, n, top)` builds a geometric
  ladder from a thin surface layer, and
  `set_tf24_soil(env, widths, theta, ...)` sets geometry, per-layer
  parameters and water state in the one order that works.

  ⚠️ **Layers may not get thinner with depth** (equal is fine, so a
  uniform profile stays legal). Refining towards the surface is the
  standard and is what the thin layer is for; refining at depth has no
  counterpart in TF24 – a contrast in soil properties is per-layer
  *parameters* (`set_soil_parameters()`), not a thin layer, and TF24 has
  no water table – while it does reach a failure the model cannot
  absorb, driving the SCM size-density equations to overflow
  ([\#550](https://github.com/traitecoevo/plant/issues/550)). Sampled
  over the basal thickness it fails at 5, 3, 2.5, 2 and 1.5 cm, where
  all 18 profiles thickening with depth ran clean, including one with a
  5 mm surface layer. ⚠️ **Not a guarantee**: the blocked failures are
  ragged in the geometry (5 cm fails, 4 cm passes, 3-1.5 cm fail, 1 cm
  passes) and 46 of 48 sampled thinning profiles ran fine, so this
  removes a foot-gun rather than proving stability, and the underlying
  fragility is still
  [\#550](https://github.com/traitecoevo/plant/issues/550)’s.

  `old -> new`:

  - `env$depth <- x` -\> `env$set_soil_number_of_depths(n)` (equal
    layers spanning the new depth) or `env$set_soil_layer_widths(w)`.
    **`depth` is now read-only**: writing it rebuilt nothing, since only
    the geometry setters fill `z`/`z_mid`/ `dz`, so it silently left the
    old column in place.
  - `sum(theta) * env$depth / n` -\>
    `sum(theta * env$get_soil_layer_widths())`. `theta` is intensive, so
    storage needs the per-layer width; the two agree only for equal
    layers. Same for `results$env$soil_depth$soil_depth[[1]]` -\>
    `results$env$soil_layer_width$soil_layer_width`.

  **No default output moves.** `run_scm` on the default environment is
  bit-identical, and `scientific_version` is unchanged.

  ⚠️ **A thin surface layer is permitted and not policed. Two things it
  costs.** The water balance’s Jacobian diagonal is `K'(theta)/dz`, so a
  2 cm layer is 15x stiffer than the 0.3 m default (2.6e5 vs 1.8e4 yr^-1
  at 0.99\*theta_sat, a characteristic time of about two minutes). It
  bites only when the layer is wet, i.e. just after rain, which is when
  an evaporation layer matters; and below `dz ~ 2.6 mm` the stable step
  falls under `Control()$ode_step_size_min` and the controller cannot
  satisfy stability at all. Separately, **runoff is recalibrated**: the
  infiltration term keys off layer 0 alone through
  `(theta_0/theta_sat)^b_infil` with `b_infil = 8`, and a thin layer 0
  fills far faster, so annual runoff moved 13.4% -\> 20.4% under
  event-driven rainfall with no parameter changed. `a_infil`/`b_infil`
  were calibrated against a 30 cm surface layer. Both are in the design
  note
  ([`plan-626-soil-layer-widths.md`](https://github.com/traitecoevo/plant/blob/f406b6d864f5a68b97c5acc68f6bcf44fb05cda6/notes/plan-626-soil-layer-widths.md),
  since retired) and in `soil_widths_graded()`’s help.

  Soil evaporation itself is **out of scope**:
  [\#626](https://github.com/traitecoevo/plant/issues/626) is the
  enabling geometry change. The follow-up needs the infiltration
  re-keying above, step control for a thin wet layer, an upward
  capillary flux, and the evaporation sink.

- **phylloptim 0.7.0 -\> 0.8.0.** Bumped deliberately, which is what the
  `==` pin below exists to force. 0.8.0 (traitecoevo/phylloptim#133)
  reports the seated curve’s `lambda_emergent` through `leaf_solve()`
  and fixes a stale `lambda_emergent_` after the two terminal exits on a
  reused `Leaf`.

  **Inert for plant, and by construction rather than by luck:** the
  header diff is 24 lines, being one element appended to
  `operating_point_values()` and two `lambda_emergent_ = NA` writes.
  plant reads neither that vector nor that member. Verified anyway —
  suite unchanged at 2985 pass, and the scenario scorecard’s
  `offspring_production` bit-identical across all 8 scenarios against
  the same plant source built on 0.7.0.

  ⚠️ Newly available and **not** yet used here: `lambda_emergent` is the
  seated curve’s own `(dC/dpsi)/(dE/dpsi)`, where
  `marginal_cost_water()` is TF24’s price whatever curve ran. On
  `TF24_floor` the two differ by the price floor (32996 vs 82996 at
  `lambda_o = 5e4`), so anything reporting a marginal cost of water from
  this model wants the emergent one.

- **TF24’s leaf parameters carry phylloptim’s names
  ([\#634](https://github.com/traitecoevo/plant/issues/634)).**
  `TF24_Pars` renamed: `p_50 -> stem_P50`, `c -> stem_c`, `b -> stem_b`,
  `beta2 -> TF24_beta2`, `g1_TF24 -> TF24_cost_scale`.
  [`Leaf()`](https://traitecoevo.github.io/plant/reference/Leaf.md)’s
  arguments move with them, and `root_p_50 -> root_P50`. Same values,
  same equations: the model-version snapshot changes names only, with
  **no value moved** on either TF24 or TF24f.

  ⚠️ **`g1_TF24` was never a stomatal slope.** It is the TF24 hydraulic
  *cost scale*, handed to
  [`Leaf()`](https://traitecoevo.github.io/plant/reference/Leaf.md)
  positionally, while the leaf separately has a real Medlyn `g1`. One
  name per quantity, spelled the same on both sides, is what makes the
  hand-over in `prepare_strategy()` checkable by eye.

  `TF24_hyperpar` emits the new names, so anything reading
  `ret[, "g1_TF24"]` or `ret[, "p_50"]` needs updating. `stem_b` and
  `psi_crit` are TF24_hyperpar’s *reporting* copies – phylloptim derives
  its own from `(stem_P50, stem_c)` – so setting either does not change
  the curve. `root_b` keeps its name: it is the Weibull *scale*, a
  different quantity from `root_P50 = root_b*(ln 2)^(1/root_c)`, and
  plant still converts at hand-over.

- **`TF24_Pars` gains `TF24_floor_lambda_o`
  ([\#634](https://github.com/traitecoevo/plant/issues/634)), defaulting
  to 0.** TF24 and TF24f are now seated on phylloptim’s `TF24_floor`
  cost curve, and this is its one parameter: the price of water as
  transpiration goes to zero, in `umol C (kg H2O)^-1`.

  Every conductance-loss cost – TF24’s included – prices water at zero
  as `E` goes to zero, since no conductivity is lost when nothing flows,
  so water is free precisely when it is abundant. `TF24_floor` splits
  the cost into a part depending on potential alone and a part linear in
  the flux, `Theta(E) = Theta~(psi) + lambda_o*E`, with `Theta~` being
  TF24’s own cost at TF24’s own traits. **TF24 is `TF24_floor` at
  `lambda_o = 0` at identical parameter values**, so “is TF24 missing a
  price of water?” is a one-restriction question.

  **Nothing moves at the default.** phylloptim asserts the reduction
  bit-for-bit rather than to a tolerance, and plant’s whole suite passes
  with every pinned baseline unchanged. `scientific_version` is
  deliberately **not** bumped: no equation and no default output
  changes.

  A new aux, **`shadow_cost`**, is reported beside `profit` – so
  `aux_size` goes 11 -\> 12 (12 -\> 13 with `collect_all_auxiliary`). It
  is `lambda_o * E` on this curve and exactly 0.0 on the other seven,
  and zero on another curve means “this curve does not separate the
  two”, not “this curve’s cost is all realised carbon”.

  ⚠️ **The price is a shadow price, not a cost, and growth is billed on
  `profit + shadow_cost`.** `profit` is the *objective* and deducts both
  terms; `Theta~` is carbon actually forgone, while `lambda_o` is the
  value of water in its best alternative use, and paying it loses no
  carbon. Growing on the objective would tax the plant by carbon it
  never spent – measured on a 5 m plant at PPFD 1800 and theta 0.25, the
  objective understates the carbon kept by 2.3% at `lambda_o = 1e4`,
  9.4% at 5e4, 15.4% at 1e5 and 22.6% at 2e5.

  Its scale is set by the leaf, not chosen freely: phylloptim’s own
  marginal cost of water runs ~9e4 to 3e5 in these units at its
  defaults, so a value far outside that band pins the optimum against a
  bracket bound.

- **`phylloptim` and `odelia` are pinned with `==`, not `>=`
  ([\#634](https://github.com/traitecoevo/plant/issues/634)).**
  `LinkingTo: odelia (== 0.3.1), phylloptim (== 0.8.0)`. plant’s
  regression baselines are bit-exact and both packages are compiled
  *into* plant, so under `>=` a later upstream release silently changes
  plant’s arithmetic and the first sign is a red baseline with no local
  change to explain it – a bisect across two repositories. Under `==`
  the same upgrade fails at install time, naming the version, before
  anything is built. Upgrading is then a deliberate act: bump the pin,
  rebuild, read the baseline diff, record it.

- **Migrated to phylloptim 0.6.0 and odelia 0.3.1
  ([\#622](https://github.com/traitecoevo/plant/issues/622)).**
  [`Leaf()`](https://traitecoevo.github.io/plant/reference/Leaf.md) now
  takes `p_50` and `root_p_50` instead of `b`/`psi_crit` and
  `root_b`/`root_psi_crit`: phylloptim parameterises both vulnerability
  curves on P50 and derives the rest.

  ⚠️ **`b` is not `p_50`.** They are different quantities, both in MPa,
  so swapping them compiles, runs, and silently describes a curve
  1.1465x too wide at TF24’s defaults. Migration: pass `p_50` directly
  where plant already has it; convert a literal `b` with
  `p_50 = b * (log(2))^(1 / c)`. Verified – handing over `(p_50, c)`
  reproduces plant’s `b`, `psi_crit`, `root_b` and `root_psi_crit` bit
  for bit.

  Also: `optimise_psi_stem_TF()` / `optimise_psi_stem_Sperry()` -\>
  configure then solve, `l$set_model("TF24", "stem")` followed by
  `l$optimise()`; `hydraulic_cost_Sperry()` removed;
  `profit_psi_stem_Sperry()` is ProfitMax underneath;
  `lambda_analytical_` removed. `psi_crit` and `stem_b` are newly
  readable, since they are now derived rather than supplied.

  **TF24 output moves by +0.36%** (net reproduction 3.671011e-25 -\>
  3.684168e-25 on the reference run; 1055 -\> 1065 ODE steps). Bisected
  to one upstream constant: `kg_to_mol_h2o` changed from a hard-coded
  `55.4939` to `1/molar_mass_h2o = 55.509298`, +2.77e-4 relative. It
  enters the E -\> g_sc conversion, so stomatal conductance carries
  exactly that shift and ci, assimilation and profit follow; the
  demographic integration amplifies it. The new value is the more
  accurate one (water’s molar mass is 0.018015 kg/mol). odelia 0.2.1 -\>
  0.3.1 and every pre-#126 phylloptim commit were measured inert.

  FF16 and K93 are untouched. `scientific_version` was deliberately
  **not** bumped, so archived TF24 results from before this change carry
  the same `TF24@v8` tag despite differing by ~0.36%.

- **A finite-difference arm that crosses the feasible boundary now
  refuses.** Requires the matching phylloptim. The leaf’s environment
  rows are taken at a frozen collar, and the entry point they went
  through clamped that collar into whatever interval the PERTURBED state
  had – so at a pinned operating point, where the collar sits about a
  millionth of the interval’s width off the wet bound and a 1e-3 trait
  step moves that bound two orders further, one arm answered about a
  different collar. No migration: the affected metrics were returning a
  number and now report `refused` with the collar named. Measured at
  psi_soil 5.0, `dprofit/droot_b` came back as 184.699 where the same
  difference well inside the interval reads 0.0056.

- **The dry pin is reported by its arm, and the inverted interval by its
  own name.** Requires the matching phylloptim. Migration for anyone
  matching on the kind a refusal message names:

  - `"pinned-dry"` -\> `"pinned-dry-root-crit"` or
    `"pinned-dry-root-psi-crit"`
  - `"hydraulic-shutdown"` -\> unchanged, except the inverted-interval
    exit, which is now `"infeasible-bracket"`

  The two dry arms are different functions of the inputs – the stem’s
  continuity root is a search result, the root’s own critical potential
  is a registered constant – so a consumer forming the bound’s row needs
  to know which bound. Measured: at shipped defaults every dry pin is on
  the root-crit arm.

- **[`stand_gradient()`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)’s
  columns are partial derivatives, and `hyperpar =` gives the trait
  derivative.** Each column is the derivative with every other parameter
  held fixed, including those a hyperparameter function derives from the
  trait. `TF24_hyperpar` sets `k_l`, `r_l` and `nmass_l` from `lma`, so
  `gradient[, "1.lma"]` was 2.4 to 3.4 times a finite difference of
  `lma` through
  [`add_strategies()`](https://traitecoevo.github.io/plant/reference/add_strategies.md)
  on a 3-year stand.
  `stand_gradient(scm, traits = "1.lma", hyperpar = TF24_hyperpar)`
  returns the total instead, agreeing with that difference to 1e-4 or
  better. It also returns `$jacobian`, the derivative of each derived
  parameter. Pass the function the stand was built with, because a run
  does not record it. Without `hyperpar`, results are unchanged.

- **Growth is billed on the carbon kept again, and an infeasible leaf
  solve is a rejected step again.** Both regressed when TF24’s model
  moved into its templated header. `net_mass_production_dt` adds
  `leaf.shadow_cost()` back to the objective, as it did before; without
  it, growth at a non-zero `TF24_floor_lambda_o` was taxed 2.3% to 22.6%
  for carbon never spent, and the gradient’s active path carries the
  same term. Both TF24 and TF24f `solve_leaf` once more translate
  phylloptim’s `infeasible_error` into odelia’s domain error
  ([\#608](https://github.com/traitecoevo/plant/issues/608)), so the
  stepper shrinks and retries instead of ending the run. Both are
  bit-neutral at the default price and on any feasible solve.

- **The census trait gradient says why a metric has no numbers, instead
  of raising.** A refusal used to escape to the R prompt as an error,
  with nothing a caller could inspect and no way to keep the metrics
  that did answer. Migration:

  - `census_trait_gradient_tf24(scm, m)` (a list of numeric rows) -\>
    `census_trait_gradient_tf24(scm, m)$gradient` for the same rows
  - `census_trait_gradient_split_tf24(scm, splits)` -\>
    `census_trait_gradient_split_tf24(scm, splits)$gradient`
  - `stand_gradient(scm)` gains `$refusal`; `$gradient` is unchanged in
    shape and meaning

  Both C++ entry points now return `list(gradient, refusal)`. `refusal`
  carries one entry per metric – the reason, and the species it was
  found on – or `NULL` where the metric answered.

  **A refused metric’s whole gradient row is `NaN`.** Refusal is
  metric-level: a sum has no defined value with an undefined term, so no
  localisation within a metric is available. Metrics are independent of
  one another.

- **`Leaf$set_physiology()` takes `root_network`, not
  `root_carbon_per_leaf_area`, and
  [`Leaf()`](https://traitecoevo.github.io/plant/reference/Leaf.md) no
  longer takes `beta_R_H` or `beta_R_V`.** Requires phylloptim \>= 0.2.0
  (phylloptim [\#33](https://github.com/traitecoevo/plant/issues/33)).
  Migration:
  `l$set_physiology(root_carbon_per_leaf_area = x, ..., soil_depth = d, ...)`
  -\>
  `l$set_physiology(root_network = phylloptim::root_network_from_carbon(x, soil_depth = d, beta_R_H = ..., beta_R_V = ...), ..., soil_depth = d, ...)`;
  drop `beta_R_H`/`beta_R_V` from
  [`Leaf()`](https://traitecoevo.github.io/plant/reference/Leaf.md)
  calls. `RootNetwork()` builds a network from resistances directly, for
  a caller who has those rather than a carbon profile.

  The leaf’s supply solve reads two vectors – `r_R_H_min` and
  `r_R_V_sum` – and nothing in it touches root carbon, the 1/3 : 2/3
  root split, the layer thickness or either `beta_R_*` constant. Those
  are a root-ARCHITECTURE model, which is now `TF24_Strategy`’s:
  `beta_R_H` and `beta_R_V` are still TF24 parameters at the same
  values, and `net_mass_production_dt` calls
  [`phylloptim::root_network_from_carbon`](https://rdrr.io/pkg/phylloptim/man/root_network_from_carbon.html)
  into a strategy member before each `set_physiology`. Same move
  `leaf_specific_conductance_max` already made – plant computes `kmax`
  from height and passes a scalar, because which
  conductance-versus-height model is in force is not the leaf’s
  business.

  **No TF24 results change.** Verified bit-identical over 18 operating
  points (6 heights x 3 soil-moisture profiles) x 26 states, rates and
  auxiliaries, against `develop`; phylloptim’s own 288-point golden file
  is bit-identical too. `scientific_version` is therefore unchanged.

- **A census gradient’s trait columns are named per species: `"lma"` -\>
  `"1.lma"`.** Migration:

  - `colnames(stand_gradient(scm)$gradient)` -\> same, now
    `"<species>.<parameter>"`
  - `stand_gradient(scm, traits = "lma")` -\>
    `stand_gradient(scm, traits = "1.lma")`
  - `census_trait_names_tf24(scm)` -\> same, now prefixed
  - `g$gradient[, "lma"]` -\> `g$gradient[, "1.lma"]`, or
    `g$gradient[, sub("^[0-9]+\\.", "", colnames(g$gradient)) == "lma"]`
    for every species’ column

  Concatenating each species’ parameter names with no prefix gave
  `S * P` columns with every name repeated `S` times. Character indexing
  resolves a name to its *first* match, so a multi-species gradient
  silently returned **species one’s column** for every named parameter,
  and the unknown-parameter check could not see it because the name was
  present. A bare name now refuses, naming the convention. The prefix is
  applied at every species count, including one, so a single-species
  caller is not written against a shape that changes when a second
  species arrives. Found by asserting the columns are unique; it was
  live in three of this suite’s own checks, one of which was comparing a
  quantity summed over both species against species one’s column.

- **No trait is refused by name any more.** Migration: none mechanical,
  but the *behaviour* changed and a caller relying on a by-name refusal
  will now get an answer. Thirteen traits the leaf supplied no
  derivative for are now supplied, and eleven of them come back live.
  `psi_crit` and `root_psi_crit` are the other two, and they are not
  columns at all: each is derived from its curve’s `(P50, c)` pair,
  which `phylloptim` derives for itself, so setting one reaches no
  equation. Both are listed in `TF24_Pars::undifferentiable`, which
  means asking for one errors rather than returning a zero –
  `census_undifferentiable_tf24()` reports the list and the reason
  beside each name. What remains of the refusal mechanism is
  metric-level, reported through
  [`stand_gradient()`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)’s
  `refusal` and reduced by
  [`stand_gradient_refused()`](https://traitecoevo.github.io/plant/reference/stand_gradient_refused.md).

- **`run_stochastic_collect()`’s environment field is `env`, not
  `light_env`.** Migration: `out$light_env -> out$env`. The old name was
  never produced by anything — `StochasticPatch::r_get_state()` had its
  environment leg commented out and the collector asked for a name that
  did not exist — so every element of that field was `NULL` and nothing
  can have depended on its contents. Code that tests for the name, or
  indexes the collected list positionally, needs updating. `env` is what
  the patch reports and what `run_scm()`’s collected output already
  calls it. See the corresponding entry under Minor changes.

- **`TF24_Environment`’s `atm_kpa` driver now defaults to 101.3 kPa, not
  100.5.** `scientific_version` for TF24 goes 7 -\> 8, TF24f 7.1 -\>
  8.1. Migration: none required, but read this if you have TF24 results
  on disk.

  - The leaf model’s ppm -\> Pa conversion was the hard-coded constant
    `0.1013`, which is 101.3 kPa in disguise (`1e-6 * 101300 Pa`). The
    driver said 100.5, so the model’s conductance side responded to
    100.5 while Gamma\*, Kc, Ko, Km and the ci root-find bounds silently
    assumed 101.3. Deriving the conversion from `atm_kpa` (phylloptim
    [\#15](https://github.com/traitecoevo/plant/issues/15)) made the
    model self-consistent and turned that disagreement into a **+2.4%**
    shift in output.
  - 100.5 came from `34d46ac2`
    ([\#446](https://github.com/traitecoevo/plant/issues/446)), an
    interface refactor that does not mention atmospheric pressure, with
    no recorded rationale, while every leaf-level test used 101.3.
    Pinning the driver to the value the rest of the model already
    assumed reduces the **net** movement of this whole branch to
    **-0.20%**, and restores every pinned baseline to develop’s own
    values – including the seeded stochastic TF24 counts, which match
    exactly. (Those counts were subsequently re-derived when the
    stochastic arrival schedule started scaling with patch area — see
    Minor changes — so the file no longer shows the matching values. The
    equivalence that was established here still holds; it is just no
    longer the thing the test pins.)
  - `atm_kpa` remains a driver: set it per site if you are modelling
    altitude. `env$extrinsic_drivers_set_constant("atm_kpa", <kPa>)`.

- **The collar bracket is now clamped to `root_psi_crit`** (phylloptim
  [\#24](https://github.com/traitecoevo/plant/issues/24),
  [\#584](https://github.com/traitecoevo/plant/issues/584)).
  `scientific_version` for TF24 goes 6 -\> 7, TF24f 6.1 -\> 7.1. The
  clamp compared a magnitude against a signed potential, so it could
  never bind and the solver optimised over a root-collar potential the
  root system cannot supply. The window is **1.2 MPa wide at the
  defaults** (`psi_crit` 7.0855 vs `root_psi_crit` 5.8703), so
  water-limited runs change; no mesic run does, and the standard SCM
  scenario is bit-identical. No migration: no name or signature changes.

- **Water potential now has one representation everywhere: positive
  magnitudes in MPa** (phylloptim
  [\#25](https://github.com/traitecoevo/plant/issues/25)).
  `scientific_version` for TF24 goes 5 -\> 6, TF24f 5.1 -\> 6.1.
  Migration:

  - `leaf$root_collar_psi_` -\> `leaf$opt_root_psi_`, **and its sign
    flips**: it is now the positive magnitude. Renamed rather than
    reused deliberately, so an old script gets an error instead of
    quietly reading the wrong sign.
  - the **`opt_root_psi` aux changes sign** for the same reason, and now
    agrees with TF24f’s `opt_root_psi_state`, which always held the
    magnitude. Before, the aux reported the signed potential while the
    state was negated back from it — an inconsistency in plant’s own
    outputs. Any stored output or plot that negated the aux must stop
    doing so.
  - `l$E_from_Soil_to_Root_Collar(collar, psi_soil)`,
    `l$find_root_psi(...)`, `l$find_psi_stem_from_psi_root(...)`,
    `l$dE_from_soil_dpsi_collar(...)` and
    `l$transpiration_to_psi_stem(E, psi_upstream)` keep their signatures
    but now take **positive magnitudes**, and the bracket ends of
    `find_root_psi` swap (wettest layer first, `psi_crit` second).
    Passing the old signed values raises an error rather than returning
    a wrong number — the leaf package validates it.
  - outputs move by about **-3.2e-4 relative** (one-species SCM
    offspring production 83.9026 -\> 83.8761). Not an equation change:
    the rewrite is exactly sign-symmetric, but boost’s TOMS748 iterates
    depend on the bracket’s orientation, and the SCM amplifies the
    resulting 1-3 ULP. Every pinned test value and the exact stochastic
    TF24 counts pass unchanged.

- The TF24 leaf gas-exchange and hydraulics model now comes from the
  standalone header-only
  [`phylloptim`](https://github.com/traitecoevo/phylloptim) package
  instead of a copy in this repo (phylloptim
  [\#9](https://github.com/traitecoevo/plant/issues/9)).
  [`plant::Leaf`](https://traitecoevo.github.io/plant/reference/Leaf.md)
  is an alias for
  [`phylloptim::Leaf`](https://rdrr.io/pkg/phylloptim/man/Leaf.html), so
  C++ consumers that `#include <plant/leaf_model.h>` and read public
  `Leaf` members keep compiling unchanged. **`scientific_version` for
  TF24 goes 4 -\> 5 and TF24f 4.1 -\> 5.1: TF24 output moves by about
  +2.4%** — see `tf24_strategy.h` for the measurement and its
  attribution. Migration:

  - `l$set_physiology(area_leaf =, mass_root_prop =, rho =, a_bio =, PPFD =, psi_soil =, soil_depth =, leaf_specific_conductance_max =, atm_vpd =, ca =, sapwood_volume_per_leaf_area =, leaf_temp =, atm_o2_kpa =, atm_kpa =)`
    -\>
    `l$set_physiology(root_carbon_per_leaf_area =, PPFD =, psi_soil =, soil_depth =, leaf_specific_conductance_max =, atm_vpd =, ca =, leaf_temp =, atm_o2_kpa =, atm_kpa =)`.
    **This is a semantic change, not just a rename:** `area_leaf`,
    `rho`, `a_bio` and `sapwood_volume_per_leaf_area` were dead stores
    and are gone, and `root_carbon_per_leaf_area` is the old
    `mass_root_prop` **divided by `area_leaf`**. The leaf is purely
    intensive now; uptake is exactly homogeneous in that ratio, so
    passing the old absolute carbon silently gives a root system too
    weak by a factor of `1/area_leaf`.
  - `l$area_leaf_`, `l$rho_`, `l$a_bio_`,
    `l$sapwood_volume_per_leaf_area_` (removed) -\> no equivalent; all
    four were assigned and never read.
  - `plant::umol_per_mol_to_Pa` (C++, removed) -\>
    `Leaf::umol_per_mol_to_Pa_`, now derived per call from `atm_kpa`
    rather than hard-coded at 0.1013.
  - `l$initialize_integrator(rule, tol)` keeps its name but now sets the
    tolerance of the leaf package’s header-only adaptive Simpson
    quadrature rather than configuring plant’s compiled QAG; only
    `transpiration_full_integration`, a spline-fidelity diagnostic, was
    ever affected.
  - Requires **odelia at master** (commit `d8235d1` or later), not just
    the `>= 0.2.0` in DESCRIPTION: `Patch::ode_rates` is non-const since
    [\#585](https://github.com/traitecoevo/plant/issues/585) and odelia
    0.2.0’s `r_ode_rates` takes the system by `const&`. plant’s
    `develop` does not compile against 0.2.0 either — this is not new
    here, but it will bite anyone building from a released odelia.

- Penman-Monteith leaf energy balance added to TF24/TF24f behind an
  opt-in gate, **default off**
  ([\#523](https://github.com/traitecoevo/plant/issues/523)). With the
  gate off, runtime behaviour and outputs are bit-identical to before
  (verified against leaf-level and SCM baselines) and
  `scientific_version` is unchanged — but the change adds fields to the
  R-facing `TF24_Pars` and a new environment driver, so any snapshot /
  round-trip test that encodes the full TF24 parameter set or driver
  list will see new entries. Migration:

  - `TF24_Pars` gains two fields (default off / inert):
    `pars$use_energy_balance` (0 = off = today’s `Tleaf = Tair`;
    non-zero = on) and `pars$d` (characteristic leaf dimension, m, for
    the aerodynamic resistance). No action needed unless you assert the
    exact `pars` field set.
  - `TF24_Environment` gains a `wind_speed` extrinsic driver (default
    `2.0` m s⁻¹), set like any other driver:
    `env$extrinsic_drivers_set_constant("wind_speed", U0)` /
    `env$extrinsic_drivers_set_variable("wind_speed", x =, y =)`.
  - The `Leaf` submodel exposes `use_energy_balance_`, `d_`,
    `wind_speed_` (settable) and `Tair_`/`Rn_`/`ra_` (readable) for
    leaf-level experimentation.
  - To enable: set `pars$use_energy_balance <- 1` (and optionally
    `pars$d`, the `wind_speed` driver) before running; leaf temperature
    is then solved from the energy balance and fed to the Farquhar
    temperature scaling.

- Strategy biological parameters are now stored in a nested `pars`
  sub-object rather than as flat fields on the strategy
  ([\#410](https://github.com/traitecoevo/plant/issues/410)). This
  applies to every strategy type (`FF16_Strategy`, `K93_Strategy`,
  `TF24_Strategy`). Migration — read/write any biological parameter
  through `$pars`:

  - `s$lma` -\> `s$pars$lma`
  - `s$rho` -\> `s$pars$rho`
  - `s$hmat` -\> `s$pars$hmat`
  - `s$eta` -\> `s$pars$eta`
  - `s$k_I` -\> `s$pars$k_I`
  - `s$S_D` -\> `s$pars$S_D`
  - …and likewise for every other strategy parameter (all FF16/TF24
    allometry, production, mortality and hydraulic parameters; all K93
    `b_*`/`c_*`/`d_*` and `height_0`). Construction by flat field also
    moves under `pars`: `FF16_Strategy(lma = 0.1)` -\>
    `s <- FF16_Strategy(); s$pars$lma <- 0.1` (or build from traits via
    [`add_strategies()`](https://traitecoevo.github.io/plant/reference/add_strategies.md)).
  - Top-level strategy fields are unchanged: `control`, `birth_rate_x`,
    `birth_rate_y`, `is_variable_birth_rate`, `collect_all_auxiliary`.
  - A `<Strategy>_Pars` constructor is exported per strategy
    ([`FF16_Pars()`](https://traitecoevo.github.io/plant/reference/FF16_Pars.md),
    [`K93_Pars()`](https://traitecoevo.github.io/plant/reference/K93_Pars.md),
    [`TF24_Pars()`](https://traitecoevo.github.io/plant/reference/TF24_Pars.md)).

- The trait -\> strategy interface was renamed to be clearer and
  pipe-friendly, with the `Parameters` object now the first argument
  ([\#410](https://github.com/traitecoevo/plant/issues/410)). The old
  names remain as deprecated shims for one release. Migration:

  - `expand_parameters(traits, p, hyperpar, birth_rate_list =, keep_existing_strategies =)`
    -\>
    `add_strategies(p, traits, hyperpar =, birth_rate =, keep_existing =)`
  - `mutant_parameters(traits, p, …)` -\> `add_mutant(p, traits, …)`
  - `strategy_list(traits, p, hyperpar, birth_rate_list)` -\>
    `generate_strategy(p, traits, hyperpar =, birth_rate =)`
  - argument `birth_rate_list` -\> `birth_rate`;
    `keep_existing_strategies` -\> `keep_existing`.

- SCM cohort-refinement now happens entirely in C++, and the R interface
  is consolidated onto a single `run_scm()`. `run_scm_collect()`,
  `run_scm_error()` and `build_schedule()` have been removed
  ([\#408](https://github.com/traitecoevo/plant/issues/408),
  [\#459](https://github.com/traitecoevo/plant/issues/459),
  [\#462](https://github.com/traitecoevo/plant/issues/462)). Migration:

  - `build_schedule(p, …)` -\>
    `scm <- run_scm(p, …, refine_schedule = TRUE)`, then read the
    refined parameters as `scm$parameters`. The former
    `attr(p_new, "offspring_production")` side-channel is now
    `scm$offspring_production` (since
    [\#460](https://github.com/traitecoevo/plant/issues/460),
    `scm$patch$offspring_production`).
  - `run_scm_collect(p, …)` -\> `run_scm(p, …, collect = TRUE)`
  - `run_scm_error(p, …)` -\> set `scm$collect_errors <- TRUE` then read
    `scm$combined_node_errors`

- **`run_scm()`’s fifth positional argument changed meaning**, which a
  positional call cannot notice. The signature is
  `run_scm(p, env, ctrl, refine_schedule, collect, record_trajectory, events)`;
  where `use_ode_times` used to sit, `record_trajectory` now does. They
  are not the same request – `use_ode_times` REPLAYED a recorded
  schedule, while `record_trajectory` asks the run to KEEP its state at
  every accepted step, which is what
  [`stand_gradient()`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)
  sweeps. Migration:

  - `run_scm(p, env, ctrl, use_ode_times = TRUE)` -\> take
    `scm$ode_times` and `scm$ode_step_sizes` off the run that produced
    them onto `p`, and run again. A schedule carrying both repeats the
    run exactly; times alone step TO each time and leave the sub-steps
    to the controller. ⚠️ **Not
    [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)**,
    which this migration used to name: that replays a resident’s FIELD
    for an invader, where `use_ode_times` replayed a resident’s own
    SCHEDULE for itself.
  - a positional fifth argument -\> name it, and check which of the two
    you meant

- Numeric `Control` defaults are now set in the C++
  [`Control()`](https://traitecoevo.github.io/plant/reference/Control.md)
  constructor (the pragmatic “fast” settings), and the two R preset
  helpers were removed
  ([\#463](https://github.com/traitecoevo/plant/issues/463)). Raw
  [`Control()`](https://traitecoevo.github.io/plant/reference/Control.md)
  now means **fast**, not accurate. Migration:

  - `fast_control()` -\>
    [`Control()`](https://traitecoevo.github.io/plant/reference/Control.md)
    (or its lowercase alias
    [`control()`](https://traitecoevo.github.io/plant/reference/control_presets.md))
  - `scm_base_control()` -\>
    [`Control()`](https://traitecoevo.github.io/plant/reference/Control.md)
    /
    [`control()`](https://traitecoevo.github.io/plant/reference/control_presets.md)
  - for the old tight-tolerance behaviour -\>
    [`control_accurate()`](https://traitecoevo.github.io/plant/reference/control_presets.md)
  - `scm_base_parameters()` is unaffected (it builds a `Parameters`, not
    a `Control`).

- Removed the TF24/TF24f parameter `hk_s` from the public interface and
  from the `Leaf` constructor; hydraulic cost now depends on `g1_TF24`,
  `beta2`, and the vulnerability curve terms only. Migration:

  - `TF24_Strategy()$pars$hk_s` -\> removed (no equivalent)
  - `TF24f_Strategy()$pars$hk_s` -\> removed (no equivalent)
  - `make_TF24_hyperpar(..., B_hks1 =, B_hks2 =)` -\> adjust `g1_TF24` ~
    `rho` scaling (new; no `hk_s` equivalent)
  - `make_TF24f_hyperpar(..., B_hks1 =, B_hks2 =)` -\> adjust `g1_TF24`
    ~ `rho` scaling (new; no `hk_s` equivalent)
  - `Leaf(..., hk_s =)` -\> remove `hk_s` argument

- The ODE solver and interpolator core were spun out into the standalone
  [odelia](https://github.com/traitecoevo/odelia) package, which plant
  now depends on
  ([\#456](https://github.com/traitecoevo/plant/issues/456),
  [\#464](https://github.com/traitecoevo/plant/issues/464)). Plant’s
  internal solver/interpolator headers
  (`inst/include/plant/ode_solver/*`, `interpolator.*`, `tk_spline.*`)
  were removed in favour of `odelia::ode::Solver` /
  `odelia/interpolator.hpp`. Migration: code that linked against plant’s
  C++ numerics headers, or used the old `OdeRunner`/interpolator R6
  types directly, must switch to odelia. Pure-R callers of `run_scm()` /
  `run_stochastic()` are unaffected.

The following earlier changes (since the 2.0.0 release) are also
breaking and were not previously recorded here:

- All fitness/equilibrium functionality was removed from plant; it now
  lives in the separate `regnans` package
  ([\#388](https://github.com/traitecoevo/plant/issues/388)). Removed
  `fitness_landscape()`, `solve_max_fitness()`, `viable_fitness()`,
  `fundamental_fitness()`, `assembly_parameters()`,
  `equilibrium_birth_rate()` and the `equilibrium_*`
  parameters/controls.

- The `Environment` object was removed from `Parameters`; pass it
  directly as the `env` argument to run functions, e.g.
  `run_scm(p, env = Environment("FF16"))`
  ([\#315](https://github.com/traitecoevo/plant/issues/315)). Likewise
  `Control` was removed from `Parameters` and is passed as the `ctrl`
  argument ([\#314](https://github.com/traitecoevo/plant/issues/314)).

- SCM & environment interface simplified
  ([\#446](https://github.com/traitecoevo/plant/issues/446)):
  environment construction is now the single `Environment("FF16")`
  constructor — removed `make_environment()`, `FF16_make_environment()`,
  `FF16_fixed_environment()`, `test_environment()`, and the helpers
  `scm_patch()`, `make_scm_integrate()`, `scm_state()`,
  `patch_to_internals()`, `scm_to_internals()`,
  `species_to_internals()`, `first()`, `last()`, `modify_list()`. State
  collection moved to C++ and `tidy_patch` runs by default.

- Node/Species/SCM competition methods renamed
  ([\#448](https://github.com/traitecoevo/plant/issues/448)):

  - `Species$competition_effects` -\>
    `Species$compute_competition_effect_by_nodes`
  - `Species$competition_effects_error` -\>
    `Species$compute_competition_effect_by_nodes_error`
  - `SCM$competition_effect_error` -\>
    `SCM$compute_competition_effect_error_by_node_for_species_i`
  - the `Node$competition_effect` getter was removed.

- The exported-function surface was reduced
  ([\#420](https://github.com/traitecoevo/plant/issues/420)): the
  per-model R6 generators (`FF16_*`, `K93_*`, `TF24_*`
  `Node`/`Patch`/`SCM`/`Species`/`Stochastic*`) and many utilities
  (`Internals`, `OdeControl`, `bounds`, `check_bounds`, `clamp_domain`,
  `nlsolve`, `splinefun_log`/`splinefun_loglog`, `strategy`,
  `strategy_default`, `validate`, …) are no longer exported. Rename:
  `make_transparent()` -\>
  [`util_colour_set_opacity()`](https://traitecoevo.github.io/plant/reference/util_colour_set_opacity.md).

- The `Cohort` class/concept was renamed `Node` throughout — classes,
  methods, filenames, and R-side `coh` variables
  ([\#335](https://github.com/traitecoevo/plant/issues/335)).

- “Seed rain” terminology renamed for clarity
  ([\#297](https://github.com/traitecoevo/plant/issues/297)):

  - `seed_rain[_in]` -\> `birth_rate`
  - `seed_rain[_out]` -\> `net_reproduction_ratio` /
    `offspring_production`
  - `add_seeds()` -\> `introduce_new_cohort()`

- Canopy/light renamed and generalised
  ([\#384](https://github.com/traitecoevo/plant/issues/384)): the
  `canopy` class became `Resource_spline` (`canopy.h` -\>
  `resource_spline.h`); `compute_canopy` -\>
  `light_availability$compute_environment`; `canopy_light_*` controls
  -\> `light_availability_spline_*`; `get_canopy_at_height()` /
  `canopy_openness()` -\> `get_value_at_height()`. The standalone
  `assimilation` class and its adaptive-integration options were
  removed.

- Extrinsic-driver API reworked
  ([\#340](https://github.com/traitecoevo/plant/issues/340)): per-driver
  `Environment` methods replaced by an `ExtrinsicDrivers` object at
  `env$extrinsic_drivers`, with `evaluate("rainfall", t)` /
  `evaluate_range("rainfall", c(...))`.

- ODE-stepper methods renamed
  ([\#413](https://github.com/traitecoevo/plant/issues/413)):
  `advance()` -\> `advance_adaptive()`; `node_schedule_ode_times()` -\>
  `ode_times()`. The corresponding `Parameters` field was also renamed:
  `p$node_schedule_ode_times` -\> `p$ode_times`.

- Growth-optimisation routine generalised
  ([\#382](https://github.com/traitecoevo/plant/issues/382)):
  `FF16_solve_max_size_growth_rate_at_height()` -\>
  [`optimise_individual_rate_at_size_by_trait()`](https://traitecoevo.github.io/plant/reference/optimise_individual_rate_at_size_by_trait.md)
  (new `size` / `size_name` args), with a height wrapper
  `optimise_individual_rate_at_height_by_trait()`.

- Removed the `FF16w` strategy, superseded by TF24 (`FF16w` -\> `TF24`)
  ([\#438](https://github.com/traitecoevo/plant/issues/438)), and the
  `FF16r` strategy
  ([\#439](https://github.com/traitecoevo/plant/issues/439)); removed
  the experimental soil component from `FF16`
  ([\#441](https://github.com/traitecoevo/plant/issues/441)).

- Replaced the Leaf cost parameter `g1_TF24` with the Medlyn
  stomatal-conductance parameters `g0` (default 0.022) and `g1` (default
  2.57) on the TF24 `Leaf`
  ([\#450](https://github.com/traitecoevo/plant/issues/450),
  [\#451](https://github.com/traitecoevo/plant/issues/451)).

- `Disturbance` refactored into a `Disturbance_Regime` base with
  `No_Disturbance_Regime` / `Weibull_Disturbance_Regime` subclasses
  ([\#301](https://github.com/traitecoevo/plant/issues/301));
  disturbance configuration moved from `Environment` to `Patch`
  ([\#290](https://github.com/traitecoevo/plant/issues/290)); the
  light-extinction coefficient `k_I` moved from `Parameters` onto the
  strategy ([\#293](https://github.com/traitecoevo/plant/issues/293),
  [\#302](https://github.com/traitecoevo/plant/issues/302)).

- The stochastic runner’s node-schedule interface was renamed to mirror
  `SCM` ([\#217](https://github.com/traitecoevo/plant/issues/217),
  [\#506](https://github.com/traitecoevo/plant/issues/506)). Migration:

  - `StochasticPatchRunner$schedule` -\>
    `StochasticPatchRunner$node_schedule` (get and `<-` assignment)
  - `StochasticPatchRunner$set_schedule_times(x)` -\>
    `StochasticPatchRunner$set_node_schedule_times(x)`

- `run_stochastic_collect()` no longer returns an `offspring_production`
  element in its result list — it is not defined for the
  finite-population model and was never populated
  ([\#498](https://github.com/traitecoevo/plant/issues/498),
  [\#506](https://github.com/traitecoevo/plant/issues/506)). Migration:

  - `run_stochastic_collect(...)$offspring_production` -\> removed (no
    equivalent)

- `Patch` computes its rates when they are read rather than when its
  state is set, so reading `$ode_rates` now evaluates and the separate
  compute entry point is gone
  ([\#585](https://github.com/traitecoevo/plant/issues/585)). Migration:

  - `patch$compute_rates()` (removed) -\> `patch$ode_rates`, which
    computes at the state currently loaded and returns the result
  - Semantic change: `patch$ode_rates` was a cheap read of stored values
    and is now a full right-hand-side evaluation.
    `StochasticPatch$compute_rates()` is unchanged.

- TF24/TF24f gain a `Tleaf` auxiliary variable, so their `aux_size`
  grows by one
  ([\#625](https://github.com/traitecoevo/plant/issues/625); see New
  features for what the slot holds). Additive — it is appended after
  `assimilation` — so every existing name lookup and every positional
  index below it is unchanged. Migration, for code that indexes auxs by
  position or asserts their count:

  - `aux_size` `12` -\> `13`; with `collect_all_auxiliary`, `13` -\>
    `14`
  - `auxs[[13]]` (`area_sapwood`, `collect_all_auxiliary` only) -\>
    `auxs[[14]]`, or better `ind$aux("area_sapwood")`
  - no other slot moves; `ind$aux(<name>)` needs no change anywhere

- **TF24 stem hydraulic resistance is now a path integral over the
  stem**, with three new `TF24_Pars` fields — `D_c` (conduit widening
  exponent, default `0.2`), `theta_c` (Huber-profile exponent, default
  `0`) and `L_tip` (terminal segment length, default `0.02` m).
  Resistance now grows as `H^0.6` rather than `H^1.0`.
  **`scientific_version` moves to 10 and TF24 output changes**
  ([\#615](https://github.com/traitecoevo/plant/issues/615)).

  The height exponent is *derived* rather than assumed, from two
  measurable within-plant profiles: conduit widening
  `D(L) = D_tip·(L/L_tip)^D_c` with `D_c ≈ 0.2` conserved across
  terrestrial vascular plants, and the Huber profile
  `theta(L) = theta·(L/L_tip)^(−theta_c)`. Under a conserved lumen
  fraction the packing limit `n_A ∝ D⁻²` means conductivity scales as
  `D²`, not the `D⁴` of Hagen–Poiseuille, which survives only along a
  single continuous conduit.

  `K_s` keeps its name but narrows in meaning to the **terminal
  segment**, and its default moves `1 -> 0.33577377016801868` (a factor
  2.9782) so that resistance is *unchanged* at `TF24_H_ANCHOR` = 1 m.
  Use the exported `TF24_K_s_from_whole_stem()` to convert a whole-stem
  conductivity.

  Because `R_L` depends on `theta` and `K_s` only through their ratio,
  there is exactly one free scalar, so old and new agree at exactly
  **one** height. This is a *rotation* about the anchor, not a rescaling
  — only sub-metre plants pay more than they did:

  | H (m)         | 0.394 | 1.00 | 5.00 | 8.00 | 16.60 | 30.0 | 60.0 |
  |---------------|-------|------|------|------|-------|------|------|
  | `R_new/R_old` | 1.38  | 1.00 | 0.55 | 0.46 | 0.35  | 0.28 | 0.21 |

  Setting `D_c`, `theta_c` and `L_tip` to zero and `K_s` back to 1
  recovers the previous model exactly, end-to-end through the SCM.

  **The sign of the effect depends on stand density.** Individually a
  plant is better off wherever it is taller than the anchor
  (assimilation ratio 1.054 at 5 m, 1.141 at 10 m, single plant, wet
  soil). But lower resistance also means faster transpiration, so in a
  dense stand everyone draws the shared soil column down faster and the
  patch does worse. One-species SCM at `hmat` = 5: ratio 1.196 at
  `birth_rate` 0.5, 1.047 at 2, and 0.803 at 20. The pinned test
  scenarios all run at 20, the least favourable end; the hydraulic
  gateway, which runs longer patches at the default `hmat`, moves the
  other way by 3.1×–2208×, with two scenarios crossing R0 = 1 so
  persistence goes 1/8 → 3/8.

  `B_Hv1` moves `0.4607063 -> 0.36591565341924093` in
  `make_TF24_hyperpar`. This is **not** a science change but a
  correction that prevents one: the hyperpar derives the whole
  vulnerability curve from `K_s` via
  `stem_P50 = 10^(B_Hv1 + B_Hv2·log10(K_s))`, so feeding a
  terminal-segment `K_s` through the un-re-anchored relation would have
  moved `stem_P50` from 2.889 to 3.593 MPa as a side effect. The
  intercept was shifted to hold it fixed. The `K_s` rows of
  `inst/scenarios/scenario_mapping.csv` were rescaled to the new
  baseline for the same reason.

  **`theta_c` is declared but refused**: `prepare_strategy()` throws on
  any non-zero value. `theta` is not a hydraulics-only trait — it also
  sets `area_sapwood`, `area_bark`, `mass_sapwood` (hence construction
  cost, respiration, turnover and NSC capacity) and the hard-coded
  `dmass_sapwood_darea_leaf` derivative, all of which read a flat
  `theta`. Profiling it on the hydraulic side alone would give a plant
  that conducts as though `theta` varied along the stem and is built as
  though it did not, so the half-model is refused rather than staged.
  When `theta(L)` lands it lands in the hydraulic path and the allometry
  in the same change. `D_c` carries the height dependence meanwhile and
  is unaffected — it enters through `k_s(L)`, which has no structural
  counterpart.

  Design note:
  [`plan-tf24-height-hydraulics.md`](https://github.com/traitecoevo/plant/blob/f406b6d864f5a68b97c5acc68f6bcf44fb05cda6/notes/plan-tf24-height-hydraulics.md)
  (since retired; the open design is on
  [\#615](https://github.com/traitecoevo/plant/issues/615)). The diurnal
  closure that the cost and gain terms need is tracked separately as
  [\#618](https://github.com/traitecoevo/plant/issues/618).

- **TF24 and TF24f report leaf temperature as an auxiliary variable,
  `Tleaf` ([\#625](https://github.com/traitecoevo/plant/issues/625)).**
  The leaf’s own temperature at the optimal operating point, in deg C,
  alongside `opt_psi_stem` and the other leaf outputs. `aux_size`
  therefore goes 12 -\> 13 (13 -\> 14 with `collect_all_auxiliary`),
  appended after `assimilation`, so existing positional indices are
  unchanged except `area_sapwood`, which moves from 13 to 14.

  It is an **output, not the `leaf_temp` driver**, and that is the whole
  reason for the slot. With `pars$use_energy_balance` at its default of
  `0` the leaf runs at the prescribed driver and `Tleaf` equals it
  exactly — reported anyway, rather than `NA`, so the column can be
  plotted against anything. Turn the Penman-Monteith energy balance on
  and the leaf solves its own temperature from its transpiration at
  every operating point; that value was computed, used to re-derive the
  whole Farquhar temperature block, and then discarded, so the one
  quantity the PM path exists to produce was the one a canopy-level
  analysis could not read. Measured on a 5 m plant at PPFD 1800 with air
  at 30 °C, the leaf sits at **39.2 °C**.

  Under `shading_model = "deep-crown"` it is integrated to the
  leaf-area-weighted crown mean alongside `profit`, `transpiration`,
  `assimilation` and the rest, and NOT left at whichever quadrature node
  the crown loop ended on. Note what that means for interpretation: it
  is a **crown mean**, not any single leaf’s temperature, so a canopy
  with a hot top and a cool base reports the average of the two. The
  depth profile itself is not exposed — a fixed-width aux slot cannot
  carry a per-node vector — so the second half of
  [\#625](https://github.com/traitecoevo/plant/issues/625) (reporting
  each leaf output against crown depth) remains open.

- **TF24 sapwood can track the Huber value that maximises growth
  (`a_sw`, [\#516](https://github.com/traitecoevo/plant/issues/516)).**
  `d(log A_s departure)/dt` gains `a_sw * R_s`, an integral controller
  on the marginal *growth* return of sapwood area. It converges onto
  `R_s = 0` rather than tracking with an offset, and because integrating
  is averaging, a small `a_sw` makes the stem follow the long-run mean
  of a signal that swings with the weather — no extra tracked state.

  The objective is growth, not net production, and the distinction is
  the whole design: against production extra sapwood is nearly always
  worth building, because it raises `k_max` and nothing charges the
  plant for the leaf area it did not build instead. `R_s` subtracts that
  price, which moves the optimum from far out (production’s) in to where
  height growth actually peaks. That optimum is **not a single number**:
  it rises with height (0.87x the pipe-model ratio at 5 m, 1.05x at 10
  m, 1.21x at 16 m, 1.30x at 20 m, moist soil) and rises again as soil
  dries, so no single fixed `theta` reproduces it. Measured after
  [\#617](https://github.com/traitecoevo/plant/issues/617); the levels
  are the hydraulics’ to set.

  ⚠️ `d(profit)/d(kmax)` costs a second full leaf solve, so `a_sw > 0`
  roughly doubles the leaf work per rate evaluation. The
  envelope-theorem shortcut — re-evaluate at the collar potential
  already found and the indirect term vanishes — **does not apply**:
  `opt_root_psi_` is a root-find (supply matching demand), not a
  maximisation, so the derivative of profit with respect to it is not
  zero. Holding it fixed under-reports the sensitivity by 15–19%. The
  default `a_sw = 0` skips the whole block.

  **`a_sw = 0` is the default and the model is then bit-exact** — the
  controller block is skipped entirely, and the one expression that
  changed unconditionally (`theta` becomes `theta * exp(psi)` in the
  conductance) is `theta * 1.0` at rest.

  ⚠️ **Refused with the deep-crown shading model.** The sensitivity is
  measured at a single radiation and deep-crown integrates profit over
  crown positions, so the difference is not its derivative.
  `prepare_strategy()` throws rather than skipping it, because skipping
  leaves the controller with only its negative cost term and the stem
  shrinks without bound while the run looks plausible the whole way
  down.

- **The NSC storage pool is bounded by the shape of its own flow
  (`TF24@v9`, `TF24f@v9.1`).** `dS/dt` was
  `net_flux > 0 ? net_flux : floor_gate * net_flux` – one signed flux
  with a gate applied in one direction. It is now a charge and a drain,
  each non-negative without a test and each limited by the room the
  other has ([\#609](https://github.com/traitecoevo/plant/issues/609)):

      charge = Ppos * (1 - G)          drain = Ppos - P
      dS/dt  = charge * (1 - r)  -  drain * r   =   charge - (charge + drain) * r

  The split is exact – `charge - drain = P - Ppos*G` is the old net flux
  – so what changes is where the limits sit. Both bounds now follow from
  the form, with no scale left to choose: at `r = 0` the rate is
  `charge >= 0`, at `r = 1` it is `-drain <= 0`, and past either
  boundary the corresponding limiter goes negative and pushes back. The
  pool is a first-order filter on production, so `d(dS/dt)/dS` is the
  constant `-(charge + drain)/S_max`.

  **Storage previously had no upper bound at all**;
  `r = min(S/S_max, 1)` clipped the *read* while the state ran past
  capacity. Measured on a one-species stand at the full 105.32-year
  lifetime: the state reached **1.035** of capacity and **52.7 per
  cent** of cohorts sat at or above it, so for half the stand `dr/dS`
  was exactly zero and the mortality that reads `r` could not respond.
  It is now 0.000 per cent at every lifetime from 2 to 105.32, with the
  reserve fraction peaking at 0.800 – the value a newborn is seeded at –
  and a median of 0.62 where it was exactly 1.

  **The derivative was discontinuous where the net flux changed sign**,
  which is what motivated the change. `d(dS/dt)/dP` stepped by
  `1/floor_gate = (r + 1e-3)/r` across that point – measured 1.972
  against a predicted 2.000 at a reserve fraction of 1e-3, and unbounded
  as the pool empties. The new rate is smooth there.

  **A negative state is now refused rather than floored**, which is what
  lets both read-clamps go. The exact flow cannot leave `[0, S_max]` but
  a finite Runge-Kutta step can, and it did: about 3 per cent of records
  at the default height at maturity, deepest at 4.5 per cent of
  capacity. The rate now calls `odelia::util::stop_domain` there and
  `Patch::ode_state_valid` declares the bound to the stepper, so the
  step is rejected, shrunk and retried instead of committed – requires
  **odelia \>= 0.3.1**. Crossings go to none, on the birth-date
  coordinate and the height one alike. `max(S, 0)` and `min(S/S_max, 1)`
  are gone with the branch, which is
  [\#609](https://github.com/traitecoevo/plant/issues/609)’s own closing
  requirement that both consumers read the same quantity.

  **The drain is limited in proportion to what the pool holds, and that
  is a change to the drawdown as well as to the bound.** A plant at half
  reserves draws at half the deficit rate, where the old gate drew at
  essentially the full rate until the pool was within 0.1 per cent of
  empty. What it does *not* change is how much carbon goes unpaid – what
  a plant pays from reserves is exactly the pool’s depletion in either
  form – so the integral over a drawdown is the same and only its
  schedule differs, which is the buffering
  [\#517](https://github.com/traitecoevo/plant/issues/517) asked for.

  **A narrower drain limiter is what makes this shape necessary, and it
  is measured rather than argued.** Limiting the drain by `r/(r + D)`
  puts an *attracting fixed point* at `r ~ D` whose relaxation time is
  `S_max D / drain` – 0.64 hours at the stiffest record on the reference
  stand, a 0.41 m seedling with a storage capacity of 1e-6 kg, against a
  solver stepping in days. The shipped rate has the same knee but falls
  through it into the region where `max(S, 0)` makes the rate
  identically zero, so it never resolves it; a rate that holds the bound
  has to. Accepted ODE steps over one 10-year run:

  | rate                              | accepted steps | wall    |
  |-----------------------------------|----------------|---------|
  | shipped `max(S,0)` and `net>0 ?:` | 940            | 8 s     |
  | drain limited by `r/(r + 1e-3)`   | 12 865         | 114 s   |
  | drain limited by `r`              | **488**        | **3 s** |

  So the form that holds the bound is also **1.9 times faster than the
  one that shipped**, and the step count stops growing with height at
  maturity. Note this is not a case for a change of state basis: an
  eigenvalue at a fixed point is a property of the vector field and not
  of the chart, so `S = w^2` or `log S` would leave it exactly where it
  is.

  **Offspring production moves on every fixture.** The height-coordinate
  answers fall by a factor of about 2.7 (82.09 -\> 30.22, 67.54 -\>
  23.20) and the birth-date ones by 19 and 27 per cent (287.16 -\>
  233.06, 59.53 -\> 43.64). Most of that is the fill limiter rather than
  the drain, since the median cohort of a mature stand previously sat
  clipped at a reserve fraction of 1. The height coordinate amplifies
  any change to the pool because its compression term differences growth
  against height at fixed absolute carbon, so it reads the reserve
  fraction moving where the birth-date density rate never asks.

  **Carbon is still not conserved across the block.** The pool is capped
  by withholding the surplus rather than by spending it, so at capacity
  the charge the gate withheld – `Ppos * (1 - G)`, about 1.2e-4 of
  production – leaves the budget instead of charging the pool; at the
  empty boundary the unmet part of the deficit does the same. Both are
  properties of limiting a flux rather than spending it, and routing
  either into growth or into tissue loss is a larger modelling change
  than [\#609](https://github.com/traitecoevo/plant/issues/609)
  proposes.

  **Not addressed here: `storage_prod_eps` is an absolute rate against
  fluxes spanning six orders.** It is 1e-4 kg/yr, and a plant’s own
  maintenance flux on the reference stand runs from 4.60e-05 to 2.88e+01
  kg/yr – so the smoothing constant is between 3.5e-06 and **2.17** of a
  plant’s whole turnover, and exceeds it on **39.8 per cent** of
  records. A plant at zero net production is therefore credited with
  `eps/2 = 5e-5` kg/yr it does not have, which is 0.5 per cent of an
  adult’s maintenance and 29 per cent of a seedling’s, and `Ppos`
  reaches **21.3 times `|P|` with the opposite sign** where the pool is
  stiffest. [\#609](https://github.com/traitecoevo/plant/issues/609)
  predicted this and asked for it to be checked against a real
  germination state before acting; it now has been. Making it a fraction
  of a flux the plant has moves establishment and every plant near its
  compensation point, so it wants its own change and its own re-blessing
  rather than being folded in here where one census movement would have
  two causes.

- **Discrete events
  ([\#628](https://github.com/traitecoevo/plant/issues/628)).**
  `run_scm()` takes an `events` argument: a queue of `(time, action)`
  items applied between solver legs, the way node introductions always
  have been. Build one with
  [`events()`](https://traitecoevo.github.io/plant/reference/events.md)
  and the typed constructors —
  [`node_introductions()`](https://traitecoevo.github.io/plant/reference/events.md),
  [`resource_pulse()`](https://traitecoevo.github.io/plant/reference/events.md),
  [`harvest()`](https://traitecoevo.github.io/plant/reference/events.md),
  [`climate_extreme()`](https://traitecoevo.github.io/plant/reference/events.md).

  The vocabulary is deliberately taxa- and model-agnostic, because the
  machinery is shared by every strategy and environment: a resource
  pulse is water in TF24 and could be anything countable in a
  size-structured animal model, and a climate extreme is heat in one
  model and could be cold or salinity in another. Names that are only
  true of one model live with that model —
  [`rainfall_pulse()`](https://traitecoevo.github.io/plant/reference/rainfall_pulse.md)
  is a resource pulse of water into TF24’s surface soil layer, and
  `TF24_Environment$add_water_pulse()` is the same action on the C++
  side.

  ``` r

  ev <- events(
    node_introductions(p),
    rainfall_pulse(time = c(1.5, 3.2), depth = c(0.013, 0.050)),
    harvest(time = 20, fraction = 0.5, size_min = 10)
  )
  res <- run_scm(p, env = env, ctrl = ctrl, events = ev)
  ```

  Each event carries when it happens, its type, its target
  (`"environment"`, `"patch"` or one `"species"`) and the values it
  needs. What each one actually did — as against what was asked of it —
  is readable as `scm$event_log`; the two differ routinely, because a
  pulse is capped at what the pool can hold and the excess is shed.

  Two things worth knowing. An event is also a **stop time** for the
  integrator, so adding one changes the adaptive step sequence: a run
  with events legitimately differs from one without, at solver
  tolerance, even away from the events. And events are instantaneous *to
  the solver* only — an action may sub-integrate its own fast model over
  a nominal duration with demography frozen, which is what
  [`climate_extreme()`](https://traitecoevo.github.io/plant/reference/events.md)
  does. Design notes in
  [`plan-events.md`](https://github.com/traitecoevo/plant/blob/f406b6d864f5a68b97c5acc68f6bcf44fb05cda6/notes/plan-events.md),
  since retired.

  `collect = TRUE` returns `events` and `event_log` alongside the tidied
  output, since events are supplied separately from `p` and a collected
  result would otherwise record neither what was asked for nor what was
  done.

  Events are validated before the run rather than during it: an event
  past `max_patch_lifetime`, a type aimed at a target it cannot act on,
  and parameters an action cannot use (a non-finite intensity, a
  negative sensitivity, an inverted size band) are all refused at
  construction.

  Runs that supply no events are unaffected, and verified so: FF16, K93
  and TF24 are [`identical()`](https://rdrr.io/r/base/identical.html) on
  ODE step times, fitness and state.

  Also adopts odelia 0.3.1’s opt-in domain checks. Two conditions that
  used to kill a run outright are now rejected steps: a non-finite
  environment state (measured in
  [\#608](https://github.com/traitecoevo/plant/issues/608) to be
  integrator overshoot, which a smaller step recovers), and an
  infeasible leaf probe out of phylloptim’s collar root-find. Both are
  inert when nothing goes wrong – the three reference runs stay
  [`identical()`](https://rdrr.io/r/base/identical.html). A runaway
  cohort density stays fatal, because that divergence is in the
  equations rather than the stepper and shrinking cannot recover it.

- **Three `Control` defaults moved, and two of them move every TF24
  number.** Nothing in a caller’s code changes; the answers do.

  - `GSS_tol_abs` `1e-3` -\> `1e-1`. The golden-section search that
    places the leaf’s operating point runs to a looser bracket.
  - `vulnerability_curve_ncontrol` `100` -\> `400`. The pre-integrated
    vulnerability tables are built on four times the knots, which is
    what the supplied leaf rows are read off. `phylloptim`’s
    `leaf_control()` carries the same number, and nothing checks the two
    against each other.
  - `gradient_curvature_floor`, new at `1e-3`. It moves NO forward
    number: it decides which gradient rows exist, by refusing a collar
    response whose profit curvature is too small to invert. It is in
    [`gradient_control()`](https://traitecoevo.github.io/plant/reference/gradient_control.md)
    for that reason – two gradients are comparable only when taken at
    the same value.

  Migration: none mechanical. A result pinned against an older TF24 run
  needs re-blessing, and a caller who wants the previous leaf resolution
  sets both of the first two back explicitly.

- **FF16 and K93 `scientific_version` 1 -\> 2.** Neither model’s own
  equations changed. Both read their trapezium widths from the
  coordinate the density is carried in, and that is what
  `node_density_in_birth_date` moves – so a run with the flag set is a
  different quadrature of the same model and says so. TF24 and TF24f are
  at `v10` / `v10.1`; the stem path integral that took them there is
  `develop`’s, not this branch’s.

- **FF16 results move by up to 4e-4 relative, from the light field
  alone.** The light interpolant is built on knots carrying a value and
  an exact slope, and is 4-470x closer to the exact canopy light than
  the values-only spline it replaces. An FF16 resident’s net
  reproduction ratio moves from 2.773227 to 2.773160 over a 50-year
  patch, and invaders against it by up to 4e-4. That is below the error
  of the old spline: tightening its tolerance from 1e-4 to 1e-9 moves
  the same ratios by up to 7e-4. Migration: a result pinned against an
  older FF16 run needs re-measuring.

- **`Control$node_density_in_birth_date`** (default `FALSE`) carries the
  SCM’s size distribution as a density in birth date instead of in
  height.

  In birth-date coordinates the density rate is mortality alone (nothing
  moves an individual along the birth-date axis), the birth density is
  `birth_rate·pr_estab` with no division by the growth rate, and both
  resource integrals run over introduction times.

  With the flag off the solver is bit-identical to before. With it on:

  - FF16 and K93 have size-only growth, so both coordinates must
    converge to the same answer, and do. Relative difference in
    offspring production over successive halvings of the node spacing:
    FF16 `1.0e-2`, `4.2e-3`, `1.2e-3`, `2.9e-4`; K93 `2.6e-3`, `5.9e-4`,
    `1.4e-4`, `3.5e-5`. That is the ~2nd order of the trapezium rule,
    and confirms the coordinate change is a change of coordinates.
  - The gap is almost entirely the *height* coordinate’s error. Across
    those same four schedules FF16’s birth-date answer moves 18.6956 →
    18.6996 while its height answer climbs 18.5071 → 18.6941 toward it.
    At the default schedule the birth-date answer is already within
    `2e-4` of converged and the height answer is `1.0e-2` away — roughly
    50x more accurate for the same number of nodes.
  - TF24, whose growth is not a function of size alone, is the case the
    two coordinates genuinely disagree on, and the diagnostic is that
    refining the schedule does *not* close the gap the way it does for
    FF16 and K93. At `lma = 0.0825`, `hmat = 5`, `birth_rate = 20`,
    `max_patch_lifetime = 30`, over the same three schedules: height 474
    → 587 → 696, birth date 3495 → 3729 → 3840, a ratio of 7.4 → 6.3 →
    5.5. Both are still moving, so neither figure is a converged value;
    the point is that they are not converging *to each other*, which is
    what a wrong compression term looks like as against a coarse
    quadrature.

  Multi-species runs behave the same way. The established two-species
  FF16 and three-species K93 cases converge per species at the same ~2nd
  order (FF16 `4.4e-3`/`7.1e-3` → `2.8e-4`/`6.0e-4`; K93 all three
  species `3.1e-3`–`6.2e-3` → `1.9e-4`–`3.7e-4`), and K93’s
  competitively marginal first species — ~90x below the dominant one —
  converges no worse in relative terms than the dominant ones. So the
  shared competition profile does not disadvantage a marginal species
  under the coordinate change.

  **TF24 two-species changes the ecological outcome, not just the
  numbers.** On the two-species case of `test-strategy-tf24.R` (`lma`
  0.0825 / 0.10, `max_patch_lifetime = 30`), the height coordinate
  excludes the slower species (offspring production `1.4e-4` against
  `503` for the faster) while the birth-date coordinate has them
  coexisting at comparable abundance (`1004` against `2707`), and
  refining the schedule does not move either toward the other. The
  conclusion recorded in that test — that reserve-gated growth
  ([\#517](https://github.com/traitecoevo/plant/issues/517)) largely
  excludes the slower species — is therefore coordinate dependent, and
  needs re-deriving before it is relied on. *(Re-derived and retracted;
  see the entry under Minor changes & bug fixes below.)*

  `Node::growth_rate_gradient` is not called, which also removes one
  leaf solve per cohort per Runge-Kutta stage.

  **What R receives is unchanged in meaning.** The coordinate is an
  internal choice, so `log_density` is converted back to a density in
  *height* before it leaves C++ — `Species$log_densities`,
  `Patch$state`, and therefore `run_scm(collect = TRUE)`,
  `tidy_outputs.R`’s `density = exp(log_density)`,
  [`interpolate_to_heights()`](https://traitecoevo.github.io/plant/reference/interpolate_to_heights.md)
  and the plots all keep their existing meaning. The conversion is
  `N = ν / |dh/dτ|`, with the Jacobian formed by central differences of
  adjacent node heights against their birth dates (the boundary node
  supplies the extra point at the young end). Measured against an
  otherwise identical height-coordinate run, the median node agrees to
  `1.7e-3` in log space — 0.17% in density — improving to `4.4e-4` and
  `1.1e-4` over two schedule refinements. See Known issues for where
  this is weakest.

  The boundary node needs no differencing at all: `dh/dτ = −g(H₀)` at
  birth, so `compute_initial_conditions()` now records the birth growth
  rate on every node (`Node$growth_rate_at_birth`) and the Jacobian uses
  it there directly. It is exact *and* current for that node, because
  the boundary node is re-evaluated every step; for an introduced node
  the recorded rate is frozen at its own birth and so cannot serve as
  its present-day Jacobian. This removes a 31% error on the boundary
  node — it sits a whole introduction interval from its neighbour, which
  is the worst case for a one-sided difference. Recording it also lets
  the two coordinates’ boundary conditions be checked against each
  other: `exp(log_density) · g(H₀)` on the height path must equal
  `birth_rate · pr_estab`, which the birth-date path carries directly,
  and that is now a test.

  The quantity actually integrated is reported alongside rather than
  lost: `Species$log_densities_state` (and a `log_density_state` row in
  `Patch$state`, present only on the birth-date path), plus
  `Species$height_jacobian` for the conversion itself.
  `Node$log_density` stays unconverted, since forming `|dh/dτ|` needs
  the neighbouring nodes and a `Node` does not have them.
  [`export_patch_state()`](https://traitecoevo.github.io/plant/reference/export_patch_state.md)
  resumes from `patch$ode_state`, which is the raw state, so resume is
  unaffected by any of this — pinned by a test.

  Two invariants the birth-date axis needs, which the height axis did
  not:

  - The boundary node’s birth date is the current time, so
    `Patch::compute_environment()` refreshes it before building the
    profile. `compute_rates()` (which stamps it) runs *after* the
    `set_ode_state()` that rebuilds the environment, so reading the
    stamp there would use the previous derivs call’s time. The measured
    effect on FF16 offspring production is below `1e-6` — the boundary
    node carries almost no leaf area — but it made the spatial
    quadrature a function of the ODE step size.
  - Introduction times are the quadrature grid, so repeated ones span
    zero width and drop out of the integrals. A scheduled run cannot
    produce them; a patch seeded or resumed *without* per-node times
    gives every node the boundary node’s birth date, which would
    silently zero the competition profile.
    `Patch::check_birth_dates_distinct()` now rejects that with an
    actionable message. A faithful
    [`export_patch_state()`](https://traitecoevo.github.io/plant/reference/export_patch_state.md)
    /
    [`set_initial_state()`](https://traitecoevo.github.io/plant/reference/set_initial_state.md)
    round-trip carries the times and is unaffected.

  `Species::compute_competition()` keeps the sorted-grid fallback of
  [\#574](https://github.com/traitecoevo/plant/issues/574) for the
  height coordinate only: that path integrates in height, so sending the
  birth-date coordinate down it would swap coordinates mid-run. The
  birth-date abscissa cannot invert (introduction times are fixed at
  birth), but the *height* early exit is skipped when the height
  ordering has broken, since a node below the query height can then be
  followed by a taller one.

### Added

- **A deterministic run reports the step attempts its solver rejected,
  `res$solver$ode_rejections`, beside `ode_times`
  ([\#927](https://github.com/traitecoevo/plant/issues/927))** Every
  attempted step costs a step’s rate evaluations whether it is accepted
  or not, and a TF24 run can reject one attempt for every one or two it
  accepts, so `length(ode_times)` alone understates a run’s work by up
  to half. A run not pinned to ODE times attempted
  `length(ode_times) - 1 + ode_rejections` steps. The count is odelia’s,
  taken from the last restart of the solver, so it describes the same
  run `ode_times` do: with `refine_schedule = TRUE`, the run of the
  refined schedule and not the passes before it; for a resumed run, the
  part after the export; after
  [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md),
  the invaders’ run, which rejects nothing when pinned to the residents’
  steps and is adaptive with `constant = TRUE`. A finished run that kept
  no states, run again to keep them by a gradient or on its own steps by
  [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md),
  keeps its count. No result moves.

- **`run(threads = n)` rates a patch’s cohorts on `n` threads, with the
  result of one
  ([\#903](https://github.com/traitecoevo/plant/issues/903)).** A long
  TF24 stand spends almost all its time on one leaf solve for each
  cohort at each stage of each step, and the solves do not depend on
  each other. With `threads` above 1, or `options(plant.threads = )`, a
  patch’s cohorts are rated on that many threads, each on a worker’s
  copy of its species’ strategy. Every thread count gives the states,
  steps, outputs, clamp and operating-point tallies and recorded leaf
  points of one thread, bit for bit, so `threads` is an argument of
  [`run()`](https://traitecoevo.github.io/plant/reference/run.md) and
  not a `Control` field: it is no part of what a run is. A 20-year stand
  of fieldtrial’s `mulga_alice_springs` set (98 cohorts, 7,414 steps)
  took 68 s on one thread, 38 s on two, 23 s on four and 18 s on six, on
  six performance cores. The default is 1, which costs what it did. It
  applies to TF24, TF24f, TF24t and TF24w under the deterministic
  solver, landscapes and invaders included; FF16, K93, the stochastic
  solver, a single plant, a gradient’s sweep, a patch with fewer than
  four cohorts for each thread and a process forked from another
  ([`parallel::mclapply`](https://rdrr.io/r/parallel/mclapply.html),
  `future`’s multicore plan) rate on one thread whatever is asked. Leave
  it at 1 where many runs already fill the cores. plant now imports
  RcppParallel (6.1.0 or later), whose threads these are. The phylloptim
  pin moves to 0.42.0.1, which is 0.42.0 with one addition and no result
  moved: a copied leaf can count its clamps alone, which worker copies
  solving at once need.

- **The clamp counts carry the leaf’s seated dew point,
  `vpd_leaf_seated`, after `vpd_leaf_floor`.** `vpd_leaf_floor` counts
  every read that floored the leaf-to-air deficit, on every candidate
  the leaf’s collar search tried, so on a stand whose leaves reach the
  dew point it reads the search’s incidence, about a thousand times the
  number of solves that left a leaf there. phylloptim 0.40.2 counts that
  state as its own site, once per solve, and the clamp readers
  (`census_clamp_counts()`, `census_clamp_names()`) report it last. No
  number moves, and no site moves place (traitecoevo/phylloptim#278).

- **TF24f has a stand gradient.**
  [`stand_gradient()`](https://traitecoevo.github.io/plant/reference/stand_gradient.md),
  [`stand_census()`](https://traitecoevo.github.io/plant/reference/stand_census.md),
  [`stand_census_state_adjoint()`](https://traitecoevo.github.io/plant/reference/stand_census_state_adjoint.md)
  and
  [`gradient_control()`](https://traitecoevo.github.io/plant/reference/gradient_control.md)
  answer for TF24f as they do for TF24, with the same census and fitness
  metrics and the same parameters refused. The collar’s tracked position
  is one more ODE state in the sweep: the collar’s rows are the
  interval’s two ends’ and the position’s, and the rate’s are the
  marginal profit’s at the held collar with its slope along the position
  supplied. Against central differences of runs pinned to the recorded
  steps, over eight traits and the birth rate, the worst relative error
  is 1.8e-6 on the 5-year test stand, 4.6e-5 under seasonal rain, and
  4.7e-6 under dry pulses at `k_acclim = 30`, where the barrier holds
  the collar at its dry end. As `k_acclim` grows the gradient approaches
  TF24’s: the median gap in offspring production’s gradient is 3.3%,
  1.0% and 0.1% at 1, 10 and 100. One metric’s sweep costs about 1.6
  times TF24’s at `k_acclim = 1`; a high gain is stiff, so at 100 the
  run and its sweep take about eight times the steps. With the leaf
  energy balance on, the interval’s dry end can be the collar at which
  uptake reaches the flux ceiling, the most a leaf may cool itself; its
  rows are then that condition’s, uptake equal to the ceiling, which
  moves only with the soil and the roots. A newborn whose optimum is on
  that end is still refused, as TF24 is at an optimum there. No forward
  result moves
  ([\#614](https://github.com/traitecoevo/plant/issues/614)).

- **[`run()`](https://traitecoevo.github.io/plant/reference/run.md), one
  verb for a run, and
  [`scenario()`](https://traitecoevo.github.io/plant/reference/scenario.md),
  what a run takes
  ([\#428](https://github.com/traitecoevo/plant/issues/428)).**
  `run(p, env = , control = , events = )`, or
  `run(scenario(p, env, control, events))`, runs the deterministic
  solver and returns a `plant_run`. That is a list with the scenario as
  run (`$scenario`, whose `p` carries any refined schedule),
  `$offspring_production`, `$net_reproduction_ratios` and `$event_log`,
  kept as values so the result can be saved, and the live solver at
  `$solver`. The scenario holds its environment as a recipe, so a saved
  scenario or result runs after reading back
  ([\#824](https://github.com/traitecoevo/plant/issues/824)).
  `until = t` stops at the first step boundary at or past `t`, and
  `run(res)` continues the run. `from =` resumes from an exported state
  or a previous run, with the events it still had to apply and the
  scenario’s own introductions from the export on. `record = "steps"`
  keeps what `tidy(res)` reads
  ([`generics::tidy`](https://generics.r-lib.org/reference/tidy.html)),
  and `record = "states"` keeps what
  [`stand_gradient()`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)
  sweeps. `run_mutant(res, p)` runs invaders against a resident. A
  result holds until its solver moves: whatever moves it
  ([`run()`](https://traitecoevo.github.io/plant/reference/run.md)
  continuing it,
  [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md),
  [`run_until_converged()`](https://traitecoevo.github.io/plant/reference/run_until_converged.md),
  which then returns it as `$run`) returns the new result, and a stale
  one is refused.
  [`export_patch_state()`](https://traitecoevo.github.io/plant/reference/export_patch_state.md),
  [`run_until_converged()`](https://traitecoevo.github.io/plant/reference/run_until_converged.md),
  [`fixed_point_fitness()`](https://traitecoevo.github.io/plant/reference/fixed_point_fitness.md),
  [`tidy_snapshots()`](https://traitecoevo.github.io/plant/reference/tidy_snapshots.md),
  [`stand_gradient()`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)
  and the other `stand_*` functions accept a `plant_run` where they took
  an `SCM`. `run_scm()` is removed in its favour (see Breaking changes).

- **[`run()`](https://traitecoevo.github.io/plant/reference/run.md) runs
  the stochastic solver and grows single plants
  ([\#428](https://github.com/traitecoevo/plant/issues/428)).**
  `run(p, method = "stochastic")` runs the finite population, as
  `run_stochastic_collect()` did under the same seed. `record = "steps"`
  keeps what `tidy(res)` reads. Its result has no fitness values, and it
  refuses by name what that solver cannot do: `until`, `from`,
  `refine_schedule`, `record = "states"` and events.
  `run(individual, times = )` and `run(individual, sizes = )` return
  what `grow_individual_to_time()` and `grow_individual_to_size()` did,
  and [`tidy()`](https://generics.r-lib.org/reference/tidy.html) reads
  them as
  [`tidy_individual()`](https://traitecoevo.github.io/plant/reference/tidy_individual.md)
  does. The old functions are removed in its favour (see Breaking
  changes).

- **TF24w: TF24 with a private root-zone soil column per cohort
  ([\#681](https://github.com/traitecoevo/plant/issues/681)).** TF24
  integrates one soil column for the patch, which every plant reads and
  drains, so water a plant does not transpire is water every plant gets.
  In `TF24w` each cohort carries one water state per layer
  (`water_1`..`water_5`, appended after TF24’s six) for the ground under
  its own crown: it takes the rain that falls there, loses its own
  uptake and deep drainage, and exchanges with the rest of the patch at
  the environment’s new `water_mixing_rate` (yr^-1; 0 is fully private,
  large recovers TF24’s water balance). Crown area is leaf area over the
  new TF24 parameter `L_crown` (crown leaf area index); ground under no
  crown is the environment’s column; land moves between columns as
  crowns grow, die and overlap, carrying its water, so the patch’s water
  is conserved. The environment’s cumulative-flux accumulators are
  area-weighted totals over every column.
  `scm_base_parameters("TF24w")`, `TF24w_hyperpar` (TF24’s), version
  `TF24w@v<TF24>.1`. Requires
  `control$node_density_in_birth_date = TRUE`; refuses the gradient path
  and the stochastic patch; a patch with more than five soil layers is
  refused. Its soil is never substepped, at `ode_soil_substep` or at a
  knot of the rain, since a substep would integrate the bare column
  without the exchange terms. TF24 is untouched: `L_crown` is inert
  there, each column’s water balance is the environment’s own
  `layer_rates()`, and `scientific_version` is deliberately **not**
  bumped (default baseline and scenario gateway bit-identical). The
  model-version snapshot gains `pars.L_crown` for TF24, TF24f and TF24t
  and an entry for TF24w.

- **The gradient’s incidence counters.** The leaf classifies its
  operating point by the branch taken and the next plant overwrites it,
  and a clamp that severs a row leaves a number indistinguishable from a
  true zero – so neither was recoverable after a run. Additions only:

  - `census_operating_point_counts_tf24(scm)` -\> per-species counts by
    kind
  - `census_operating_point_names_tf24()` -\> the kinds, in that order
  - `census_clamp_counts_tf24(scm)` -\> per-species counts by clamp site
  - `census_clamp_names_tf24()` -\> the sites, in that order
  - `census_clear_diagnostics_tf24(scm)` -\> reset both, per run

- **The two readings a published counter does not give.**
  `census_clamp_counts_tf24` counts every solve the forward run made,
  and a caller asking whether a *gradient* carries a severance reads it
  and gets the wrong answer: the sweep visits the recorded steps, and
  fewer of them. `gradient_control` publishes the curvature floor and
  `stand_gradient_compare` refuses two gradients taken at different
  ones, and nothing said how close a run came. Additions only:

  - `census_clamp_counts_differentiated_tf24(scm)` -\> per-species
    counts where the sweep ran
  - `census_curvature_margin_tf24(scm)` -\> the smallest profit
    curvature met, or -1 for none

- **A dry TF24f patch no longer aborts the whole run on the ci
  root-find.** `Leaf::dprofit_droot_collar_psi` — TF24f’s exact AD/IFT
  gradient — called `psi_stem_to_ci()` before testing for hydraulic
  shut-down. In shut-down, `psi_upstream >= psi_stem` (both positive
  magnitudes), so `gc = const · transpiration` goes negative, the
  residual stops crossing zero over (Γ*, ca\], and TOMS748 throws* ”a
  and b do not bracket the root”\* rather than returning non-finite —
  which is what the existing `isfinite` guard on the next line was
  written to catch, and cannot see. One dry patch therefore killed the
  run. The condition is now tested *before* the solve, matching what
  `set_leaf_states_rates_from_psi_stem()` has always done, and returns a
  zero gradient. Reproduced at 5 soil layers, θ = 0.005–0.03 with 1 m
  yr⁻¹ rainfall (ψ_stem = 1.23 against ψ_upstream = 5.92 MPa). Behaviour
  changes only in states that previously threw, so no scientific version
  bump.

- **Adaptive interpolation now names a non-finite target instead of
  blaming resolution.** `AdaptiveInterpolator::check_err()` compares
  against NaN, and every NaN comparison is false, so a single NaN or Inf
  from the target made its interval permanently unacceptable: refinement
  halved the spacing to `max_depth` and then reported *“Interpolated
  function as refined as currently possible”*. That message cost real
  debugging time on a TF24 patch. A non-finite value now fails
  immediately, naming the point and the value; the resolution-limit
  message additionally reports the spacing reached, the limit, and the
  tolerances missed. A new `test_adaptive_interpolator()` test hook
  drives the refiner from R (the production caller passes a C++ lambda).

- **The scenario scorecard now reports `persists`.** Whether a strategy
  replaces itself, R0 \>= 1, which is a different question from whether
  the run completed. It matters because `status`/`outcome` test
  `total > 0`: at the current baseline five of the eight hydraulic
  scenarios return R0 between 2e-15 and 6e-14 — numerically extinct —
  and were all recorded as `"persisted"`. Only **1 of 8** scenarios
  persists. That is the main reason the gateway discriminates so little
  (3/8, with no expected failure failing). Reported alongside, not
  folded into, the existing classification: the scenario CSV’s “Model
  failure” means the model *breaks numerically*
  ([\#549](https://github.com/traitecoevo/plant/issues/549)/#550), not
  that the strategy dies out, and the blessed baseline diff is defined
  on the existing columns. `scenario_summary()` gains `n_persists` and
  tolerates scorecards recorded before the column existed.

- **A hydraulically shut-down plant no longer draws water from the soil
  (`TF24@v4`, `TF24f@v4.1`).** Both shut-down exits in
  `Leaf::find_root_collar_psi` set `profit_` directly and bypass
  `profit_psi_stem_TF`, and the first returns before any
  `E_from_Soil_to_Root_Collar` call in that solve. Because `Leaf` is a
  value member reused across every `compute_rates` call for an
  individual, every leaf output they did not assign kept the **previous
  step’s** value. That was not just a reporting problem:
  `soil_consumption_` feeds `TF24_Strategy::evapotranspiration_dt` and
  hence the patch water balance, so a plant whose stomata had closed
  carried on extracting its last wet-step uptake. Measured: an
  individual moved from θ = 0.30 to θ = 0.02 (past ψ_crit) reported
  `E_up_` and `transpiration` *identical* to its wet step. Both exits
  now zero the transport chain (`transpiration_`, `stom_cond_CO2_`,
  `E_up_`, `soil_consumption_`), and recovery on rewetting is tested.
  Note the water budget still *closed* in the buggy state — what was
  recorded as depleted was what was removed — so the conservation tests
  could not catch this; only the physics was wrong. Because
  water-limited runs change (scenario gateway: offspring production
  moves by up to 5e-3 relative on 5 of 8 scenarios, with every
  success/failure classification unchanged), the TF24 scientific version
  is bumped **3 → 4** and `TF24f` tracks to **4.1**. This invalidates
  `logpile` caches for water-limited TF24 runs, which is the intended,
  safe direction.

- **Root hydraulic parameters are now settable from R.** `root_b`,
  `root_c`, `root_psi_crit` and `rooting_depth_max` move into
  `TF24_Pars` (they were fixed members of `TF24_Strategy` and a
  file-static constant in `src/tf24_strategy.cpp`, so unreachable from
  R). Root shutoff was pinned at ψ ≈ 5.87 MPa, too conservative for taxa
  that operate below it (e.g. *Acacia aneura*), and rooting depth at
  1.5 m. **Defaults are unchanged**, so this is an interface change only
  and the TF24 scientific version does *not* move. Two cautions:
  `root_psi_crit` is derived from `root_b` and `root_c` exactly as
  `psi_crit` is from `b` and `c`, so set it whenever you set those; and
  `rooting_depth_max` beyond the soil column depth
  (`TF24_Environment$depth`, default 1.5 m) gains nothing, because the
  layers do not exist.

- **[`check_driver_interpolation()`](https://traitecoevo.github.io/plant/reference/check_driver_interpolation.md)**
  reports how a driver’s control points survive interpolation —
  evaluated range, fraction of the series that goes negative, undershoot
  area, and the interpolated vs supplied integral — and warns when a
  non-negative series interpolates negative. Extrinsic drivers use a
  cubic spline, which is a poor fit for intermittent forcing: a
  realistic daily rainfall series with a ~10% wet-day fraction evaluates
  negative at ~45% of points, reaching −5.7 m yr⁻¹. Worth running on any
  site-forcing series before committing to a long run.

- **`assimilation` is now reported for TF24/TF24f.** The auxiliary
  variable was listed in `aux_names()` but never written — no index was
  resolved and no `set_aux` call referenced it — so the slot reported
  whatever `Internals` happened to hold, and carbon uptake was
  unavailable as a model output. It now carries net CO₂ assimilation at
  the optimal operating point, per unit leaf area (µmol CO₂ m⁻² s⁻¹).
  **Net, not gross:** `Leaf::assim_colimited()` subtracts dark
  respiration, so gross = `assimilation` + R_d with R_d = 0.015·vcmax at
  the acclimated vcmax. It is integrated over the crown under
  `deep-crown` shading alongside the other leaf outputs, and the two
  hydraulic shut-down exits now set it explicitly (to −R_d) instead of
  leaving a stale probe value, keeping
  `profit == assimilation − hydraulic cost` true in every branch.

- **NSC storage pool for TF24 (`TF24@v3`, `TF24f@v3.1`).** TF24 now
  carries a non-structural-carbohydrate storage state so growth and
  mortality respond to *buffered* carbon rather than instantaneous net
  production ([\#517](https://github.com/traitecoevo/plant/issues/517),
  [\#554](https://github.com/traitecoevo/plant/issues/554)).
  Growth/reproduction are reserve-gated (a smooth logistic on relative
  reserves `r = S/S_max`), and mortality is now `a_dG1·exp(-a_dG2·r)` —
  bounded in `[a_dG1·e⁻ᵃ_dG2, a_dG1]` — which is the root-cause fix for
  the SCM cohort-density blow-up
  ([\#550](https://github.com/traitecoevo/plant/issues/550)). New
  parameters `a_st1`/`a_st2`/`a_st3` (storage capacity per unit sapwood,
  growth half-on reserve fraction, birth fill). Because this changes the
  simulation output for identical inputs, the TF24 scientific version is
  bumped **2 → 3**; `TF24f` inherits the state and its compound version
  auto-tracks to **3.1**. This invalidates the `logpile` cache for both
  models. See the staging guide in `overstorey-staging/guides/`.

- **Per-model scientific versioning.** Each model now carries a
  scientific version — an integer that is independent of the package
  `Version` and is bumped only when the model’s equations or default
  parameters change the simulation output for identical inputs (not for
  refactors, performance, or interface changes). Read it with
  `model_version("FF16")` (an integer) or `model_id("FF16")`
  (`"FF16@v1"`). The number is authored as the `scientific_version`
  constant on each strategy class in
  `inst/include/plant/models/*_strategy.h`, next to the equations it
  versions. Downstream tools (e.g. `logpile`) use it to decide when
  archived simulations must be re-run: reruns follow scientific changes,
  not every software release. A drift-guard test
  (`tests/testthat/test-model-version.R`) fails when a model’s default
  parameters change without a version bump. Starting versions:
  `FF16@v1`, `K93@v1`, `TF24@v2` (a published result used the
  pre-versioning “v1” science). `TF24f`, being a fast *approximation* of
  TF24, carries a compound version
  `"<TF24 version>.<approximation revision>"` (`TF24f@v2.1`): the major
  component auto-tracks TF24 so a TF24 change also invalidates TF24f,
  and the minor tracks changes to the approximation itself.

- `run_scm()` can start a patch from **pre-existing nodes** rather than
  always growing from empty — to resume an exported run or to seed an
  arbitrary initial size distribution at patch age 0
  ([\#499](https://github.com/traitecoevo/plant/issues/499), revives
  [\#304](https://github.com/traitecoevo/plant/issues/304)). New
  `export_patch_state(scm, step)` captures a patch’s full state; the
  initial condition rides on the `Parameters` object (`initial_state`,
  `n_initial_cohorts`, …) so `run_scm(p)` just works and stays
  serialisable.

- Selectable **canopy shading models** for FF16/TF24 via
  `control$shading_model`
  ([\#490](https://github.com/traitecoevo/plant/issues/490),
  [\#417](https://github.com/traitecoevo/plant/issues/417)): `""` (each
  strategy’s own default), `deep-crown`, `mean-light`, `crown-centre`,
  `flat-top-soft-box`, `flat-top-box`, `ppa` (with
  `ppa_layer_optical_depth` / `ppa_layer_smoothing`). Dispatch is bound
  once in `prepare_strategy()`; deep-crown is bit-for-bit unchanged.

- Alternative **fixed-step forward-Euler** ODE integration alongside the
  adaptive Cash-Karp solver, selected with `control$fixed_time_step`
  (years; `0` = adaptive RKCK, the default)
  ([\#489](https://github.com/traitecoevo/plant/issues/489)). Combining
  `fixed_time_step > 0` with a mutant run / `save_RK45_cache` /
  `use_ode_times` errors clearly.

- Multi-layer **root water uptake** for the TF24 strategy
  (soil→root→stem→leaf hydraulic pathway following Potkay et al. 2021),
  replacing the previous single-value soil-water treatment
  ([\#488](https://github.com/traitecoevo/plant/issues/488)).

- Added the **TF24 strategy** — a leaf-level water-use/hydraulics model
  with a `TF24_Environment` whose soil-layer count and parameters can be
  set after construction
  ([\#445](https://github.com/traitecoevo/plant/issues/445)), including
  a Medlyn stomatal-conductance model on the leaf (`solve_medlyn_ci_*`,
  `medlyn_model_gs`)
  ([\#450](https://github.com/traitecoevo/plant/issues/450)).

- New **mutant-fitness method**: caches resident environments at each
  ODE step so mutant fitness reuses the residents’ resource shadow. Adds
  a `save_history` / `save_RK45_cache` control, `environment_history` /
  `patch_step_history` on the SCM, and a
  [`mutant_parameters()`](https://traitecoevo.github.io/plant/reference/plant_deprecated.md)
  method ([\#362](https://github.com/traitecoevo/plant/issues/362),
  [\#379](https://github.com/traitecoevo/plant/issues/379)).

- Per-species **time-varying birth rates** via the extrinsic-driver
  mechanism: `set_constant_birth_rate(p, i, k)`,
  `set_interpolated_birth_rate(p, i, x, y)`, and `Parameters` fields
  `birth_rate_x` / `birth_rate_y` / `is_constant_birth_rate`
  ([\#334](https://github.com/traitecoevo/plant/issues/334)).

- `run_scm()` collected output now exports the extrinsic environment
  drivers per timestep (`out$env[[t]]$canopy`, `…$rainfall`); new
  drivers export automatically
  ([\#347](https://github.com/traitecoevo/plant/issues/347)).

- [`expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  generalised to apply to any strategy
  ([\#443](https://github.com/traitecoevo/plant/issues/443)).

- New strategy parameter `recruitment_decay` — exponential decline of
  establishment probability with patch age
  ([\#330](https://github.com/traitecoevo/plant/issues/330)).

- Per-individual `consumption_rates` (water extraction across
  cohorts/soil layers) feeding the water-enabled environment’s soil
  balance ([\#329](https://github.com/traitecoevo/plant/issues/329));
  FF16 rainfall getters/setters + spline exposed to R
  ([\#324](https://github.com/traitecoevo/plant/issues/324));
  environment auxiliary variables
  ([\#323](https://github.com/traitecoevo/plant/issues/323)) and
  environment state variables
  ([\#305](https://github.com/traitecoevo/plant/issues/305))
  exposed/added.

- Added an HTML report (plots + analyses) for the FF16 strategy
  ([\#350](https://github.com/traitecoevo/plant/issues/350)).

### Known issues

- **No correctness check reaches a production step count.** The gradient
  ladder’s longest stand accepts 68 steps; a century fixture accepts
  about 3,400. Range count is covered – `ladder_stand_many_ranges()`
  puts 62 ranges in a run of under half a year, and the split identity
  holds there bit for bit, which exercises the range loop, the narrowing
  across a widening and the re-entry a cut forces at ten times the count
  every other rung runs at. What it does not cover is the step loop and
  the recording’s own footprint, both of which grow with run length
  rather than with introductions.

  The two were separated deliberately: they are confounded in the
  default schedule, because that schedule derives its introduction count
  from the patch lifetime. Written introduction times separate them, and
  range count is the half that is cheap. The remaining half is not: one
  stand at the length a user runs costs minutes to build and is
  dominated by regimes that refuse.

- **An invasion replay cannot subdivide, so an invader that refuses a
  state fails rather than shrinking.** The replay walks `step_by` with
  the resident’s recorded sizes, and that path has no domain handling —
  no `try`, no sub-step. This is deliberate where it can be: it is what
  makes the replay exact and what makes the answer independent of how
  many invaders share the call (traitecoevo/plant#646), since no error
  norm is consulted.

  It has not been seen to fire. TF24’s identity case replays 28,813
  steps at `max_patch_lifetime = 14` — the fixture chosen because TF24’s
  storage pool refuses routinely, ~480 times in a resident run — and
  never refuses, which is what an identity invader on the resident’s own
  grid should do. **A genuinely different TF24 invader is the untested
  case.** If it fires it will say so loudly rather than quietly
  approximating, which is the choice made here: `develop` subdivided
  instead, and its field then rewound once per sub-step, which is the
  whole of its unexplained ~1e-6 on TF24 against ~1e-13 on FF16.

- **`test-mutant.R`’s two ten-mutant panels are pinned to `develop`’s
  model, and this branch’s has moved.**
  [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
  itself is restored and exact: a strategy replayed as an invader of
  itself returns the resident’s own fitness to **1e-15**, and it does so
  with two, three, five or nine invaders in the patch – which is the
  statement that nothing in the replay builds an invader’s own field,
  since nine identical invaders would otherwise stand in a ninefold
  canopy.

  What has moved is underneath. This branch’s FF16 residents already
  differ from the same file’s resident pins: **2.7731596 against 2.77322
  (-2.2e-5)** for one resident, and **+4.7e-5** on the three-resident
  stand. Those sit inside the 1e-4 the resident assertions allow, so
  they pass; the mutant panels amplify the same drift to 4e-4 and do
  not. The replay reproduces THIS branch’s resident exactly, so
  re-pinning the panels would accept a change to the model’s science –
  which is the `scientific_version` decision, not this one. They are
  left failing and named here rather than re-pinned.

- **A dense TF24 stochastic run throws at the default ODE step cap**
  ([\#599](https://github.com/traitecoevo/plant/issues/599)). The soil
  water balance is stiff — the conductivity curve’s exponent is
  `2*n_psi+3 ≈ 16`, so `K_sat/dz` is ~543/yr at the defaults — and at
  [`Control()`](https://traitecoevo.github.io/plant/reference/Control.md)’s
  `ode_step_size_max` of 5 yr the explicit RKCK stepper diverges rather
  than losing accuracy. A failing run reaches
  `theta = [-51.4, 52.0, 0.146, nan, nan]`, and once the rates are
  non-finite the step is not even rejected, because `adjust_step_size`
  derives its error ratio from a NaN. Downstream, the leaf’s collar
  root-find is handed a soil potential no retention curve can produce
  and throws (`find_root_psi ... do not bracket the root`). Measured
  over seeds 1–40 at `patch_area = 1` (~105 individuals m⁻²): 17 of 40
  runs throw on the code before this release’s stochastic-solver work, 5
  of 40 after it. Setting `ctrl$ode_step_size_max <- 0.05` gives 0 of
  60; the relationship is not monotone (0.2 fails *more* often than 5
  does), so that value is measured rather than derived. It is left as a
  user setting rather than clamped in the library, because the right fix
  is a per-environment bound or odelia’s stiff RODAS stepper for
  environments carrying stiff state, not a global default that every
  model pays for. `test-stochastic-patch-runner.R` sets it for its own
  TF24 runs so the suite is deterministic; that is a test setting and
  changes nothing for callers.

- On the birth-date path, the *worst-case* node of the reported height
  density does not improve with schedule refinement, even though the
  typical node does (see the reporting note under New features).
  `|dh/dτ|` is a ratio of two differences that both shrink as the
  schedule is refined, so cancellation error sets a floor, and
  refinement adds nodes in the near-empty tail where that floor is
  worst. Aggregate and plotting use is sound; individual node densities
  far out in the tail are not. Note the exact `−g(H₀)` Jacobian does not
  help here: it is exact only at a node’s own birth, and the worst cases
  are interior nodes in a compressed region of the size distribution
  (log density ~ −11), not the boundary. Removing this properly means
  evolving `∂h/∂τ` along the characteristic, whose rate is
  `∂g/∂h · ∂h/∂τ` — which is the compression term this change exists to
  avoid, so it would have to be an opt-in extra state wanted only for
  reporting.

### Minor changes & bug fixes

- **plant pins phylloptim 0.42.4.** The pin moves from the 0.42.0.1
  maintenance release to phylloptim’s master, taking in 0.42.1 to
  0.42.4. plant’s code does not change; what a TF24 leaf computes does,
  in two places:

  - a plant with roots in only one soil layer, which is one shorter than
    the top layer is thick or any plant on a one-layer soil. That
    layer’s uptake no longer reads exactly zero in a 1e-8 MPa band
    around its gravity balance, and its slope there is analytic
    (traitecoevo/phylloptim#286,
    [\#288](https://github.com/traitecoevo/plant/issues/288)). The
    baseline’s TF24 stand rerun on one and on two equal soil layers
    moved by 5e-13 relative in its step times and 7e-14 in its states;
    on the default five it is bit-identical. On phylloptim’s own grid a
    shut leaf’s near-zero conductance, flux and hydraulic cost there
    move by up to 3.5e-3 relative, and the recorded gradients by at most
    1.3e-10
  - a leaf supplied again at another air pressure, which now forms its
    Michaelis constant at that pressure where it kept the first’s
    (traitecoevo/phylloptim#293). With the energy balance and thermal
    damage off and the leaf temperature the same at both, a run whose
    `atm_kpa` driver varies in time moves, and so does one individual
    rated in turn under environments at different pressures. A leaf
    solved at 70 kPa after one at 101.3 was about 5% low in
    assimilation. TF24t and a run with the energy balance on do not
    move, and nor does a fresh
    [`run()`](https://traitecoevo.github.io/plant/reference/run.md) at
    each pressure
  - the default baseline is bit-identical for all six cases, TF24’s
    stand included, and no test, snapshot or reference needed
    re-capturing. No `scientific_version` changes, so a result cached
    under `TF24@v18`, or a subclass’s id, for a run of either kind above
    is still served: re-run it

- **Schedule refinement no longer fails with “A species cannot be
  introduced twice at one time”.** `refine_schedule` bisects the
  interval below each node whose error exceeds `control$schedule_eps`.
  Where the integrand steps up at a node’s own birth date, that node’s
  error is half the step times the interval *above* it, which bisecting
  the interval below never reduces. Each pass flagged it again, and the
  interval was halved until its ends were adjacent doubles, whose
  midpoint rounds onto an end and introduces a node twice. Repeated
  refinements that carry their schedule forward, as regnans’ equilibrium
  solves do, reached this on a seasonal TF24 stand after more than an
  hour. Refinement now leaves such an interval whole, ends when nothing
  it flags can be split, and
  [`run()`](https://traitecoevo.github.io/plant/reference/run.md) warns,
  naming the node; the runner’s `unsplittable_node_times` holds them. A
  refinement that never reaches that point is unchanged, bit for bit.

- **TF24f’s gradient keeps its slope probes clear of the kinks in
  uptake.** The gradient takes the marginal profit’s slope in the collar
  position by differences. Uptake has a kink wherever the collar passes
  a rooted layer’s own potential, and phylloptim’s marginal is noisy
  within about 1e-6 MPa of one when that layer dominates uptake
  (traitecoevo/phylloptim#273). A probe that landed there put a 4% error
  into an invader’s gradient under dry pulses, and the error moved with
  a last-bit change in its traits; nothing was refused. The probes now
  keep 3e-6 MPa, twice the noise’s width, from every kink and never
  straddle one: where the central stencil cannot, the slope is taken
  from three points on the far side, without the marginal at the collar;
  next to an end, where a step is small in the collar, the step widens
  up to a hundredfold first; and where nothing keeps clear, the metric
  is refused. That case now agrees with differences of runs to 2e-5. No
  forward result moves
  ([\#614](https://github.com/traitecoevo/plant/issues/614)).

- **[`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
  works for TF24 and TF24f**
  ([\#642](https://github.com/traitecoevo/plant/issues/642)), via odelia
  0.4.0. Invasion fitness was unobtainable for these models:
  [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
  failed for every TF24 strategy tried, including the identity case
  where the mutant equals the resident, with
  `"TF24 storage is negative"`. The cause was in the solver, not the
  model. TF24’s storage pool reports an overshoot below empty by
  throwing a domain error, which the adaptive stepper answers by
  shrinking and retrying — a routine event, **480 times in a resident
  run that then completes normally**, at `max_patch_lifetime = 20`.
  [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
  pins the stepper to the resident’s recorded step times, and that path
  called the stepper with no domain handling at all, so the first such
  refusal killed the replay. It was never specific to mutants:
  `run_scm(..., use_ode_times = TRUE)` failed the same way replaying a
  resident against its own recorded times. odelia 0.4.0 subdivides a
  refused pinned step to the same endpoint, so the recorded times are
  unchanged and a step nothing objects to is taken exactly as before.

  Reading the overshoot as round-off would have been a mistake: the
  fatal state is 6% of capacity below zero (`S = -1.5e-07` against
  `S_max = 2.6e-06`), and attempts rejected during the resident run
  reach `-414%`. No tolerance on `storage_domain_tol` covers that, and
  widening it would feed `mortality_storage_dependent_dt()` the
  unbounded argument its `[0, 1]` contract exists to prevent.

  `test-mutant.R` now checks the resident-vs-mutant identity for TF24
  alongside FF16. Its `max_patch_lifetime = 14` is load-bearing and is
  the cheapest value that covers the bug — the refusals begin only
  partway into a run, so at 10 the replay never meets one and the test
  passes either way. Note the identity holds to ~1e-6 at best for TF24,
  against ~1e-13 for FF16; that gap is unrelated to this fix and
  unexplained.

- **The scenario gateway baseline is re-blessed, and the gateway diffs
  the numbers as well as the flags**
  ([\#639](https://github.com/traitecoevo/plant/issues/639)).
  `tests/testthat/test_data/scenario_baseline.rds` had been recorded
  against the tree that became
  [\#583](https://github.com/traitecoevo/plant/issues/583) and matched
  no later build, so `PLANT_RUN_SCENARIOS=1` failed on an unmodified
  `develop`, and every PR that ran it inherited a failure it had not
  caused. The cheapest way to establish that was to build a second copy
  of the base branch and re-run, which two PRs each paid for separately.

  **Bisected, one build per commit, at `max_patch_lifetime = 100` in the
  gateway’s own birth-date coordinate.** Nothing between the bless and
  [\#633](https://github.com/traitecoevo/plant/issues/633) moves a
  scenario — the merged
  [\#583](https://github.com/traitecoevo/plant/issues/583) (`133499b8`)
  and [\#606](https://github.com/traitecoevo/plant/issues/606)
  (`39c0c657`) both reproduce the recorded R0 on all eight to seven
  significant figures — and nothing after
  [\#619](https://github.com/traitecoevo/plant/issues/619) does either:
  `745dd600` and `develop` agree on all eight, so
  [\#605](https://github.com/traitecoevo/plant/issues/605),
  [\#635](https://github.com/traitecoevo/plant/issues/635) and
  [\#637](https://github.com/traitecoevo/plant/issues/637) are inert
  here, as [\#635](https://github.com/traitecoevo/plant/issues/635)’s
  own NEWS entry claims. Two commits moved it:

  | scenario | baseline | after [\#633](https://github.com/traitecoevo/plant/issues/633) | after [\#619](https://github.com/traitecoevo/plant/issues/619) = develop | net |
  |----|----|----|----|----|
  | S01 | 1.488721 | 0.2725883 (0.18x) | 0.4797763 (1.76x) | **0.32x** |
  | S02 | 9.963559e-2 | 2.784370e-3 (0.028x) | 1.153315e-2 (4.14x) | **0.12x** |
  | S03 | 5.498561e-12 | 1.745197e-10 (31.7x) | 1.665416e-10 (0.95x) | **30.3x** |
  | S04 | 4.745912e-13 | 1.357792e-11 (28.6x) | 1.317815e-11 (0.97x) | **27.8x** |
  | S05 | 5.888102e-13 | 5.052547e-12 (8.58x) | 2.470008e-11 (4.89x) | **42.0x** |
  | S06 | 3.261466e-13 | 5.082346e-12 (15.6x) | 6.570073e-12 (1.29x) | **20.1x** |
  | S07 | 1415.200 | 837.6889 (0.59x) | 810.7050 (0.97x) | **0.57x** |
  | S08 | 3.230258e-14 | 2.711131e-13 (8.39x) | 2.025578e-14 (0.075x) | **0.63x** |

  So this is inherited, not a live regression:
  [\#619](https://github.com/traitecoevo/plant/issues/619) is a declared
  science change (`TF24@v8 -> v9`), and
  [\#633](https://github.com/traitecoevo/plant/issues/633) is the
  dependency migration. Both were merged without re-blessing, which is
  what let them accumulate.

  **Read the sizes with the levels.** S03-S06 and S08 sit between 2e-14
  and 2e-10, so a 30x there is 30x of a strategy that is numerically
  extinct either way and means very little. The moves that mean
  something are S01 (1.49 -\> 0.48, crossing R0 = 1, which is the flag
  that flipped), S02 (0.12x) and S07 (1415 -\> 811).
  [\#633](https://github.com/traitecoevo/plant/issues/633)’s own NEWS
  entry measured +0.36% on the standard reference run and traced it to
  one constant (`kg_to_mol_h2o` 55.4939 -\> 55.509298, itself 2.8e-4
  relative); a 30x on a marginal water-limited scenario from a 2.8e-4
  input is the expected shape, because R0 there is an exponentially
  small survivorship integral, and it is exactly why a single mesic
  reference run is not a substitute for the gateway.

  **Within [\#633](https://github.com/traitecoevo/plant/issues/633) the
  move is phylloptim’s, not odelia’s.** Rebuilt at `b374ce3b` against
  phylloptim 0.6.0 but odelia held at 0.2.1 — the `LinkingTo` floor
  relaxed for the probe, nothing else changed — the scorecard is
  unchanged on all eight, so odelia 0.2.1 -\> 0.3.1 is inert here and
  the 8x-32x is phylloptim 0.2.0 -\> 0.6.0, i.e. the seven-model solver
  unification (phylloptim
  [\#126](https://github.com/traitecoevo/plant/issues/126)) reaching
  every water-limited run. Consistent with odelia’s two behavioural
  changes in that range: `stop_domain` rejection (odelia
  [\#56](https://github.com/traitecoevo/plant/issues/56)) had no
  declared domain to act on until
  [\#619](https://github.com/traitecoevo/plant/issues/619) added one,
  and rejecting a non-finite error estimate
  ([\#54](https://github.com/traitecoevo/plant/issues/54)) only bites on
  a step that was already diverging.

  **It is not
  [\#590](https://github.com/traitecoevo/plant/issues/590)**, which is
  what the size of the move first suggested.
  [\#590](https://github.com/traitecoevo/plant/issues/590) is an
  ancestor of the blessed commit, and the baseline’s own metadata
  records `node_density_in_birth_date = TRUE`: the recorded numbers were
  already in birth date. Provenance is also why the bless commit itself
  is not the control — the rds was written from a *dirty* tree at
  `99e44db6`, whose committed `run_scenarios()` still defaulted to
  [`control()`](https://traitecoevo.github.io/plant/reference/control_presets.md)
  and had no `node_density_in_birth_date` metadata field at all, so the
  tree that produced it was the one that landed as `133499b8`.

  `test-scenario-gateway.R` now diffs `offspring_production` at a
  relative tolerance (`SCENARIO_TOL`, default `1e-3`) alongside
  `observed` and `persists`, and **any** failure prints the full
  eight-row table. The two flags were the whole diff, and they are
  coarse: six of the eight scenarios sit at R0 below 1e-9, where a 30x
  move crosses nothing, so the table above was reported as the single
  line `persists S01: TRUE -> FALSE`.

- **An out-of-domain hydraulic lookup now names the spline, the point,
  the domain and the caller**
  ([\#576](https://github.com/traitecoevo/plant/issues/576)), via odelia
  \>= 0.2.2 and phylloptim \>= 0.2.1, both already required. The message
  used to be odelia’s bare “Extrapolation disabled and evaluation point
  outside of interpolated domain.”, which named none of the four — and
  since the leaf reads the same transport spline from four places and
  holds a second spline that is its inverse, that sentence did not
  distinguish the cases that matter. Localising
  [\#576](https://github.com/traitecoevo/plant/issues/576) meant
  instrumenting the call sites by hand to find out which spline was read
  and at what value; the answer (the *lower* end of the inverse, where
  the demanded flux is negative) is what showed the spline had been
  right to refuse. Error text only; no model behaviour changes.
  `test-leaf.r` now asserts the spline, which end was missed and the
  caller, rather than the whole sentence — which is phylloptim’s to
  word.

- **TF24f’s AD gradient branch mirrors the finite-difference branch —
  21% faster, same numbers**
  ([\#576](https://github.com/traitecoevo/plant/issues/576)).
  `TF24f_Strategy::solve_leaf`’s two gradient methods were asymmetric.
  The finite-difference branch has, since
  [\#530](https://github.com/traitecoevo/plant/issues/530), run
  `prepare_collar_solve()` once itself and shared it across its profit
  evaluations, and taken a zero gradient when that call reports the
  operating point *forced* by feasibility handling rather than chosen
  from an interval. The AD branch — the default, hence TF24f-only — went
  through `evaluate_root_collar_psi()`, which hides that return value,
  so it re-derived the soil-side caches on each of its three leaf
  evaluations and asked for a gradient even at a collar potential the
  feasibility analysis had already rejected. The AD branch now does what
  the FD branch does.

  Measured on a 10-year dry-start TF24f SCM run: **bit-identical
  `offspring_production` at all 26 points** of a 13-rainfall ×
  two-gradient-branch sweep, and **2.61 s → 2.10 s** at rainfall 1 m/yr
  and **1.74 s → 1.41 s** at 0.04 (minimum of five; the FD branch is the
  control and does not move, 2.20 → 2.23 s and 1.19 → 1.21 s). The
  forced-operating-point exit is an ordinary state rather than an edge
  case, and since the storage-pool change
  ([\#619](https://github.com/traitecoevo/plant/issues/619)) a common
  one: it fires on 3.9% of leaf solves at rainfall 1 m/yr and **50.0%**
  at 0.04.

  This began as the fix for
  [\#576](https://github.com/traitecoevo/plant/issues/576), where the AD
  branch died in a dry rainfall window (0.01 and 0.03–0.06 m/yr at θ =
  0.005, five layers) with “Extrapolation disabled and evaluation point
  outside of interpolated domain” while TF24 ran — asking, in shutdown,
  for the stem potential that would carry a *negative* sap flux,
  i.e. wetter than saturation. **That throw no longer reproduces**, on
  this commit or on develop: phylloptim 0.6.0 closed it upstream. The
  regression test added here is therefore a guard against its return,
  not a reproducer, and the reason to make this change is now the
  redundant work and the asymmetry rather than the crash.

- **The scenario gateway scores numerical viability and persistence as
  separate axes, and no longer leads with a match rate**
  ([\#572](https://github.com/traitecoevo/plant/issues/572)).
  `scenario_summary()` classified a run as a success on
  `finite && total > 0`; with `birth_rate = 1` (what `build_scenario()`
  sets) `offspring_production` *is* R0, so five of the eight hydraulic
  scenarios returned R0 between 2e-15 and 6e-14 — numerically extinct —
  and were all recorded as `persisted`. All eight “succeeded”, none of
  the five expected failures failed, and only one replaced itself: the
  gateway returned no signal. It now reports **numerical viability**
  (`n_ran`, `n_crashed`, `viability_rate` — did the model run, which is
  what the CSV’s “Model failure” means) and **ecological persistence**
  (`n_persists`, `persistence_rate`, at R0 \>= 1) as separate, labelled
  axes, in the summary, in `scripts/run_scenario_gateway.R` and in the
  scorecard report. `n_match` / `match_rate` are still reported but
  demoted to *agreement with the CSV’s crash-era expectations*: with the
  crashes fixed
  ([\#546](https://github.com/traitecoevo/plant/issues/546)/#552/#554)
  the match rate mostly measures how well those predictions have aged,
  not model quality — which is why fixing the model *lowered* it from
  5/8 to 3/8. `status` and `outcome` are unchanged and the CSV is not
  rewritten.

- **The scenario gateway integrates in birth date, not height**
  ([\#590](https://github.com/traitecoevo/plant/issues/590)), via a new
  `scenario_control()` that supplies the `Control` every entry point in
  the framework now defaults to. The package default is untouched.

  Every scenario in the gateway is TF24, and TF24 is the model the two
  density coordinates genuinely disagree on: the compression term is the
  total derivative of growth along a cohort’s trajectory, which equals
  `dg/dh` only when growth is a function of size, and TF24’s reserve
  gate ([\#517](https://github.com/traitecoevo/plant/issues/517)) breaks
  that. So the gateway had been scoring the hydraulic model through a
  compression term that is wrong for it.

  Measured on the eight scenarios at `max_patch_lifetime = 100`, the
  coordinate change raises R0 on every one — S02 2.4x, S06 8.9x, S08
  15x, S05 25x, S07 47x — and moves **S01 across R0 = 1** (2.59e-01 to
  1.49e+00). Persistence goes **1/8 to 2/8**. Numerical viability stays
  8/8 and CSV agreement stays 3/8. Birth date is also about twice as
  fast here (36 s against 70 s).

  Note what that implies about the old guard: `observed` did not change
  on a *single* scenario across a 47x swing in R0. It tests
  `finite && total > 0`, which every scenario has satisfied since the
  crash fixes landed, so it was pinned at 8/8 and could not move. The
  baseline diff in `test-scenario-gateway.R` therefore now diffs
  `persists` as well as `observed`, and **the baseline is re-blessed**
  under the new coordinate.

- **Retracted: “reserve-gated growth largely excludes the slower
  species”.** `test-strategy-tf24.R` recorded that as a finding about
  [\#517](https://github.com/traitecoevo/plant/issues/517)’s NSC reserve
  gate. It is a property of the density coordinate, and
  [\#590](https://github.com/traitecoevo/plant/issues/590) flagged it as
  needing re-deriving. Re-derived here, at the test’s own configuration
  (`lma` 0.0825 / 0.10, `max_patch_lifetime = 5`):

  | coordinate | fast  | slow      | ratio |
  |------------|-------|-----------|-------|
  | height     | 67.32 | 2.775e-04 | 2.4e5 |
  | birth date | 287.2 | 59.53     | 4.8   |

  So the two species **coexist at comparable abundance**; they are not
  separated by five orders of magnitude. At `max_patch_lifetime = 30`
  the ratio is 2.7 (2707 against 1004, matching
  [\#590](https://github.com/traitecoevo/plant/issues/590)) — i.e. it
  *narrows* with patch lifetime, where progressive exclusion would widen
  it.

  What survives the retraction is the weaker claim: the faster species
  still leads, by roughly 3-5x. Reserve-gated growth disadvantages the
  slower species without excluding it. How much of even that gap is
  attributable to
  [\#517](https://github.com/traitecoevo/plant/issues/517) as against
  the trait difference itself is not measured here, and should not be
  read into these numbers.

  The evidence that this is a wrong derivative rather than an
  under-resolved one is refinement. Over two halvings of the node
  spacing (88 → 175 → 349 nodes) the birth-date answers are already
  converged — fast 287.2/287.1/287.2, slow 59.53/59.66/59.69 — while the
  height answers are still climbing (fast 67.32/73.18/74.98) and the
  exclusion ratio does not shrink toward the birth-date one, it *grows*:
  2.43e5/2.49e5/2.51e5. Quadrature error closes under refinement; a
  different derivative does not.

  The height-coordinate assertions are kept, since they pin what the
  package default still does, and a birth-date case is added alongside
  so the coordinate that is correct for TF24 is actually covered by a
  test rather than only described in a comment.

- **`run_stochastic_collect()` now reports the environment.**
  `StochasticPatch::r_get_state()` had its environment leg commented
  out, so unlike `Patch::r_get_state()` it returned only `time` and
  `species`. The R collector then read `light_env`, a name nothing had
  ever produced, so every element of that field came back `NULL`. The
  field is now `env`, matching what the patch reports and what
  `run_scm()`’s collected output calls it, and it is populated. This was
  inert while the stochastic solver held its environment at the initial
  state; now that the environment is integrated, the soil trajectory is
  real and worth reporting. **Breaking:** the returned list field is
  renamed from `light_env` to `env`. Nothing could have depended on its
  contents, since it was always `NULL`, but code testing for the name
  will need updating.

- **The stochastic arrival schedule now scales with patch area.**
  `stochastic_schedule()` passed `patch_area` into
  `stochastic_arrival_times()`’s third positional argument, which is
  `delta_t`, leaving `patch_area` at its default of 1. Two things
  followed. The arrival rate never scaled with area, so the expected
  number of arrivals came out as `max_patch_lifetime × birth_rate`
  whatever the patch size, and a 50 m² patch was seeded like a 1 m² one.
  The binning interval was also silently set to the area, which for a
  large patch left only a handful of intervals over which a variable
  birth rate was averaged. Arrivals now scale linearly with `patch_area`
  as intended, and the interval keeps its 0.1 yr default.
  `run_stochastic_collect()` is the only caller; its runs change
  accordingly, and even at the default `patch_area = 1` they are
  unchanged in expectation but not bit-identical, because the finer
  binning draws from the RNG differently. The seeded baseline in
  `test-stochastic-patch-runner.R` was re-derived and its `patch_area`
  reduced from 50 to the default 1, which keeps the ~105-individual
  stand that test has always actually run rather than the ~5300 that 50
  m² now implies.

- **An empty stochastic patch no longer discards the environment’s
  integrated state.** `StochasticPatch::compute_environment()` calls
  `Environment::clear_environment()` when the patch holds no
  individuals, which is right for the competition profile — nothing is
  casting shade — but TF24’s override also restored the soil states and
  cumulative-flux accumulators to the values the run began with. Now
  that the environment is part of the ODE system that discarded what the
  solver had integrated, on every derivatives evaluation while the patch
  was empty. `clear_environment()` is now the competition profile alone;
  restoring state moved to a new `clear_state()` that only
  `Environment::clear()` calls, so resetting for a new run is unchanged.
  This matters most for a schedule whose first arrival is some way into
  the run, which is `run_stochastic_collect()`’s default.

- **The stochastic solver now integrates the environment.**
  `StochasticPatch`’s ODE system was the species alone: `ode_size()`,
  `set_ode_state()`, `ode_state()` and `ode_rates()` did not chain
  through the environment as `Patch`’s always have, and
  `compute_rates()` never accumulated resource consumption, so
  `Environment::compute_rates()` was never called. An environment
  carrying ODE state was therefore held at its initial value for a whole
  run. TF24 carries nine such states — five soil-moisture layers and
  four cumulative fluxes — while FF16 and K93 carry none, which is why
  this went unnoticed. Stochastic TF24 runs change: soil water recharges
  from 0.214 to the drainage equilibrium 0.3106 and is then drawn down
  as leaf area grows, tracking the SCM’s own trajectory on the same
  drivers to ~1e-4, and total leaf area at patch ages 1–3 moves from
  11–16% below the SCM to within 1.4% of it. FF16 and K93 stochastic
  runs are bit-identical, given the guard described in the next entry.
  The consumption vector is sized by the environment’s `n_resources()`
  rather than its ODE width, so TF24’s four diagnostic flux slots are
  not mistaken for resources.

- **`StochasticPatchRunner::reset()` integrates to the first arrival
  with error control.** `reset()` advanced from time zero to the first
  scheduled arrival in a single `advance_fixed` step, which for
  `run_stochastic_collect()`’s default first arrival — uniform on
  (0, 50) — is one step of up to fifty years. That was harmless while
  nothing was integrated over it. Once the environment’s own states are,
  it drives soil water out of range and nothing establishes: fixing the
  state handling alone produces nine failures and a runner that
  introduces no individuals. The leg now uses `advance_adaptive`, as
  every other advance in the runner already does — but only when there
  is state to integrate. An empty patch whose environment carries none
  (FF16, K93) keeps the fixed step, and that guard is what preserves
  bit-identity for those two. `advance_adaptive` walks the step-size
  controller up to `ode_step_size_max` even on a zero-width system, and
  `step_size_last` survives into the first real step, because only
  `SolverInternal::step()` writes it and `step_to()` — which
  `advance_fixed` drives — does not. Ungated, the first step after the
  first arrival therefore begins from a rejected five-year attempt
  rather than `ode_step_size_initial`, and FF16’s collected trajectory
  moves by up to 1e-5 relative: inside `ode_tol_rel = 1e-4`, so a valid
  realisation either way, but not identical.

- **A stochastic recruit’s strategy-specific initial states are seeded
  from its birth environment.**
  `StochasticSpecies::introduce_new_node(environment)` computed the new
  individual’s rates without first calling
  `Individual::set_initial_states()`, which the deterministic path calls
  from `Node::compute_initial_conditions()`. A TF24 seedling was born
  with an empty carbohydrate store rather than `a_st3` of its storage
  capacity. FF16 and K93 do not override `set_initial_states()`, so they
  are unaffected.

- `SpeciesBase::control()` called `strategy->get_control()`, which does
  not exist on any strategy. The member had never been instantiated, so
  the error had never been compiled; it now reads `strategy->control`.

- **The TF24 rainfall driver is floored at zero.** Because drivers are
  interpolated with a cubic spline, an intermittent series undershoots
  below every supplied value, and negative rainfall gave negative
  infiltration and an unphysical drying rate. That failed two different
  ways depending on soil wetness: above residual moisture the water
  really was removed, while at or below residual the guard in
  `compute_rates` clamped the rate, so the removal was recorded in
  `sum_rainfall` but never applied and the water budget stopped closing.
  Drylands sit at residual for much of the year, so the second case is
  the common one. Note the floor bounds the *sign* only and is not a
  correction to the interpolation: the spline conserves the integral
  exactly (undershoot is compensated by overshoot), so discarding the
  negative lobes raises total rainfall by the undershoot area — ~7% for
  a realistic daily series. The remedy is not to spline an intermittent
  series; see
  [`check_driver_interpolation()`](https://traitecoevo.github.io/plant/reference/check_driver_interpolation.md).
  Runs with constant or smooth seasonal rainfall are unaffected (the
  scenario gateway’s sinusoidal driver never goes negative), so the TF24
  scientific version does not move.

- Corrected the comment on `Leaf::assim_colimited()`, which claimed “no
  dark respiration included at the moment” while the code subtracts
  `R_d_`. The function returns a *net* rate; the comment now says so,
  along with how to recover the gross rate.

- Water-budget test coverage extended from a single layer to 1, 5 and 15
  layers, now including root uptake in the balance (the previous check
  ran for 0.01 yr, where uptake was negligible), across the
  saturated-to-dry range and at and below the residual-moisture floor.
  Closure holds to round-off (relative residual \< 1e-12) in every case.
  A companion test documents *why* the residual clamp never leaks in
  practice: with `n_psi = 6.57` the conductivity exponent is 2·n_psi+3 ≈
  16, so K(θ) collapses and ψ(θ) diverges far above θ_r — transport has
  already stopped, making the clamp a safety net rather than an active
  mass sink.

- `run_scm()` now fails with an actionable message when the SCM
  size-density (characteristic) equations run away under extreme forcing
  (e.g. severe seasonal drought in TF24): a cohort density overflowing
  to `+Inf`, or the density-weighted resource uptake driving a
  soil-water state non-finite. The guard fires each ODE step, before the
  non-finite value propagates into the competition integral or
  physiology, replacing the previous opaque
  `Detected non-finite contribution` / `non-finite psi_soil` errors
  ([\#550](https://github.com/traitecoevo/plant/issues/550)).

- `Node` now records its introduction time and patch-age density at the
  moment it is introduced, so reproduction and integration-error
  calculations no longer re-derive these from the node schedule /
  disturbance regime after the run.

- `SCM::run()` accumulates the per-node refinement error when
  `collect_errors` is set, exposed as `combined_node_errors`;
  `SCM::refine_schedule()` runs the adaptive node-introduction loop in
  C++.

- The resource spline is now floored at 0, fixing spurious negative
  light values (notably the K93 light spline at high `k_I`)
  ([\#253](https://github.com/traitecoevo/plant/issues/253),
  [\#497](https://github.com/traitecoevo/plant/issues/497)).

- [`interpolate_to_heights()`](https://traitecoevo.github.io/plant/reference/interpolate_to_heights.md)
  no longer silently drops individuals in the largest size class on a
  coarse grid; it appends the actual largest individual per time step
  instead ([\#352](https://github.com/traitecoevo/plant/issues/352),
  [\#497](https://github.com/traitecoevo/plant/issues/497)).

- Fixed `tidyselect` deprecation warnings from
  [`integrate_over_size_distribution()`](https://traitecoevo.github.io/plant/reference/integrate_over_size_distribution.md)
  by using string column names in `across()`/`rename()` selection
  contexts ([\#375](https://github.com/traitecoevo/plant/issues/375),
  [\#501](https://github.com/traitecoevo/plant/issues/501)).

- Account for variable patch size in light/competition calculations
  ([\#422](https://github.com/traitecoevo/plant/issues/422)).

- Fixed the argument order in `net_mass_production_dt()`
  ([\#389](https://github.com/traitecoevo/plant/issues/389)).

- Fixed integration of density
  ([\#345](https://github.com/traitecoevo/plant/issues/345)).

- Fixed `scm_support` to use the correct error name
  `net_reproduction_ratio_errors` and guard the zero-offspring case
  ([\#447](https://github.com/traitecoevo/plant/issues/447)).

- The ODE solver now continues when the minimum step size is reached
  ([\#413](https://github.com/traitecoevo/plant/issues/413)); refined
  the
  [`interpolate_to_heights()`](https://traitecoevo.github.io/plant/reference/interpolate_to_heights.md)
  error check
  ([\#437](https://github.com/traitecoevo/plant/issues/437)).

- `run_stochastic_collect()` returned empty output: it read a `state`
  accessor that `StochasticPatchRunner` no longer exposed, so every step
  silently collected `NULL`
  ([\#498](https://github.com/traitecoevo/plant/issues/498),
  [\#506](https://github.com/traitecoevo/plant/issues/506)). It now
  reads `StochasticPatch$state` (a new accessor mirroring
  `Patch$state`), and each species’ per-step state matrix carries an
  `is_alive` attribute, so the height/survival trajectory is populated
  again.

### Internals & performance

- **The TF24 scenario gateway is removed
  ([\#747](https://github.com/traitecoevo/plant/issues/747)).** Its
  stored baseline had drifted from `develop` and it was no longer run.
  Nothing exported changes. Removed: `R/scenario_eval.R`,
  `inst/scenarios/`, the scorecard report, both scenario tests and their
  baseline, `make scenarios` / `make bless-scenarios`, and the two
  scripts. `withr`, `parallel` and `tools` move from Imports to
  Suggests, since nothing in `R/` uses them now. The gateway can be
  recovered from git history.

- **A reverse gradient records and repeats less: odelia 0.11.0
  ([\#677](https://github.com/traitecoevo/plant/issues/677)).** The
  sweep now holds one active patch for the whole recording and brings it
  to each width with `Patch::assign_from()`, where it rebuilt a patch
  from its parameters at every introduction; `rebind()` is that same
  write applied to a fresh patch, so the two cannot drift. The light
  field’s spline keeps its span coefficients in double, so a field build
  records only its knot data, and FF16’s rate and field paths read
  active values by reference and move temporaries in rather than
  recording a copy of each. A metric whose output adjoint is a multiple
  of another’s, as `offspring_production`’s is of
  `net_reproduction_ratio`’s at a constant birth rate, costs no sweep of
  its own. On the FF16 stand of
  [\#677](https://github.com/traitecoevo/plant/issues/677) (lifetime 60,
  birth-date coordinate) a one-metric gradient over every column falls
  from 0.211 to 0.142 s and a five-metric one from 0.374 to 0.233 s,
  against a 0.013 s run; on TF24 at lifetime 6 with the full schedule,
  from 1.65 to 1.54 s and 2.31 to 2.01 s. Forward runs are
  bit-identical; gradients move at rounding, at worst 1e-13 relative.

- **[`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
  costs linear, not quadratic, in the number of mutants: odelia 0.6.2
  and phylloptim 0.9.2
  ([\#656](https://github.com/traitecoevo/plant/issues/656),
  odelia#69).** odelia’s solver resized every stepper it holds whenever
  the state length changed, and its RODAS stepper zero-filled two n×n
  buffers each time even though plant steps with RKCK. plant grows its
  state at every cohort introduction, so each introduction cost the
  square of the state length, and putting many mutants in one
  [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
  call multiplies that length. Measured on FF16 over a 30-year patch
  with one resident and 51 mutants: one call over all 51 went from 45.2
  s to 0.72 s (63×), now below the 1.1 s of running them one at a time;
  residents gain too, a three-species FF16 `run_scm()` going from 0.76 s
  to 0.37 s. Output is bit-identical: the fix moves only when the
  buffers are allocated. phylloptim 0.9.2 is 0.9.1 with its `Remotes:`
  moved to the same odelia, which plant must match.

- **odelia 0.6.0 and phylloptim 0.9.1 (odelia#63, phylloptim#141,
  phylloptim#144).** odelia 0.6.0 adds an R-side ODE stepper, which
  regnans steps the canonical equation with; plant and phylloptim pin
  the same odelia, so plant moves with it off the phylloptim 0.8.x
  maintenance line onto master. The odelia change leaves plant’s numbers
  alone (the step-size rule it adds is opt-in and the default is
  bit-identical). phylloptim 0.9.0 changes two things plant uses:
  `root_network_from_carbon()` takes per-layer thicknesses
  (`layer_thicknesses()`, the scalar `layer_thickness()` is gone — equal
  layers give the same widths exactly, so nothing moves for the profiles
  plant builds), and the collar solve’s first-order condition gains the
  cost’s own dependence on the collar potential, which TF24’s
  `TF24_floor` curve has and so TF24 and TF24f feel: offspring
  production over a 5-year patch moves from 24.3274 to 24.3234 (−0.017
  %) for TF24 and from 22.2374 to 22.2526 (+0.068 %) for TF24f, over a
  10-year single-trait patch by +0.09 %, with step counts within ±2;
  FF16 is bit-identical. `Leaf$dz_` is gone from the R side with
  phylloptim’s `MultiLayerRoots::dz_`; read widths off the profile with
  `phylloptim::layer_thicknesses()`.

- **odelia 0.5.1 and phylloptim 0.8.3: the spline behind the light field
  is a local cubic Hermite (odelia#60,
  [\#61](https://github.com/traitecoevo/plant/issues/61)).** With values
  alone it reads the same natural cubic spline as before, so forward
  numbers move only at rounding, amplified through the run: offspring
  production changes by 8e-11 relative for FF16, 1.5e-6 for TF24 on the
  height coordinate and 5e-13 on the birth-date coordinate, with
  identical step and introduction counts. Runs are slightly faster than
  on odelia 0.4.0 (FF16 full lifetime 0.106 to 0.102 s, TF24 6 yr 2.35
  to 2.31 s). The C++ front end is
  `odelia::interpolator::hermite_interpolator<S>`, formerly
  `basic_interpolator<S>`, which two AD tests named directly. phylloptim
  moves to its 0.8.x maintenance line because both packages must pin the
  same odelia.

- The scenario gateway’s seasonal rainfall driver places its spline
  knots **per year** (48 yr⁻¹) rather than per run, so the realised
  seasonality no longer depends on `max_patch_lifetime`. The previous
  `max(200, mpl × 6)` gave 6 knots per annual cycle at the default
  `mpl = 100`. Measured, that was more accurate than it looked — cubic
  interpolation of a sine at 6 points/cycle is accurate to 5.4e-3 on a
  peak of 3.0 (0.18%) and conserves the annual total to 1e-5 % — so this
  is robustness, not a bug fix; the error is 4th-order in the spacing
  and would degrade at larger `mpl`. Gateway effect: offspring
  production moves by up to 6.2% relative (demography amplifies the
  0.18% driver change), with every success/failure classification
  unchanged, so the baseline needs no re-blessing.

- Each strategy now keeps its biological parameters in a value-member
  struct (`FF16_Pars`/`K93_Pars`/`TF24_Pars`) exposed to R as a nested
  `pars` list; derived/computed members (eta_c, height_0, the TF24 Leaf
  model, solver tolerances) stay plain. Hot-path access stays inlined
  and FF16 output is bit-identical
  ([\#410](https://github.com/traitecoevo/plant/issues/410)).

- `FF16_expand_state`/`TF24_expand_state` no longer duplicate the C++
  allometry formulas; they call the strategy’s own functions via
  `FF16/TF24_strategy_expand_allometry` (`src/strategy_expand.cpp`).
  Output columns are unchanged; `K93_expand_state` remains a no-op.
  Fixed a latent bug in the (previously dead) `mass_above_ground` (it
  summed root and omitted heartwood); it now returns
  leaf+bark+sapwood+heartwood, matching the rate version and the
  expand_state output
  ([\#254](https://github.com/traitecoevo/plant/issues/254)).

- `Individual` no longer knows any strategy’s state/aux layout: it
  passes the whole `Internals` to
  `strategy->compute_competition(z, vars)` /
  `net_mass_production_dt(env, vars)`, and each strategy reads its own
  slots ([\#266](https://github.com/traitecoevo/plant/issues/266),
  [\#254](https://github.com/traitecoevo/plant/issues/254)). A new
  strategy with a different layout can reuse the generic `Individual`
  unchanged.

- Hot-path optimisation of FF16/TF24 (~2.7–3.5× FF16, ~1.3× TF24)
  ([\#471](https://github.com/traitecoevo/plant/issues/471)), K93 SCM
  perf ([\#493](https://github.com/traitecoevo/plant/issues/493)), and
  shared `pow(area_leaf, a_l2)` in FF16 `compute_rates`
  ([\#361](https://github.com/traitecoevo/plant/issues/361),
  [\#494](https://github.com/traitecoevo/plant/issues/494)). See the
  `profile-plant` skill for the methodology.

- `Species` and `StochasticSpecies` now share storage, the ODE state
  plumbing, and per-element serialisation through a compile-time
  `SpeciesBase`; the stochastic species stores a `StochasticNode`
  element (Individual + `alive`) in place of a parallel `is_alive`
  vector, and stochastic deaths are applied to the solver’s live system
  in place ([\#217](https://github.com/traitecoevo/plant/issues/217),
  [\#506](https://github.com/traitecoevo/plant/issues/506)). Internal
  only — FF16 is bit-identical and shows no timing change.

- Earlier internals (since 2.0.0): default compilation set to `-O2`
  ([\#365](https://github.com/traitecoevo/plant/issues/365));
  assimilation decoupled into a per-strategy `Assimilator`
  ([\#313](https://github.com/traitecoevo/plant/issues/313)); extrinsic
  drivers refactored into an `ExtrinsicDrivers` class
  ([\#334](https://github.com/traitecoevo/plant/issues/334),
  [\#340](https://github.com/traitecoevo/plant/issues/340)); test-only
  reference plant relocated into the tests
  ([\#418](https://github.com/traitecoevo/plant/issues/418)); unused
  logging removed
  ([\#436](https://github.com/traitecoevo/plant/issues/436)); Makefile
  dev-loop speedups
  ([\#319](https://github.com/traitecoevo/plant/issues/319)); general
  `R CMD check` cleanup
  ([\#440](https://github.com/traitecoevo/plant/issues/440)).

### Documentation & tooling

- **CI is faster and the test suite is leaner.** The suite ran 147 s
  serially, with one file (`test-tf24-arid-corner.R`) at 24% of it, and
  tests were ~65% of each `R CMD check` job. Now 124 s (-16%), and no
  single file is over 19%.

  - `test-tf24-arid-corner.R` 35.5 s -\> 12.7 s. It computed the same
    dry-start TF24 run four times; the completed run is now memoised and
    shared (the `short_run()` pattern from `test-density-coordinate.R`).
    [\#571](https://github.com/traitecoevo/plant/issues/571)’s
    nine-point soil-moisture sweep is cut to the three values bracketing
    the residual-moisture floor, the full set being recorded in
    [\#571](https://github.com/traitecoevo/plant/issues/571).
  - Dropped
    `"a failed light spline reports the patch state that caused it"`.
    Since [\#574](https://github.com/traitecoevo/plant/issues/574) fixed
    the cause its `skip_if()` fired every run, so it paid for a full SCM
    run and asserted nothing. See the comment in the file for how to
    bring it back as an unconditional test.
  - Dropped `"TF24 water budget closes independently of layer count"`:
    it re-ran the same three configurations as the test above it to
    re-assert a bound that test already checks per layer.
  - Benchmarks no longer run on every push and PR —
    [`run_plant_benchmarks()`](https://traitecoevo.github.io/plant/reference/run_plant_benchmarks.md)
    was costing 3-5 min per trigger on a macOS runner while nothing
    compared its output against a baseline. Now weekly plus
    `workflow_dispatch`, on Linux.
  - Both workflows cancel superseded in-flight runs on the same ref, and
    `R-CMD-check` gained a `ubuntu-latest` job — commented out since CI
    was first set up
    ([\#295](https://github.com/traitecoevo/plant/issues/295)), so plant
    had never had a green Linux run.

- Narrative docs (former `vignettes/`, theory, dated posts) migrated to
  the [Overstorey](https://traitecoevo.github.io/overstorey/) site; the
  pkgdown site is now the function reference only
  ([\#496](https://github.com/traitecoevo/plant/issues/496)).

- The strategy-scaffolder workflow and a profiling workflow are now
  captured as the `plant-new-strategy` and `profile-plant` skills
  ([\#495](https://github.com/traitecoevo/plant/issues/495),
  [\#492](https://github.com/traitecoevo/plant/issues/492)).

- Relicensed from GPL-2 to **AGPL-3**
  ([\#457](https://github.com/traitecoevo/plant/issues/457)).

- Upgraded the minimum C++ standard from C++14 — currently C++20
  ([\#442](https://github.com/traitecoevo/plant/issues/442)).

- Expanded the K93
  ([\#421](https://github.com/traitecoevo/plant/issues/421)) and
  self-thinning
  ([\#369](https://github.com/traitecoevo/plant/issues/369)) vignettes;
  added a draft `extrinsic_drivers` vignette
  ([\#340](https://github.com/traitecoevo/plant/issues/340)).

  Read off the live system, so take them from the object you ran.
  Measured on a drought run that refuses: 99.71% interior, 0.29%
  pinned-dry – and that 0.29% is what makes every metric’s gradient
  undefined.

## Plant 2.0.0 release notes

v2.0.0 was released on 25/02/2021

### Major changes

- Improved templating of strategies and environments to allow for
  inheritance and re-use. See: `FF16r_strategy` for example of method
  overloading and `K93_environment` for environment inheritance.
- Added two new models: Kohyama 1993 (K93) and a soil water strategy
- Recovered the FF16r strategy
- Decoupled patch, environments and strategies by moving several
  routines to strategies, e.g. assimilation
- Hyperparameterisation now handled in R only.
- Added a strategy implementation vignette

### Minor changes

- Moved strategy defaults to header
- Moved strategy and environment specific files to
  `inst/include/plant/models`
- Renamed several functions, including:
  - `germination` -\> `establishment`
  - `Plant` -\> `Individual`
  - `area_leaf` -\> `competition_effect`
  - `area_leaf_above` -\> `compute_competition`
  - `vars_phys` -\> `rates`
  - `scm_vars` -\> `compute rates`
- Updated vignettes, documentation and tests
- Switch Ubuntu versions in Travis pipeline
- Added `r_init_interpolators` methods for environment initialisation
- A few fixes to scaffolder and tests
- Increased lenience on integration test
- Fixed compiler warnings
- Removed PlantPlus

A full account of changes from the previous version is available on
GitHub:
[v1.2.1…v2.0.0](https://github.com/traitecoevo/plant/compare/v1.2.1...v2.0.0)

## Plant 1.2.1 Release Notes

v1.2.1 was released on 20/09/2019

### Major Changes

### Minor Changes

- update Makefile to use `pkgbuild` instead of `devtools` for building
  dll ( because of upstream changes )
- switching to using `remotes` instead of `devtools` for installing from
  github ( because of upstream changes )

A full account of changes from the previous version is available on
Github:
[v1.2.0…v1.2.1](https://github.com/traitecoevo/plant/compare/v1.2.0...v1.2.1)

## Plant 1.2.0 Release Notes

v1.2.0 was released on 20/03/2018

### Major Changes

- New strategy scaffolder ensures higher level operations work across
  all strategies and for new strategies. This includes `lcp_whole_plant`
  `XXX_PlantPlus`, `grow_plant_to_size`, `grow_plant_to_height`,
  `grow_plant_to_time`
- website now builds via `pkgdown` package (used to use staticdocs but
  this is deprecated)
- simplified workflow for building website
- converted supporting materials from tex to Rmd

### Minor Changes

- start documenting notes for developers in
  `inst/docs/developer_notes.Rmd`
- add `CITATION` file
- Address many issues in documentation and package setup causing
  rcmdcheck to fail

A full account of changes from the previous version is available on
Github:
[v1.1.0…v1.2.0](https://github.com/traitecoevo/plant/compare/v1.1.0...v1.2.0)

## Plant 1.1.0 Release Notes

v1.1.0 was released on 2/02/2018

### Major Changes

- Now compiles and runs on Windows machines (requires R 3.3.0 or newer)
- Further details on installation
- Enable assembly_parameters to accept more named arguments

### Minor Changes

- Add Appveyor for build tests on Windows machines
- Update tests to use latest version of testthat
- Remove package traitecoevo/callr, previously used to make system
  calls  
- Makefile: Add roxygen and RcppR6 to compile target
- roxygen & Rcpp updates
- Added a `NEWS.md` file to track changes to the package.

A full account of changes from the previous version is available on
Github:
[v1.0.0…v1.1.0](https://github.com/traitecoevo/plant/compare/v1.0.0...v1.1.0)

## Plant 1.0.0 Release Notes

v1.0.0 was released on 23/02/2016

This version corresponds to the paper describing the package:

Falster, DS, RG FitzJohn, Å Brännström, U Dieckmann, M Westoby (2016)
plant: A package for modelling forest trait ecology and evolution.
Methods in Ecology and Evolution 7: 136-146, doi:
[10.1111/2041-210X.12525](http://doi.org/10.1111/2041-210X.12525)

A full account of changes from the previous version is available on
Github:
[v0.2.2…v1.0.0](https://github.com/traitecoevo/plant/compare/v0.2.2...v1.0.0)

## Plant 0.2.2 Release Notes

v0.2.2 was released on 1/06/2015

Draft paper about package submitted to Methods in Ecology & Evolution.

### Major changes

First stable release of advanced implementation of plant
