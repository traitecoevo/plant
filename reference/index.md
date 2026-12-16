# Package index

## Parameters and strategies

- [`base_parameters()`](https://traitecoevo.github.io/plant/reference/base_parameters.md)
  : A model's bare parameters
- [`default_parameters()`](https://traitecoevo.github.io/plant/reference/default_parameters.md)
  [`default_hyperpar()`](https://traitecoevo.github.io/plant/reference/default_parameters.md)
  [`param_hyperpar()`](https://traitecoevo.github.io/plant/reference/default_parameters.md)
  : Plant's testing parameter set: today's defaults plus frozen
  trade-offs
- [`trait_matrix()`](https://traitecoevo.github.io/plant/reference/trait_matrix.md)
  : Create trait matrix
- [`add_strategies()`](https://traitecoevo.github.io/plant/reference/add_strategies.md)
  [`add_mutant()`](https://traitecoevo.github.io/plant/reference/add_strategies.md)
  : Add strategies (or a mutant) to Parameters
- [`generate_strategy()`](https://traitecoevo.github.io/plant/reference/generate_strategy.md)
  : Generate strategies from traits
- [`parameter_table()`](https://traitecoevo.github.io/plant/reference/parameter_table.md)
  : Every parameter of a model, grouped by how a user reaches it
- [`Control()`](https://traitecoevo.github.io/plant/reference/Control.md)
  : Control parameters
- [`control()`](https://traitecoevo.github.io/plant/reference/control_presets.md)
  [`control_accurate()`](https://traitecoevo.github.io/plant/reference/control_presets.md)
  [`control_tf24()`](https://traitecoevo.github.io/plant/reference/control_presets.md)
  : Control presets
- [`Weibull_Disturbance_Regime()`](https://traitecoevo.github.io/plant/reference/Weibull_Disturbance_Regime.md)
  : Weibull disturbance regime The frequency of disturbance in a
  meta-population of patches follows a Weibull distribution
- [`node_schedule_times_default()`](https://traitecoevo.github.io/plant/reference/node_schedule_times_default.md)
  : Generate Default Node Introduction Times
- [`node_schedule_times_periodic()`](https://traitecoevo.github.io/plant/reference/node_schedule_times_periodic.md)
  : Periodic node introduction times
- [`model_version()`](https://traitecoevo.github.io/plant/reference/model_version.md)
  [`model_id()`](https://traitecoevo.github.io/plant/reference/model_version.md)
  : Scientific version of a physiological model

## Running a stand

- [`run()`](https://traitecoevo.github.io/plant/reference/run.md) : Run
  plant
- [`scenario()`](https://traitecoevo.github.io/plant/reference/scenario.md)
  : Describe a run of plant
- [`landscape()`](https://traitecoevo.github.io/plant/reference/landscape.md)
  [`flow()`](https://traitecoevo.github.io/plant/reference/landscape.md)
  : Describe a landscape of linked patches
- [`lattice_flows()`](https://traitecoevo.github.io/plant/reference/lattice_flows.md)
  : Flows between neighbouring patches on a lattice
- [`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)
  : Run invaders against a resident
- [`tidy(`*`<plant_run>`*`)`](https://traitecoevo.github.io/plant/reference/tidy.plant_run.md)
  [`tidy(`*`<plant_individual_run>`*`)`](https://traitecoevo.github.io/plant/reference/tidy.plant_run.md)
  [`tidy(`*`<plant_landscape_run>`*`)`](https://traitecoevo.github.io/plant/reference/tidy.plant_run.md)
  : Tidy a run's recorded steps
- [`Environment()`](https://traitecoevo.github.io/plant/reference/Environment.md)
  : Creates an environment object of specified type
- [`run_until_converged()`](https://traitecoevo.github.io/plant/reference/run_until_converged.md)
  : Run until the stand's block means settle
- [`events()`](https://traitecoevo.github.io/plant/reference/events.md)
  [`events_default()`](https://traitecoevo.github.io/plant/reference/events.md)
  [`node_introductions()`](https://traitecoevo.github.io/plant/reference/events.md)
  [`resource_pulse()`](https://traitecoevo.github.io/plant/reference/events.md)
  [`harvest()`](https://traitecoevo.github.io/plant/reference/events.md)
  [`climate_extreme()`](https://traitecoevo.github.io/plant/reference/events.md)
  [`census()`](https://traitecoevo.github.io/plant/reference/events.md)
  : Discrete events applied during a run.
- [`rainfall_pulse()`](https://traitecoevo.github.io/plant/reference/rainfall_pulse.md)
  : A rainfall pulse for TF24.
- [`set_tf24_soil()`](https://traitecoevo.github.io/plant/reference/set_tf24_soil.md)
  : Set a TF24 soil profile in one call
- [`make_initial_state()`](https://traitecoevo.github.io/plant/reference/make_initial_state.md)
  : Build an initial size distribution
- [`set_initial_state()`](https://traitecoevo.github.io/plant/reference/set_initial_state.md)
  : Give Parameters an initial patch state
- [`export_patch_state()`](https://traitecoevo.github.io/plant/reference/export_patch_state.md)
  : Export patch state from a deterministic runner
- [`check_driver_interpolation()`](https://traitecoevo.github.io/plant/reference/check_driver_interpolation.md)
  : Check how a driver's control points survive interpolation

## Fitness and gradients

- [`fitness_window()`](https://traitecoevo.github.io/plant/reference/fitness_window.md)
  : Weight arrivals by a window

- [`fixed_point_fitness()`](https://traitecoevo.github.io/plant/reference/fixed_point_fitness.md)
  : Invader fitness at a fixed point

- [`stand_census()`](https://traitecoevo.github.io/plant/reference/stand_census.md)
  [`stand_fitness()`](https://traitecoevo.github.io/plant/reference/stand_census.md)
  : Metrics of a solved stand.

- [`stand_census_state_adjoint()`](https://traitecoevo.github.io/plant/reference/stand_census_state_adjoint.md)
  : Sensitivity of the stand metrics to the ODE state at the current
  time.

- [`stand_gradient()`](https://traitecoevo.github.io/plant/reference/stand_gradient.md)
  : Gradient of a stand's metrics with respect to traits.

- [`stand_gradient_refused()`](https://traitecoevo.github.io/plant/reference/stand_gradient_refused.md)
  : Which of a gradient's metrics were refused.

- [`stand_gradient_compare()`](https://traitecoevo.github.io/plant/reference/stand_gradient_compare.md)
  : Compare two stand gradients.

- [`gradient_control()`](https://traitecoevo.github.io/plant/reference/gradient_control.md)
  :

  The `Control` entries a census gradient depends on.

- [`node_census()`](https://traitecoevo.github.io/plant/reference/node_census.md)
  : The size distribution of a solved stand, cohort by cohort.

- [`node_census_gradient()`](https://traitecoevo.github.io/plant/reference/node_census_gradient.md)
  : Gradient of the size distribution with respect to traits.

- [`node_census_seeded_gradient()`](https://traitecoevo.github.io/plant/reference/node_census_seeded_gradient.md)
  : Gradient of a summary of the size distribution with respect to
  traits.

- [`node_census_chain_rule()`](https://traitecoevo.github.io/plant/reference/node_census_chain_rule.md)
  : The chain rule from a node census gradient to a summary's.

- [`size_class_counts()`](https://traitecoevo.github.io/plant/reference/size_class_counts.md)
  : Counts of stems by size, with their derivatives.

## Individuals

- [`Individual()`](https://traitecoevo.github.io/plant/reference/Individual.md)
  : Individual object
- [`optimise_individual_rate_at_size_by_trait()`](https://traitecoevo.github.io/plant/reference/optimise_individual_rate_at_size_by_trait.md)
  : \`optimise_individual_rate_at_size_by_trait\` solves for the maximum
  of some rate (e.g. growth rate) at a specified height within the
  interval of the bounds of a given trait
- [`resource_compensation_point()`](https://traitecoevo.github.io/plant/reference/resource_compensation_point.md)
  : Whole plant light compensation point
- [`canopy_profile()`](https://traitecoevo.github.io/plant/reference/canopy_profile.md)
  : A strategy's crown shape

## Outputs

- [`tidy_individual()`](https://traitecoevo.github.io/plant/reference/tidy_individual.md)
  : Turn \`results\` of plant solver, when solving individuals into a
  tidy data object
- [`tidy_snapshots()`](https://traitecoevo.github.io/plant/reference/tidy_snapshots.md)
  : Tidy a run's snapshots
- [`FF16_expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  [`K93_expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  [`expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  [`TF24_expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  : Add additional state variables to the species component in output of
  a model.
- [`integrate_over_size_distribution()`](https://traitecoevo.github.io/plant/reference/integrate_over_size_distribution.md)
  : Integrate over the size distribution for each species at each time
  point, to give totals of each variable
- [`sample_size_distribution()`](https://traitecoevo.github.io/plant/reference/sample_size_distribution.md)
  : Sample individuals from the size distribution
- [`interpolate_to_heights()`](https://traitecoevo.github.io/plant/reference/interpolate_to_heights.md)
  : Interpolate data on size distributions for each species to specific
  heights at every time point
- [`interpolate_to_times()`](https://traitecoevo.github.io/plant/reference/interpolate_to_times.md)
  : Interpolate data on size distributions for each species to specific
  time points
- [`seq_log()`](https://traitecoevo.github.io/plant/reference/seq_log.md)
  [`seq_log_range()`](https://traitecoevo.github.io/plant/reference/seq_log.md)
  [`seq_range()`](https://traitecoevo.github.io/plant/reference/seq_log.md)
  : Sequence in log space
- [`util_colour_set_opacity()`](https://traitecoevo.github.io/plant/reference/util_colour_set_opacity.md)
  : Make colours transparent

## Model registry

The equations and parameters as data, which documents render from.

- [`plant_registry()`](https://traitecoevo.github.io/plant/reference/plant_registry.md)
  : The model registry
- [`registry_equation()`](https://traitecoevo.github.io/plant/reference/registry_equation.md)
  : One equation's LaTeX, from the model registry
- [`model_size()`](https://traitecoevo.github.io/plant/reference/model_size.md)
  : What a model's size variable is

## FF16 model

- [`FF16_Environment()`](https://traitecoevo.github.io/plant/reference/FF16_Environment.md)
  [`K93_Environment()`](https://traitecoevo.github.io/plant/reference/FF16_Environment.md)
  : Create an FF16_Environment object.
- [`FF16_Model()`](https://traitecoevo.github.io/plant/reference/FF16_Model.md)
  : The FF16 model
- [`FF16_Individual()`](https://traitecoevo.github.io/plant/reference/FF16_individual.md)
  : Create a FF16 Individual
- [`FF16_expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  [`K93_expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  [`expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  [`TF24_expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  : Add additional state variables to the species component in output of
  a model.

## K93 model

- [`FF16_Environment()`](https://traitecoevo.github.io/plant/reference/FF16_Environment.md)
  [`K93_Environment()`](https://traitecoevo.github.io/plant/reference/FF16_Environment.md)
  : Create an FF16_Environment object.
- [`K93_Individual()`](https://traitecoevo.github.io/plant/reference/K93_Individual.md)
  : Create a K93 Individual or Node
- [`K93_Model()`](https://traitecoevo.github.io/plant/reference/K93_Model.md)
  : The K93 model
- [`FF16_expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  [`K93_expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  [`expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  [`TF24_expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  : Add additional state variables to the species component in output of
  a model.

## TF24 family of models

TF24 and its subclasses TF24f, TF24t and TF24w.

- [`TF24_Environment()`](https://traitecoevo.github.io/plant/reference/TF24_Environment.md)
  : Create an TF24_Environment object.
- [`TF24_H_ANCHOR`](https://traitecoevo.github.io/plant/reference/TF24_H_ANCHOR.md)
  : Height at which the stem hydraulic path is anchored \[m\].
- [`TF24_Individual()`](https://traitecoevo.github.io/plant/reference/TF24_Individual.md)
  : Create a TF24 Plant or Node
- [`TF24_Model()`](https://traitecoevo.github.io/plant/reference/TF24_Model.md)
  : The TF24 model
- [`TF24f_Model()`](https://traitecoevo.github.io/plant/reference/TF24f_Model.md)
  : The TF24f model
- [`TF24t_Model()`](https://traitecoevo.github.io/plant/reference/TF24t_Model.md)
  : The TF24t model
- [`TF24w_Model()`](https://traitecoevo.github.io/plant/reference/TF24w_Model.md)
  : The TF24w model
- [`FF16_expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  [`K93_expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  [`expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  [`TF24_expand_state()`](https://traitecoevo.github.io/plant/reference/expand_state.md)
  : Add additional state variables to the species component in output of
  a model.

## Internals

Classes and helpers exposed for testing and diagnosis.

- [`OdeControl()`](https://traitecoevo.github.io/plant/reference/OdeControl.md)
  : ODE Control parameters
- [`QK()`](https://traitecoevo.github.io/plant/reference/QK.md) :
  Gauss-Kronrod Quadrature
- [`Internals()`](https://traitecoevo.github.io/plant/reference/Internals.md)
  : Extract Internals from plant object
