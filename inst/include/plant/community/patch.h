// -*-c++-*-
#ifndef PLANT_PLANT_PATCH_H_
#define PLANT_PLANT_PATCH_H_

#include <plant/parameters.h>
#include <plant/community/patch_system.h>
#include <plant/community/species.h>
#include <plant/util.h>
#include <plant/parallel.h>
#include <plant/gradients/clamp_sites.h>
#include <odelia/ode_interface.hpp>
#include <odelia/sweep.hpp>
#include <odelia/ode_util.hpp> // odelia::util::stop_domain

#include <plant/disturbances/disturbance_regime.h>
#include <plant/numerics/with_slope.h>

#include <algorithm>
#include <cmath>
#include <concepts>
#include <limits>
#include <optional>
#include <sstream>
#include <map>
#include <memory>
#include <numeric> // std::accumulate
#include <string>
#include <utility> // std::pair

using namespace Rcpp;

namespace plant {

// A strategy whose inner solve makes a choice the state leaves open, and which keeps
// what it chose so a pass re-running the model over the same states places it rather
// than searching for it again. The patch hands down the address of the rate
// evaluation now running; a strategy with no such solve declares neither member and
// the forwarding compiles away.
template <typename T>
concept KeepsSolvedChoices =
  requires(T& s, typename T::solved_values& into,
           const typename T::solved_values& from) {
    s.store_solved(into);
    s.load_solved(from);
    s.end_solved();
  };

// A strategy whose cohorts can be rated on worker copies of it, several at
// once: it says so, and it is at double. An active scalar records onto one
// tape, so a patch at one rates its cohorts one after another whatever it is
// asked.
template <typename T>
concept RatesCohortsOnWorkers =
  std::same_as<typename T::value_type, double> &&
  requires { requires T::rates_cohorts_on_workers; };

// A strategy or environment named at scalar U: the type its own rebind returns.
// Named from the factory rather than from a second alias beside it, so there is
// one answer to "what is this at another scalar" and a type that cannot rebind
// says so here rather than further in.
//
// Written as a trait with a `void` fallback rather than a bare decltype alias,
// and for a compiler reason: clang substitutes a member template's declaration
// -- its default template arguments and its return type -- when the enclosing
// class is instantiated, where GCC defers until the member is used. A bare
// alias naming `X::rebind` is then a hard error the moment
// `Patch<K93_Model, ...>` exists, because K93 declares no `rebind`. The
// `void` fallback turns that into a type nothing instantiates, and
// `Patch::rebind` is constrained on it below.
template <typename X, typename U, typename = void>
struct at_scalar_impl { using type = void; };
template <typename X, typename U>
struct at_scalar_impl<X, U,
  std::void_t<decltype(std::declval<const X&>().template rebind<U>())>> {
  using type = decltype(std::declval<const X&>().template rebind<U>());
};
template <typename X, typename U>
using at_scalar = typename at_scalar_impl<X, U>::type;
// Both halves of a patch can be named at scalar U.
template <typename T, typename E, typename U>
concept PatchRebindable =
  !std::is_void_v<at_scalar<T, U>> && !std::is_void_v<at_scalar<E, U>>;

// An environment with soil layers: its first n_resources() states, which read
// the plants only through the uptake from each.
template <typename E>
concept HasSoil =
  requires(const E& e, double time, std::vector<typename E::value_type>& u) {
  { e.resource_uptake } -> std::convertible_to<std::vector<typename E::value_type>>;
  e.layer_rates(time, u, u, u);
  { e.rainfall_knots(time, time) } -> std::same_as<std::vector<double>>;
};

// The scalar a forward tangent runs on, and the two things done to one: set a
// direction, read the derivative it produced. Brought in here once, so no header
// in this package names the AD library at all -- and so that setting a direction
// on an adjoint scalar by mistake, which the library spells identically and
// answers with nothing, does not compile.
using tangent = odelia::ode::tangent_scalar<double>;
using odelia::ode::set_direction;
using odelia::ode::derivative_along;

// One accepted step. The state widens at an introduction, so the record is ragged.
// ⚠️ DOUBLES, NOT AN ENVIRONMENT. A recording is taken at `double` and handed to
// whatever scalar a later pass runs at -- the sweep lifts the system and replays
// the same rows -- so a recorded number that carried the working scalar could not
// be handed over at all. It is the same reason `leaf_solved_point` is a collar
// and an arm rather than a Leaf. And it is the cheap form besides: what an
// environment costs is its interpolant's adaptive builder and band-solve
// workspace, which no replay reads.
struct recorded_field {
  // What Environment::r_init_interpolators() reads: knots, values, slopes.
  std::vector<double> interpolators;
  // The environment's own ODE state -- for TF24 the soil water, which is half of
  // what a competitor competes for.
  std::vector<double> state;
  double time = 0.0;
  // Said rather than inferred from the two being empty: an environment with no
  // interpolant and no state of its own is a thing that exists.
  bool kept = false;
};

// One rate evaluation's record: what each species solved for, and the field it
// was taken in. Templated on the strategy's own recorded type rather than nested
// in Patch, so that a patch and the same patch lifted to an active scalar name
// ONE type -- see the alias in Patch for why that is load-bearing.
template <typename StrategySolved>
struct patch_solved_values {
  // Empty for a strategy that solves for nothing, which is what keeps this
  // well-formed for a patch whose state determines everything it does.
  std::vector<StrategySolved> strategies;
  recorded_field field;
};

// One step of a run as an invader reads it: the step, and the field each of its
// rate evaluations was taken in, by stage.
struct field_row : odelia::ode::schedule_row {
  std::array<recorded_field, odelia::ode::end_stage + 1> fields;
};

template <typename T, typename E>
class Patch : public PatchSystem<Patch<T,E>, T, E, Species<T,E>> {
  typedef PatchSystem<Patch<T,E>, T, E, Species<T,E>> base_type;
  friend base_type;
public:
  using typename base_type::value_type;
  using typename base_type::strategy_type;
  using typename base_type::environment_type;
  using typename base_type::individual_type;
  using typename base_type::species_type;
  using typename base_type::parameters_type;
  typedef Node<T,E>                   node_type;
  typedef typename strategy_type::ptr strategy_type_ptr;

  using base_type::size;
  using base_type::time;
  using base_type::height_max;
  using base_type::compute_competition;
  using base_type::compute_competition_and_slope;
  using base_type::at_species;
  using base_type::ode_size;
  using base_type::node_ode_size;
  using base_type::set_ode_state;
  using base_type::ode_state;

  Patch(parameters_type p, environment_type e, plant::Control c);
  void reset();

  // This patch at scalar U: strategies (already prepared), environment, node
  // structure, ODE state, and the birth stamps that divide the fecundity rate.
  // Constrained, so that for a strategy with no rebind (K93) the member does
  // not exist: odelia's `Rebindable` concept then reads false instead of
  // instantiating `Patch<void, void>`.
  template <class U>
    requires PatchRebindable<T, E, U>
  Patch<at_scalar<T, U>, at_scalar<E, U>> rebind() const;

  // Become what `from.rebind<value_type>()` would be, written into this patch:
  // the strategies, the node structure and birth stamps, the ODE state, the
  // environment and the field this patch reads. A reverse sweep holds one active
  // patch and brings it to each width through this, where a rebind would
  // construct a patch per insertion. rebind() is this applied to a freshly
  // constructed patch, so the two cannot list different members.
  //
  // `from` is a patch built from the same parameters as this one -- the patch
  // this one was rebound from, at another state -- since the parameters, the
  // node schedule and the disturbance regime are this patch's own and are not
  // rebuilt here.
  //
  // ⚠️ EQUAL TO A REBIND IN EVERY MEMBER A RECORDING READS. A member written
  // here only by some earlier width's evaluation is read at the next as that
  // width left it, finite and wrong. Like a rebind, it leaves the field and the
  // boundary node for the caller's next set_ode_state to build.
  template <typename T0, typename E0>
  void assign_from(const Patch<T0, E0>& from);


  // Every scalar's Patch is one class, so a rebind reaches the rebound patch's
  // members.
  template <typename, typename> friend class Patch;

  // PatchSystem's competition profile and its vertical derivative at z, for R,
  // which takes only doubles: value first, then slope.
  std::vector<double> r_compute_competition_and_slope(double z) const {
    const with_slope<value_type> fs =
      compute_competition_and_slope(z);
    return {odelia::util::to_passive(fs.value),
            odelia::util::to_passive(fs.slope)};
  }


  // * Lifetime fitness / offspring production
  // These are patch-level quantities: each integrates the per-node weighted
  // net reproduction over a species' node-introduction times.
  // One species' lifetime fitness integral at the scalar the patch carries:
  // the trapezium over its cohorts' birth dates of the survival-weighted
  // fecundity, each cohort scaled by `scalars` (one, or the birth rate at its
  // birth), plus what the top layer's cohorts produced after they were absorbed;
  // under an arrival weighting, the weighted mean over the window's cohorts
  // instead. `birth_scaled` says the scalars are the birth rate at each birth
  // date, so the top layer's seed output is read on the same scale. The two
  // R-facing double forms below are this with the derivative dropped, so the
  // number a sweep differentiates is the number R reports.
  value_type fitness_integral(size_t species_index,
                              const std::vector<value_type>& scalars,
                              bool birth_scaled = false) const;
  value_type net_reproduction_ratio_of(size_t species_index) const;
  value_type offspring_production_of(size_t species_index) const;

  // Offspring production: fitness scaled by the birth rate over time.
  std::vector<double> offspring_production() const;
  // Overall fitness (unscaled, scalars == 1).
  std::vector<double> net_reproduction_ratios() const;
  // Sum of offspring produced across all species.
  double total_offspring_production() const;
  // Per-node reproduction integration error for each species.
  std::vector<std::vector<double>> net_reproduction_ratio_errors() const;

  // * Schedule-refinement error collection
  // Accumulated across the run and cleared by reset(); see the definition.
  void collect_competition_errors(const std::vector<size_t>& added);
  // What drives schedule refinement; see the definition.
  std::vector<std::vector<double>> refinement_error_by_node() const;

  // The species gaining a node at one introduction. Named here because it is
  // this model's, not the solver's: a solver that walks a recording of this patch
  // never learns what an inserted entry is.
  using introduction = std::vector<size_t>;

  // The one insertion. One node per species named, stamped with the time it is
  // introduced at -- the time is an argument because it is the schedule's, and a
  // patch that reads it off its own clock inserts whatever the last load left
  // there. Brings the field and the rates up to date, because a node changes both.
  void introduce_nodes(const introduction& species_index, double time);

  // Whether the entry at `time` introduces nothing and acts only by censuses: a
  // stop and nothing more, which the absorbing layer must not take as a chance
  // to absorb, or a census would change the stand it observes. Read off the
  // scheduled actions, so the run and the insertion map decide alike.
  bool census_only_at(const introduction& species_index, double time) const {
    if (!species_index.empty() || !scheduled_actions) {
      return false;
    }
    bool any = false;
    for (const ScheduleEvent& action : *scheduled_actions) {
      if (util::identical(action.time_introduction(), time)) {
        if (action.type != EventType::Census) {
          return false;
        }
        any = true;
      }
    }
    return any;
  }

  // One species, for a caller building a patch by hand. The time is an argument
  // for the same reason: routed through the clock instead, every node of a
  // species shares a date and the grid the birth-date coordinate integrates over
  // is tied.
  void r_introduce_new_node(util::index species_index, double time) {
    introduce_nodes(introduction{species_index.check_bounds(size())}, time);
  }

  // Apply the insertion: the state before it in, the whole wider state out, and
  // nothing rebuilt. This is the map the sweep transposes, so it runs at whatever
  // scalar it is called on and loads the state itself rather than asking the
  // caller to. Pushing the nodes is how the wider state is computed, so this
  // patch is left holding it and a walk re-seats it below it.
  //
  // It is everything the run did at that instant: the scheduled actions there
  // first, in the order the run applied them, then the nodes. A recorded
  // insertion row holds the state after both, so a map leaving the actions out
  // is a different function from the run's -- the sweep would transpose the
  // wrong one, and a tangent walking the recording would run without them.
  //
  // The species are the schedule's, looked up by the time the insertion happened
  // -- which is what lets the solver ask for this knowing only a recorded time.
  template <typename It>
  void apply_insertion(double time, It x, std::vector<value_type>& y);
  // The same map for a caller naming the species itself, which a finite
  // difference of one insertion does.
  template <typename It>
  void apply_insertion(const introduction& species_index, double time, It x,
                       std::vector<value_type>& y);

  // Apply one non-introduction scheduled event. Called between
  // solver legs, so it may change state and ODE size but must not move the
  // clock -- the caller re-reads both with set_state_from_system(). An action
  // is free to reach the answer however it likes, including by integrating its
  // own fast sub-model over the event's nominal duration with the patch's
  // demography frozen; to this solver that is still one instantaneous jump.
  EventRecord apply_event(const ScheduleEvent& event);

  // What an event does to the state, at this patch's scalar, and what it reports
  // having applied: apply_event without the record and the field rebuild. The
  // run and the insertion map both act through it, so the two are one function.
  std::vector<double> apply_action(const ScheduleEvent& event);

  // Scale every selected node's density by phi, and report how many nodes were
  // touched. Shared by harvest and climate extremes, which differ only in how phi
  // is chosen per node -- so there is one place where a discrete removal meets
  // the state, and one place to get it right.
  //
  // Both accountings have to move together. On the birth-date coordinate the
  // model maintains log_density(t) = log(birth_rate) - mortality(t), because
  // log_density integrates -mortality_rate from log(birth_rate * pr_estab)
  // while mortality integrates +mortality_rate from -log(pr_estab). Moving
  // only log_density leaves fecundity undiscounted (it is weighted by
  // exp(-mortality) independently); moving only mortality leaves the standing
  // density untouched. Either way the two views of the same cohort disagree.
  // Returns {nodes_affected, density_removed} -- the count is bookkeeping, the
  // density is the quantity actually taken out.
  template <typename Select>
  std::pair<size_t, double> scale_node_densities(size_t species_index,
                                                 Select select);

  // Patch disturbance
  std::shared_ptr<Disturbance_Regime> survival_weighting;

  // * ODE interface
  // The size, time, state and rates are PatchSystem's, which owns the layout. The
  // rates are computed when they are asked for (before_ode_rates), not when a
  // state is loaded, which is what makes them always those of the state loaded,
  // however the caller arrived at it.
  //
  // How many auxiliary variables are we tracking. These are being collected but
  // are not part of core ode system
  size_t aux_size() const;
  // Retrieve auxillary variables and save into the ode solver
  template <typename It> It ode_aux(It it) const;
  // Hand them back, in the order ode_aux wrote them
  template <typename It> It set_ode_aux(It it);

  // The soil, as odelia's subsystem: the environment's first states, which come
  // last in the patch's. Not under private root-zone water: the
  // environment's column is then the bare ground, whose rates carry the
  // exchange pass's terms, and a substep would integrate it without them.
  static constexpr bool SoilSubsystem = HasSoil<E> && !HasPrivateWater<T>;
  odelia::ode::state_range subsystem() const requires SoilSubsystem {
    return {ode_size() - environment.ode_size(), environment.n_resources()};
  }
  // Where the rain changes form; a step that spans one substeps the soil.
  std::vector<double> subsystem_knots(double from, double to) const
    requires SoilSubsystem {
    return environment.rainfall_knots(from, to);
  }
  // Whether the substeps take the uptake at the layers' own water: with the
  // uptake from each layer, the layers' water where it was read and its slopes
  // in that water (Control::ode_soil_uptake_response). Only where a step can
  // substep the soil: the control has it substepped, or the rain has knots. A
  // given field takes them as zero, so that a run's recorded substeps replay
  // in its own field.
  bool soil_gives_uptake_response() const requires SoilSubsystem {
    return control.ode_soil_uptake_response &&
      (control.ode_soil_substep || environment.rainfall_varies());
  }
  // The step reads the slopes only at some of its evaluations, and tells the
  // patch which (odelia's SkipsExtraInputs); the others measure none.
  void set_extra_inputs_read(bool read) requires SoilSubsystem {
    extra_inputs_read_ = read;
  }
  // The uptake from each layer and, with soil_gives_uptake_response, each
  // layer's water and the uptake's slope from layer a in layer b's water at
  // [2 n + a n + b], zero where this evaluation measured none. The slopes are
  // values: a sweep reads them as constants.
  void subsystem_inputs(std::vector<value_type>& u) const requires SoilSubsystem {
    u = environment.resource_uptake;
    if (!soil_gives_uptake_response()) {
      return;
    }
    const size_t n = environment.n_resources();
    u.reserve(n * (n + 2));
    std::vector<double> potential_slope(n);
    for (size_t b = 0; b < n; ++b) {
      const value_type& theta = environment.vars.state(static_cast<int>(b));
      potential_slope[b] =
        environment.dpsi_dsoil_moist(odelia::util::to_passive(theta), b);
      u.push_back(theta);
    }
    const bool given = environment.uptake_response.size() == n * n;
    for (size_t a = 0; a < n; ++a) {
      for (size_t b = 0; b < n; ++b) {
        u.push_back(value_type(
          given ? environment.uptake_response[a * n + b] * potential_slope[b]
                : 0.0));
      }
    }
  }
  // Zero in a given field, whose soil does not move.
  template <class U>
  void subsystem_rates(double t, const std::vector<U>& theta,
                       const std::vector<U>& uptake,
                       std::vector<U>& rate) const requires SoilSubsystem {
    if (field_given()) {
      rate.assign(theta.size(), U(0.0));
      return;
    }
    const size_t n = theta.size();
    if (uptake.size() == n) {
      environment.layer_rates(t, theta, uptake, rate);
      return;
    }
    util::check_length(uptake.size(), n * (n + 2));
    std::vector<U> at_theta(uptake.begin(),
                            uptake.begin() + static_cast<std::ptrdiff_t>(n));
    for (size_t b = 0; b < n; ++b) {
      const U moved = theta[b] - uptake[n + b];
      for (size_t a = 0; a < n; ++a) {
        at_theta[a] += uptake[2 * n + a * n + b] * moved;
      }
    }
    environment.layer_rates(t, theta, at_theta, rate);
  }
  // The soil's inputs as the last rate evaluation left them, for R; empty
  // where the patch has no soil subsystem.
  std::vector<double> r_soil_subsystem_inputs() const {
    std::vector<double> ret;
    if constexpr (SoilSubsystem) {
      std::vector<value_type> u;
      subsystem_inputs(u);
      for (const value_type& v : u) {
        ret.push_back(odelia::util::to_passive(v));
      }
    }
    return ret;
  }


  // Every species' differentiable parameters, species-major: the order a trait
  // row is indexed in, answered once rather than walked by each caller.
  std::vector<typename T::value_type*> ad_parameters();

  // Every active value this patch holds, wherever it lives. A walk that keeps a
  // active patch across recordings hands each of these back before it clears the
  // tape, and the tape then says whether any was missed.
  //
  // `area` and the disturbance regime are not here: they are double. Nor are the
  // per-node error tallies, for the same reason.
  template <class F>
  void for_each_active(F&& f) {
    odelia::ode::visit_active(f, parameters, environment, species,
                              competition_capture);
  }

  size_t trait_adjoint_size() const;
  // The same order, named. Each name carries its species index, because
  // concatenating the strategies' own names repeats every one of them per
  // species and character indexing then resolves each to species one's column,
  // which an unknown-name check cannot see.
  std::vector<std::string> trait_adjoint_names() const;

  // The environment's own clamp tally. The site list is shared with the
  // strategy's, so a caller adds the two rather than reading them apart; this is
  // the one route to it, because the environment itself is not the caller's.
  clamp_counter& environment_clamps() const { return environment.clamps; }
  // And the light field's, which the environment holds and every model reads
  // through, so this one exists for every model.
  clamp_counter& light_field_clamps() const {
    return environment.light_availability.clamps;
  }

  // The insertion map's whole Jacobian, by forward tangent: one row per wider state entry
  // and one column per input, the state's entries first and the traits after.
  // Forming it entirely is what localises a disagreement to a cell, which a
  // contraction against the transpose cannot do.
  std::vector<std::vector<double>>
  introduction_jacobian(const std::vector<size_t>& species_index,
                        const std::vector<double>& state_before,
                        double time_before);

  // The strategy's own bound on its states, read by the solver: a step landing
  // on a state it refuses is rejected and retried smaller, rather than
  // committed and clamped by whoever reads it next. Walks the state vector in
  // the order ode_state writes it.
  bool ode_state_valid(const std::vector<double>& y) const;

  // Why ode_state_valid refused the last state it refused, and empty once it
  // accepts one. The solver reports only that a state was refused, so a run
  // that stops because it cannot leave one appends this to say which.
  const std::string& state_refusal() const { return state_refusal_; }

  // Each state's tolerance multiplier on an adaptive step: the soil's on its
  // layers and 1 elsewhere, whatever the step's start time.
  void tolerance_scales(double time, std::vector<double>& scales) const;

  // Returns state in structure format as opposed to single 
  // vector as given by ode_state
  Rcpp::List r_get_state() const;

  // One rate evaluation's extent, so every species that keeps a choice can reach
  // what the run chose here. Opened by the walk around the whole evaluation, which
  // is what puts it before the field build below -- the inflow condition's own leaf
  // solves happen in there -- and closes it however the evaluation leaves.
  // What one of this patch's rate evaluations solves for, in the order the run
  // made them: each species' own inner solves, and -- where a run was asked to
  // keep it -- the field the evaluation was taken in.
  //
  // ⚠️ THE FIELD IS WRITTEN, NEVER LOADED. A patch's field is recomputable from
  // its own state, so loading it back as a recorded double would sever the tape
  // there. It is kept for an invader, which reads it by stage and time (see
  // field_from_run()) and never solves it.
  // ⚠️ AN ALIAS AND NOT A NESTED STRUCT, because a nested struct of a class
  // template is a DISTINCT TYPE per instantiation -- so the sweep, which hands a
  // recording taken on the double patch to the patch lifted to an active scalar,
  // could not hand it over at all. The alias makes both name one type, which is
  // also what says a recorded value carries no scalar.
  using solved_values =
      patch_solved_values<odelia::ode::solved_values_t<strategy_type>>;

  void store_solved(solved_values& into, std::size_t stage) {
    if constexpr (KeepsSolvedChoices<strategy_type>) {
      into.strategies.resize(species.size());
      for (size_t i = 0; i < species.size(); ++i) {
        species[i].strategy_ptr()->store_solved(into.strategies[i]);
      }
    }
    // ⚠️ A DESTINATION, NOT A VALUE. The walk opens this extent BEFORE the state
    // is loaded, so the field does not exist yet; compute_environment() fills it.
    field_slot = keep_field ? &into.field : nullptr;
    this->stage = stage;
  }
  // ⚠️ THE SPECIES COUNT IS CHECKED, because it is the one thing a recorded list can
  // disagree with the patch about that would otherwise read as a species solving
  // nothing.
  void load_solved(const solved_values& from, std::size_t stage) {
    if constexpr (KeepsSolvedChoices<strategy_type>) {
      util::check_length(from.strategies.size(), species.size());
      for (size_t i = 0; i < species.size(); ++i) {
        species[i].strategy_ptr()->load_solved(from.strategies[i]);
      }
    }
    this->stage = stage;
  }
  void end_solved() {
    if constexpr (KeepsSolvedChoices<strategy_type>) {
      for (species_type& s : species) {
        s.strategy_ptr()->end_solved();
      }
    }
    field_slot = nullptr;
    stage.reset();
  }

  // How many workers rate this patch's cohorts: 1, the default, rates them one
  // after another as plant always has; more rates them on that many threads,
  // each cohort on a worker's copy of its strategy, with the same result (see
  // rate_cohorts_on_workers()). Below -1 deals them over that many copies on
  // one thread, for the tests (plant/parallel.h).
  void set_cohort_workers(int n) {
    cohort_workers_ = n;
    // Made here, so that every copy taken of this patch from now on -- the
    // solver's among them -- holds the one pool and reports the one count.
    if (n != 1 && !cohort_pool_) {
      cohort_pool_ = std::make_shared<cohort_worker_pool>();
    }
  }
  int cohort_workers() const { return cohort_workers_; }
  // How many cohort rate evaluations workers have made for this patch and its
  // copies. Counted because rating on workers changes no number: a run that
  // was asked for workers and one that quietly rated every cohort in the plain
  // loop are otherwise the same run.
  size_t cohorts_rated_on_workers() const {
    return cohort_pool_ ? cohort_pool_->rated : 0;
  }

  // Keep the field of every rate evaluation, so an invader can read it.
  void set_keep_field(bool keep) { keep_field = keep; }
  // Read the field of `run` at every rate evaluation, rather than build one from
  // this patch's own nodes; null builds its own again.
  void read_fields_of(std::shared_ptr<const std::vector<field_row>> run) {
    field_run = std::move(run);
  }

  // The field this patch is in now, packaged as a recording keeps one.
  recorded_field current_field() const {
    recorded_field f;
    f.interpolators = environment.get_interpolators_state();
    f.state.assign(environment.ode_size(), 0.0);
    environment.ode_state(f.state.begin());
    f.time = environment.time;
    f.kept = true;
    return f;
  }

  // Stand in `f` at every rate evaluation of every later run, whatever the
  // time: a stand at a fixed point makes one field, and an invader of it needs
  // that field and nothing recorded. The environment's own state is kept
  // with it -- its rates are zero -- so TF24's soil does not move either.
  // Survives reset(), unlike a recorded field, because the run that uses it
  // begins with one.
  //
  // ⚠️ HELD BY VALUE, NOT POINTED AT. A pointer into the patch's own member
  // dangles in every copy, and the solver integrates a copy.
  void use_constant_field(const recorded_field& f) { constant_field = f; }
  void clear_constant_field() { constant_field.reset(); }
  bool has_constant_field() const { return constant_field.has_value(); }
  // From R: use the field this patch makes from its own state now, as a
  // constant field.
  void r_use_current_field() {
    clear_constant_field();
    compute_environment();
    use_constant_field(current_field());
  }

  // A recorded state loaded as the run itself carries it. set_ode_state evaluates
  // the inflow condition in the field that leaves the boundary interval off, then
  // rebuilds the field including it; the run then rates the nodes and evaluates
  // the condition a second time, in that second field. It is the second value an
  // introduced node inherits and the census reads, so reloading a state without it
  // linearises a boundary node the trajectory never carried.
  template <typename It> It set_state_and_boundary(It it, double time);

  // The same, at the node structure the record describes: whatever the patch was
  // initialised with, plus one node per species named by each of the first `applied`
  // insertions, each stamped with the recorded time it was inserted at.
  //
  // A reconciliation rather than a sequence of insertions and removals, so it is
  // idempotent: being at a recorded step twice is being there once, and a walk
  // can be run again over a recording it has already walked. Every node the
  // structure gains carries three numbers that are not ODE state -- its birth
  // date, and the patch density and survival there -- and all three are functions
  // of the time it was inserted at, which is why the record needs to hold only
  // WHICH species gained a node after which step.
  void set_recorded_state(const std::vector<value_type>& y, double time);

  // The species this patch is introduced at `time`, off the schedule it is run
  // from. Equality on a scheduled time is exact: the run steps TO an
  // introduction, so a recorded step at one carries that same double.
  // The schedule this patch introduces nodes on. Held because a walk over a
  // recording works out the shape at a step from it, and set here rather than
  // only at construction because a caller may change the schedule between runs
  // -- and then the plan a reconciliation reads has to be the one the run took.
  void set_introduction_times(const std::vector<std::vector<double>>& times) {
    parameters.node_schedule_times = times;
  }
  // The actions the run applies at its insertions, held for the same reason:
  // the insertion map applies them, and a walk knows only a recorded time. In
  // schedule order, which within an instant is the order they are applied in.
  // Shared and immutable, so a sweep's reseats and rebinds copy a pointer
  // rather than the list.
  void set_scheduled_actions(std::vector<ScheduleEvent> actions) {
    scheduled_actions =
      std::make_shared<const std::vector<ScheduleEvent>>(std::move(actions));
  }

  introduction introduced_at(double time) const;
  // How many nodes species `i` holds at a recorded `time`: what it was initialised
  // with, plus the introductions strictly below. Strictly, because an
  // introduction at `time` follows the step recorded there.
  size_t nodes_at(size_t i, double time) const;
  // Become that shape, stamping what it gains with the date the schedule gives.
  void reshape_to(double time);

  // The inflow condition alone, in the field as it now stands. Public because the
  // two evaluations above have to be taken one at a time to be told apart.
  void compute_boundary_nodes();

  // Refuses initial conditions whose per-node log-density rates are so large
  // they would drive densities to non-finite values within a few steps. Asked
  // by the runner as a run begins (DeterministicPatchRunner::check_initial_state),
  // not here at reset: a state exported from a run is one the run was
  // integrating, and after a large seed release its youngest cohorts thin
  // faster than this allows.
  void check_initial_density_rates() const;

  // * R interface
  // Data accessors:
  double r_density(double time) const {return survival_weighting->r_density(time);}
  double r_pr_survival(double time) const {return survival_weighting->pr_survival(time);}
  double r_disturbance_mean_interval() const {return survival_weighting->r_mean_interval();}
  double r_survival_weighting_cdf(double time) const {return survival_weighting->cdf(time);}
  double r_survival_weighting_icdf(double prob) const {return survival_weighting->icdf(prob);}

  // The per-node competition (light) error for one species: the per-step
  // sample collect_competition_errors() accumulates. Exposed so a test can
  // rebuild the refinement signal by hand. It is scaled by the total
  // competition effect, compute_competition(0.0), which already divides by
  // the patch area, so no further area scaling is needed; the collector reads
  // it through this same path.
  std::vector<double> competition_effect_error_by_node(size_t species_index) const;
  std::vector<double> r_compute_competition_effect_error_by_node_for_species_i(util::index species_index) const {
    return competition_effect_error_by_node(species_index.check_bounds(size()));
  }
  void r_set_time(double time);
  void r_set_state(double time,
                   const std::vector<double>& state,
                   const std::vector<size_t>& n,
                   const std::vector<double>& light_availability);
  // This is only here because it wraps a private function.
  void r_compute_environment() {compute_environment();}

  void overwrite_strategies(std::vector<strategy_type> strategies);
  // Become the patch these parameters describe, in the environment and under
  // the control this one has: their strategies, their regime, and the state
  // they initialise the next reset() from. What an invasion needs, because an
  // invader is a different community in the resident's world: replacing only
  // the strategies left this patch initialising itself from the RESIDENT's exported
  // state at every reset, so an invader of a resumed resident started as a copy
  // of the resident's stand. Invisible from empty, where there is nothing to
  // initialise.
  void overwrite_parameters(const parameters_type& p);

private:
  // What state_refusal() returns: a diagnostic, written by a const check.
  mutable std::string state_refusal_;

  using base_type::parameters;
  using base_type::area;
  using base_type::environment;
  using base_type::species;
  using base_type::control;

  // PatchSystem's hooks. A loaded state is checked and its field built; the rates
  // wait until they are asked for; and a field read from outside moves nothing.
  void after_set_ode_state() {
    // Catch a runaway size-density equation (non-finite cohort density or
    // environment state) before it feeds into competition, resource uptake, or
    // physiology below and surfaces as an opaque downstream error.
    check_finite_ode_state();
    // Build the field the rates will be taken in.
    compute_environment();
  }
  void before_ode_rates() { compute_rates(); }
  bool environment_is_given() const { return field_given(); }
  // Every node load_state() makes is a copy of the boundary node, so they all
  // carry the same birth date and the ODE state does not restore it (it is
  // bookkeeping, not a state variable). Fine for the height coordinate; fatal
  // for the birth-date one, which uses these times as its quadrature grid.
  void check_loaded_nodes() const { check_birth_dates_distinct(); }

  // A patch whose species take the prepared strategies given, rather than
  // preparing the ones in the parameters. rebind's only route in.
  Patch(parameters_type p, environment_type e, plant::Control c,
        const std::vector<strategy_type_ptr>& prepared);

  // What each species' reduction had accumulated at each knot before its
  // closing trapezium, kept from the field built without the boundary interval
  // so the field built with it costs one trapezium per knot rather than a second
  // walk over every node.
  std::vector<std::vector<typename species_type::competition_split>>
    competition_capture;
  void compute_environment_excl_capturing();
  void compute_environment_closing();

  void compute_environment();
  void compute_rates();

  // See set_cohort_workers().
  int cohort_workers_ = 1;
  // See set_extra_inputs_read(): true outside a step's stages.
  bool extra_inputs_read_ = true;
  // Fewer cohorts than this for each worker and they are rated one after
  // another: sharing them out would cost more than it saves.
  static constexpr size_t cohorts_per_worker_min = 4;
  // One worker's copies: a copy of each species' strategy, whether each is this
  // evaluation's yet, and where the clamps it notes on the shared environment
  // are counted.
  struct cohort_worker {
    std::vector<strategy_type_ptr> strategy;
    std::vector<char> refreshed;
    util::worker_context context;
  };
  struct cohort_place {
    size_t species, node;
  };
  struct cohort_worker_pool {
    std::vector<cohort_worker> workers;
    // Scratch: the cohorts this evaluation hands to workers.
    std::vector<cohort_place> cohorts;
    // Where each species' own loop carries on from, after the workers.
    std::vector<size_t> first_node;
    // See cohorts_rated_on_workers().
    size_t rated = 0;
  };
  // Shared by every copy of this patch, as the strategies are, and rebuilt
  // where it does not fit the patch that reaches for it. Nothing in it outlives
  // one rate evaluation: every copy in it is assigned afresh before it is used.
  std::shared_ptr<cohort_worker_pool> cohort_pool_;
  // Rates every species' cohorts up to its last rated one on worker copies, and
  // returns where each species is to carry on from. Null, with nothing changed
  // that a caller can see, where the cohorts are to be rated one after another.
  const std::vector<size_t>* rate_cohorts_on_workers(double pr_patch_survival);

  // See set_scheduled_actions(). Null where none were set, which is none.
  std::shared_ptr<const std::vector<ScheduleEvent>> scheduled_actions;

  // Set where a run is asked to keep its field, read by store_solved().
  bool keep_field = false;
  // Where this rate evaluation's field is written, or null where it is not kept.
  recorded_field* field_slot = nullptr;
  // The run whose field this patch reads, or null where it builds its own. Shared,
  // so every copy of the patch -- the solver's, a rebound one, R's -- keeps the
  // run it reads alive.
  std::shared_ptr<const std::vector<field_row>> field_run;
  // This rate evaluation's stage in its step's row; none outside a step, where the
  // patch is at a recorded state.
  std::optional<std::size_t> stage;
  const recorded_field& field_from_run() const;
  bool field_given() const { return constant_field || field_run != nullptr; }
  // See use_constant_field(). Takes precedence over a field read from a recording.
  std::optional<recorded_field> constant_field;

  // Initialise the patch from parameters.initial_state (nodes + birth bookkeeping)
  // when present; called from reset(). Sets environment.time = initial_time.
  void set_initial_state();
  // Guard against the size-density equations running away mid-integration: a cohort
  // density (exp(log_density)) or an environment state (e.g. TF24 soil water)
  // going non-finite. Called each derivs evaluation, before the non-finite
  // value can propagate into competition, resource uptake, or physiology and
  // surface as an opaque downstream error.
  void check_finite_ode_state() const;
  // The private-water passes; reached only for HasPrivateWater<T>.
  void private_water_aggregates();
  // A pulse of `depth` into `layer` with private water: every column takes it,
  // each capped at what its own layer can hold. The environment's column books
  // its own accepted depth and excess as though it were the whole patch; the
  // accumulators are then corrected to the area-weighted totals, which are
  // returned as {accepted, excess} for the event record.
  std::vector<double> private_water_pulse(size_t layer, double depth);
  void private_water_exchange(const std::vector<value_type>& resource_depletion);
  // How the uptake from each soil layer changes with each layer's potential,
  // summed over the species and per unit area as the uptake is. All zero, and
  // counted, where a plant's leaf gave no slope: the substeps then hold the
  // uptake on its line, which the step's coupling error bounds, where a
  // partial sum would be a wrong slope it cannot see.
  std::vector<double> uptake_response() const requires SoilSubsystem;
  // The coordinate this model's densities are carried in, Control's "auto"
  // resolved against the strategy (see control.h).
  bool density_in_birth_date() const {
    return plant::density_in_birth_date(control,
                                        T::density_in_birth_date_default);
  }
  // The top layer rests on density only ever falling, which holds on the
  // birth-date coordinate alone: on the height coordinate the transport term
  // can raise it. Refused at construction, where the control is first seen.
  void check_retirement_coordinate() const {
    // A negative or NaN epsilon would read as "off" below, silently.
    if (!(control.absorb_epsilon >= 0.0)) {
      util::stop("control$absorb_epsilon must be zero (off) or in (0, 0.5)");
    }
    // A private root-zone column feeds back into growth through the leaf's
    // supply, and on the height coordinate the density rate's growth-gradient
    // term holds every other state fixed while it perturbs height, which
    // is then the wrong derivative. The birth-date coordinate has no such term.
    if constexpr (HasPrivateWater<T>) {
      if (!density_in_birth_date()) {
        util::stop("TF24w's private root-zone water needs the birth-date "
                   "size-density coordinate (control$node_density_coordinate "
                   "= \"birth_date\" or \"auto\")");
      }
    }
    if (control.absorb_epsilon > 0.0) {
      if (!density_in_birth_date()) {
        util::stop("control$absorb_epsilon needs the birth-date size-density "
                   "coordinate (control$node_density_coordinate = "
                   "\"birth_date\")");
      }
      if (!(control.absorb_epsilon < 0.5)) {
        util::stop("control$absorb_epsilon must lie in (0, 0.5): it is the "
                   "fraction of maximal allocation to reproduction not yet "
                   "reached at the absorbing height");
      }
      if constexpr (!HasAsymptoticHeight<T>) {
        util::stop("control$absorb_epsilon needs a strategy that declares an "
                   "asymptotic height, and this one does not");
      } else {
        // A strategy answers NaN where its allocation curve has no such height
        // (a_f2 <= 0: allocation to reproduction does not rise with height). A
        // height that is not positive and finite would absorb nothing or every
        // cohort bar the youngest.
        for (const strategy_type& st : parameters.strategies) {
          const double h = odelia::util::to_passive(
              st.asymptotic_height(control.absorb_epsilon));
          if (!(h > 0.0) || !util::is_finite(h)) {
            util::stop("The absorbing height is " + util::to_string(h) +
                       " for a strategy, from hmat and a_f2: it needs a "
                       "positive hmat and a positive a_f2");
          }
        }
      }
    }
  }
  // Guard the birth-date coordinate's quadrature grid: it is the per-node
  // introduction times, so nodes sharing one give zero-width intervals that drop
  // silently out of the integral. Reached by a schedule carrying a repeated time
  // and by a patch whose nodes were initialised or imported without per-node times.
  void check_birth_dates_distinct() const;

  // One node per species named, stamped from the time alone. The insertion and
  // the reconciling loader share it, so a node the run made and a node a walk
  // rebuilt are stamped by the same expression.
  void push_nodes(const introduction& species_index, double time);

  // The absorbing half of an introduction instant: every cohort that has
  // reached its species' asymptotic height goes into the top layer
  // (Species::absorb_tall) before the new cohort is pushed. Part of the
  // insertion map and of nothing else, so a pinned run or a sweep that applies the
  // map applies this too, and a reconciliation that only rebuilds the shape
  // (reshape_to) does not -- the state it loads already carries the zeros and
  // the layer. A no-op with control.absorb_epsilon zero.
  void absorb_tall();

  // Per-species running max of the competition error per node, accumulated
  // across the run via collect_competition_errors(). Entries start at -Inf and
  // ignore NA contributions, matching apply(., 2, max, na.rm=TRUE) in R.
  std::vector<std::vector<double>> competition_error_by_node;
};

template <typename T, typename E>
Patch<T,E>::Patch(parameters_type p, environment_type e, Control c)
  : base_type(p, e, c, 1.0) {

  parameters.validate();
  validate_ode_tolerances(control);

  // The validated member, not the argument: validate() derives the regime from
  // fitness_weighting and max_patch_lifetime, so an argument whose lifetime was
  // assigned after its own construction still carries the regime of the lifetime
  // it was constructed with.
  survival_weighting = parameters.disturbance;
  check_retirement_coordinate();

  // Configure the light profile's shading model before the first
  // compute_environment() in reset(). No-op for environments without a light
  // profile (only FF16 implements alternative shading models).
  environment.set_shading_model(control.shading_model,
                                control.ppa_layer_optical_depth,
                                control.ppa_layer_smoothing);

  this->add_strategies(parameters.strategies);

  reset();
}

template <typename T, typename E>
Patch<T,E>::Patch(parameters_type p, environment_type e, Control c,
                  const std::vector<strategy_type_ptr>& prepared)
  : base_type(p, e, c, 1.0) {

  parameters.validate();
  validate_ode_tolerances(control);

  survival_weighting = parameters.disturbance;
  check_retirement_coordinate();

  environment.set_shading_model(control.shading_model,
                                control.ppa_layer_optical_depth,
                                control.ppa_layer_smoothing);

  for (const strategy_type_ptr& s : prepared) {
    species.push_back(Species<T,E>(s));
  }

  reset();
}

template <typename T, typename E>
template <class U>
  requires PatchRebindable<T, E, U>
Patch<at_scalar<T, U>, at_scalar<E, U>> Patch<T,E>::rebind() const {
  using T2 = at_scalar<T, U>;
  using E2 = at_scalar<E, U>;
  // What a rebound patch reads, and nothing else. fitness_weighting and
  // max_patch_lifetime are read by validate(), which the constructor below runs
  // to rebuild the disturbance regime: without them the rebound patch gets a
  // different one, pr_patch_survival moves, and the fecundity rates differ with
  // nothing raised. node_schedule_times is length-checked there too.
  //
  // Left behind: ode_times and ode_step_sizes, which are a record of the last
  // run rather than configuration and are read only by make_schedule, and
  // n_patches, which nothing reads, so a rebind copies no trajectory into an
  // object that never looks at it.
  Parameters<T2,E2> p2;
  p2.fitness_weighting = parameters.fitness_weighting;
  p2.max_patch_lifetime = parameters.max_patch_lifetime;
  // The fitness window is built from these four by the same validate(): left
  // behind, a "window" fitness_weighting would refuse to build at all, and a copy
  // that defaulted them silently would weight the rebound patch differently.
  p2.fitness_window_start = parameters.fitness_window_start;
  p2.fitness_window_end = parameters.fitness_window_end;
  p2.fitness_window_weight_x = parameters.fitness_window_weight_x;
  p2.fitness_window_weight_y = parameters.fitness_window_weight_y;
  p2.node_schedule_times_default = parameters.node_schedule_times_default;
  p2.node_schedule_times = parameters.node_schedule_times;
  p2.initial_time = parameters.initial_time;
  p2.strategy_default = parameters.strategy_default.template rebind<U>();

  // The strategies the species run, not the ones in the parameters: those are
  // the prepared copies, and preparing again is refused at an active scalar.
  std::vector<typename T2::ptr> prepared;
  for (const species_type& s : species) {
    prepared.push_back(std::make_shared<T2>(
      s.strategy_ptr()->template rebind<U>()));
    p2.strategies.push_back(*prepared.back());
  }

  Patch<T2,E2> out(p2, environment.template rebind<U>(), control, prepared);
  out.assign_from(*this);
  return out;
}

template <typename T, typename E>
template <typename T0, typename E0>
void Patch<T,E>::assign_from(const Patch<T0,E0>& from) {
  util::check_length(from.species.size(), species.size());
  area = from.area;
  control = from.control;
  scheduled_actions = from.scheduled_actions;
  for (size_t i = 0; i < species.size(); ++i) {
    // The strategy object stays where it is, so every node pointing at it reads
    // the values written; a TF24 strategy's leaf is copied with them.
    species[i].strategy_ptr()->assign_from(*from.species[i].strategy_ptr());
    while (species[i].size() > from.species[i].size()) {
      species[i].remove_newest_node();
    }
    while (species[i].size() < from.species[i].size()) {
      species[i].introduce_new_node();
    }
    species[i].set_established_count(from.species[i].established_count());
    // Not in the ODE state, and pr_patch_survival_at_birth divides the
    // fecundity rate: without these the rates differ.
    species[i].set_birth_state(from.species[i].node_times(),
                               from.species[i].r_patch_densities(),
                               from.species[i].r_pr_patch_survival_at_birth());
  }

  std::vector<value_type> node_state(from.node_ode_size());
  odelia::ode::ode_state(from.species.begin(), from.species.end(),
                         node_state.begin());
  odelia::ode::set_ode_state(species.begin(), species.end(), node_state.begin());

  // A fresh environment at this scalar, the one a rebind is constructed with:
  // the current soil state, and none of the caches a previous width's
  // evaluations left.
  environment = from.environment.template rebind<value_type>();
  environment.set_shading_model(control.shading_model,
                                control.ppa_layer_optical_depth,
                                control.ppa_layer_smoothing);
  // A rebound patch keeps no field and stands in none.
  keep_field = false;
  constant_field.reset();
  field_run = from.field_run;
  field_slot = nullptr;
  stage.reset();
  // The field and the boundary node are left to the caller. Every caller sets a
  // state through set_ode_state or set_state_and_boundary before reading
  // either, and both rebuild the field and re-evaluate the inflow condition, so
  // computing them here solves the boundary leaf twice per right-hand side and
  // then discards it. A caller that reads before setting gets an unbuilt field.
}

template <typename T, typename E>
void Patch<T,E>::overwrite_strategies(std::vector<strategy_type> strategies) {
  species.clear();
  this->add_strategies(strategies);
}

template <typename T, typename E>
void Patch<T,E>::overwrite_parameters(const parameters_type& p) {
  parameters = p;
  // As the constructor does: the validated member carries the regime.
  parameters.validate();
  survival_weighting = parameters.disturbance;
  // The invaders' strategies are checked as the constructor checks the
  // residents': an absorbing height they cannot have would absorb every cohort.
  check_retirement_coordinate();
  overwrite_strategies(parameters.strategies);
}

template <typename T, typename E>
void Patch<T,E>::reset() {
  field_slot = nullptr;
   for (auto& s : species) {
    s.clear();
    // allocate variables for tracking resource consumption
    s.resize_consumption_rates(environment.n_resources());
  }

  // compute ephemeral effects like light_availability
  environment.clear();
  // clear() put the clock at zero. A patch that starts later than that -- an
  // invader resumed into a resident's window, with no cohorts of its own yet --
  // starts at the time its parameters name, and the field and rates below are
  // built at that time. set_initial_state() sets the same clock for an initialised
  // patch, and the default is zero, so a run from empty is unchanged.
  environment.time = parameters.initial_time;

  if (!parameters.initial_state.empty()) {
    // Initialise the patch from an exported state / initial size distribution.
    // set_initial_state() does its own compute_environment()/compute_rates at
    // the real node heights, so skip the empty-patch path.
    set_initial_state();
  } else {
    compute_environment();

    // compute effects of resource consumption
    compute_rates();
  }

  // clear accumulated per-node competition error
  competition_error_by_node.assign(species.size(), {});

}

// Initialise the patch from parameters.initial_state. Introduces the requested number
// of nodes per species, loads the flat ODE state (nodes + environment) at the
// resume time, restores per-node birth bookkeeping (not part of the ODE state
// but feeds the rates and lifetime-fitness integrals), then computes the
// environment and rates. We load the state directly, rather than via the
// double-arg set_ode_state, so the first environment build reads node heights
// that exist.
template <typename T, typename E>
void Patch<T,E>::set_initial_state() {
  const size_t n_species = species.size();
  util::check_length(parameters.n_initial_cohorts.size(), n_species);

  this->introduce_nodes_by_count(parameters.n_initial_cohorts);
  const size_t total_nodes =
    std::accumulate(parameters.n_initial_cohorts.begin(),
                    parameters.n_initial_cohorts.end(), size_t(0));

  // Load the flat ODE state (all nodes, then environment), without the field
  // and the checks set_ode_state() adds: those follow the birth bookkeeping.
  util::check_length(parameters.initial_state.size(), ode_size());
  this->write_ode_state(parameters.initial_state.begin(),
                        parameters.initial_time);

  // Restore birth bookkeeping per node, sliced per species from the flat
  // parameter vectors. Skipped (left at defaults) when not supplied, e.g. a
  // from-scratch distribution initialised at patch age 0.
  if (!parameters.initial_node_times.empty()) {
    util::check_length(parameters.initial_node_times.size(), total_nodes);
    util::check_length(parameters.initial_patch_density.size(), total_nodes);
    util::check_length(parameters.initial_pr_patch_survival.size(), total_nodes);
    auto t_it = parameters.initial_node_times.begin();
    auto d_it = parameters.initial_patch_density.begin();
    auto s_it = parameters.initial_pr_patch_survival.begin();
    for (size_t i = 0; i < n_species; ++i) {
      const size_t n = parameters.n_initial_cohorts[i];
      const std::vector<double> times(t_it, t_it + n);
      // The patch density and survival at birth are THIS run's regime read at
      // the birth date, not the stamps the exporting run made. A cohort initialised
      // from a burn-in into a fitness window is born before the window and
      // weighs nothing in it, where the burn-in stamped it one; and a resumed
      // run whose regime differs (a Weibull over a longer lifetime) divides its
      // own patch survival by the survival at birth, so both have to be its
      // own. Under the regime that stamped them they are the same numbers. The
      // exported stamps are read only for their lengths.
      std::vector<double> patch_density(n), pr_survival(n);
      for (size_t k = 0; k < n; ++k) {
        patch_density[k] = survival_weighting->density(times[k]);
        pr_survival[k] = survival_weighting->pr_survival(times[k]);
      }
      species[i].set_birth_state(times, patch_density, pr_survival);
      t_it += n;
      d_it += n;
      s_it += n;
    }
  }
  // A state written by hand carries the densities it gives: no node of it
  // takes in establishment, which is accounted from its first introduction on.
  if (parameters.initial_established) {
    for (auto& s : species) {
      s.mark_established();
    }
  }

  check_birth_dates_distinct();

  // Build the environment from the real node heights and compute rates for the
  // initialised population.
  compute_environment();
  compute_rates();
}

template <typename T, typename E>
void Patch<T,E>::check_initial_density_rates() const {
  for (const auto& s : species) {
    std::vector<double> rates = s.r_log_density_rates();
    if (std::any_of(rates.begin(), rates.end(),
                    [](double v) { return v < -100; })) {
      util::stop("Rates of initial node densities exceed ~1e43 and will likely "
                 "produce non-finite densities; provide more plausible initial "
                 "conditions (smaller sizes and/or lower densities).");
    }
  }
}

template <typename T, typename E>
void Patch<T,E>::check_birth_dates_distinct() const {
  for (size_t i = 0; i < species.size(); ++i) {
    // Only the birth-date coordinate integrates over these times. On the height
    // path they feed the lifetime-fitness integral after the run, where a
    // repeated time has always been tolerated.
    if (!species[i].density_in_birth_date()) {
      continue;
    }
    if (!species[i].birth_dates_are_distinct()) {
      const std::vector<double> times = species[i].node_times();
      double repeated = times.empty() ? 0.0 : times.front();
      for (size_t k = 1; k < times.size(); ++k) {
        if (times[k] == times[k - 1]) {
          repeated = times[k];
          break;
        }
      }
      util::stop("Species " + util::to_string(i + 1) + " has nodes sharing an "
                 "introduction time (" + util::to_string(repeated) + "), which "
                 "the birth-date size-density coordinate integrates over: the "
                 "repeated nodes span zero width and drop out of the competition "
                 "and resource integrals. Remove the repeat from the node "
                 "schedule, supply per-node introduction times "
                 "(parameters$initial_node_times) with an initial state, or run "
                 "with control$node_density_coordinate = \"height\".");
    }
  }
}

template <typename T, typename E>
void Patch<T,E>::check_finite_ode_state() const {
  // The two failure modes of the same runaway, caught here, per stage, so the
  // stepper rejects the stage that reached them and a run that cannot leave
  // them stops with an actionable message instead of an opaque downstream one:
  //
  //  (1) A cohort density overflowing to +Inf, which then poisons the
  //      competition integral ("Non-finite contribution").
  //  (2) The coupled environment state (TF24 soil water) going non-finite,
  //      because the density-weighted resource uptake diverges as density
  //      grows; the RK stage arithmetic can produce a non-finite soil state a
  //      step before density itself overflows, surfacing as a non-finite soil
  //      potential ("non-finite psi_soil").
  //
  // Density ceiling (log density 50, about 5e21): already unphysical, and
  // well short of where a density drives non-finite values. Catching the
  // runaway at this magnitude -- before density reaches a literal +Inf --
  // widens coverage of mode (1) and heads off some instances of mode (2).
  const double log_density_ceiling = 50.0;
  for (size_t i = 0; i < species.size(); ++i) {
    for (auto it = species[i].node_begin(); it != species[i].node_end(); ++it) {
      if (!util::is_finite(it->density_value()) ||
          it->log_density_value() > log_density_ceiling) {
        // The size-density characteristic equation integrates
        //   d(log density)/dt = -d(growth)/d(height) - mortality
        // (see Node::compute_rates). When growth rate falls steeply with size
        // -- e.g. a cohort hitting an extreme drought trough -- the gradient
        // term can spike sharply positive, so log_density integrates upward
        // until density = exp(log_density) overflows to +Inf. The individual's
        // physiology (height, leaf area, per-individual competition) stays
        // finite; it is the cohort *density* that blows up.
        //
        // ⚠️ A REJECTION, NOT A FAILURE, ON BOTH COORDINATES. This runs per
        // stage, and a stage above the ceiling is usually the stepper's own
        // overshoot: on the birth-date coordinate the rate is -mortality and
        // nothing raises a density, so a stage straddling a dying cohort's
        // rates switching off (its log density underflowing, or its hazard
        // reaching establishment_failure_hazard) turns a rate of order 1e3 per
        // year into a log density of +800 at a trial stage; on the height
        // coordinate most stands that reach the ceiling at the default
        // tolerance run at a tighter one, which is the same overshoot. A
        // shorter step does not straddle as far, so hand it to the stepper.
        // A genuine runaway, where the divergence is in the equations, still
        // ends the run: the stepper shrinks to its minimum step and stops with
        // this message, rather than letting the +Inf propagate into the
        // competition integral or the resource uptake.
        const std::string msg =
          "Non-finite cohort density in the size-density "
          "(characteristic) equations: species " +
          util::to_string(i + 1) + " has a node with density=" +
          util::to_string(it->get_density()) + " (log_density=" +
          util::to_string(it->get_log_density()) + ", height=" +
          util::to_string(it->height()) + ") at time=" +
          util::to_string(environment.time) +
          ". The density derivative -d(growth)/d(height) - mortality "
          "can grow without bound when growth rate falls steeply with "
          "size under rapidly changing or extreme environmental "
          "forcing, driving density to overflow. Try a shorter "
          "max_patch_lifetime or less extreme environmental drivers.";
        odelia::util::stop_domain(msg);
      }
    }
  }

  // The top layer's numbers, which no node above reads. A rejection, as for the
  // stage overshoot above: the layer's density decays linearly, and a stage can
  // carry it past where the step will land.
  for (size_t i = 0; i < species.size(); ++i) {
    if (species[i].top_on() && !species[i].top_finite()) {
      odelia::util::stop_domain("Non-finite top layer in species " +
                                util::to_string(i + 1) + " at time=" +
                                util::to_string(environment.time));
    }
  }

  // Mode (2): a non-finite environment state, read through the ODE interface so
  // an environment with no integrated state contributes an empty loop rather
  // than a special case. For TF24 these are the per-depth soil-water states.
  // Double, not the working scalar: this reads the state to test it for
  // finiteness and never differentiates it, and the iterator write converts on
  // the way out. Held at the working scalar it would be a slot per entry per
  // stage for a value flattened on the next line.
  std::vector<double> env_state(environment.ode_size());
  environment.ode_state(env_state.begin());
  for (size_t i = 0; i < env_state.size(); ++i) {
    const double state_i = env_state[i];
    if (!util::is_finite(state_i)) {
      // A rejection, not a failure: measured, every observed TF24 soil
      // excursion is explicit-integrator overshoot across a discrete change and
      // not a defect in the balance -- hand it to the stepper to shrink and
      // retry rather than failing the run.
      odelia::util::stop_domain("Non-finite environment state (index " + util::to_string(i) +
                 " = " + util::to_string(state_i) + ") at time=" +
                 util::to_string(environment.time) +
                 ". For TF24 this is a soil-water state driven non-finite by the "
                 "density-weighted resource uptake as a cohort density runs away "
                 "in the size-density equations (the same failure that "
                 "otherwise overflows density to +Inf; see #550). Try a shorter "
                 "max_patch_lifetime or less extreme environmental drivers.");
    }
  }
}

template <typename T, typename E>
std::vector<double> Patch<T,E>::competition_effect_error_by_node(size_t species_index) const {
  const double tot_competition_effect =
    odelia::util::to_passive(compute_competition(0.0));
  return species[species_index].r_compute_competition_effect_by_nodes_error(tot_competition_effect);
}

// Integrate over lifetime fitness of individual nodes, scaled per node.
template <typename T, typename E>
typename Patch<T,E>::value_type Patch<T,E>::fitness_integral(
    size_t species_index, std::vector<value_type> const& scalars,
    bool birth_scaled) const {
  const std::vector<value_type> net_prod =
    species[species_index].weighted_fecundity_by_node();
  auto const times = species[species_index].node_times();
  auto net_prod_scaled = std::vector<value_type>(times.size());
  for (size_t i = 0; i < times.size(); ++i) {
    net_prod_scaled[i] = net_prod[i] * scalars[i];
  }
  if (!survival_weighting->is_arrival_weighting()) {
    // Fewer than two cohorts span no birth-date interval, so the integral is
    // undefined. NaN rather than a throw, as for a window with no cohort: every
    // stand metric is evaluated together, and a census of a stand holding a
    // one-cohort species (a constant-field invader) would otherwise fail on a
    // fitness nobody asked for.
    if (times.size() < 2) {
      return value_type(std::numeric_limits<double>::quiet_NaN());
    }
    // The seed output of cohorts absorbed into the top layer after they were
    // absorbed: what they accrued before is still on their nodes.
    return util::trapezium(times, net_prod_scaled) +
      species[species_index].top_seeds(birth_scaled);
  }
  // An arrival weighting is the weighted mean of lifetime output over the
  // cohorts the window weights, taken by the trapezium over THOSE cohorts
  // alone: the span from the first to the last with positive weight, output
  // times weight over weight. Nothing outside the span enters, so a species
  // whose schedule starts at the window and a species with cohorts before it
  // score the same cohorts the same way -- which is what makes a resident's
  // own strategy, invading, score the resident's ratio. Over every node, a
  // zero-weight cohort just outside the window would give the edge cohort a
  // whole interval where a species without one gives it half; and without the
  // normalisation a weight stepping to zero at the edges overstates the mean by
  // spacing over width. The weights are the regime's, read at the birth dates,
  // and carry no derivative: the denominator is a constant of the traits.
  const std::vector<double> weight = species[species_index].r_patch_densities();
  size_t first = times.size(), last = 0;
  for (size_t i = 0; i < times.size(); ++i) {
    if (weight[i] > 0.0) {
      first = std::min(first, i);
      last = i;
    }
  }
  if (first == times.size()) {
    // No cohort the window weights: the mean is undefined. NaN rather than a
    // throw, which would fail every accessor after a finished run -- and with
    // it a run's recorded history -- for one species set up that way.
    return value_type(std::numeric_limits<double>::quiet_NaN());
  }
  if (first == last) {
    // One cohort in the window: its output is the mean.
    return net_prod_scaled[first] / weight[first];
  }
  const std::vector<double> t(times.begin() + first, times.begin() + last + 1);
  const std::vector<value_type> num(net_prod_scaled.begin() + first,
                                    net_prod_scaled.begin() + last + 1);
  const std::vector<double> den(weight.begin() + first, weight.begin() + last + 1);
  // The top layer's seeds are left out: the window's cohorts are never
  // absorbed, so nothing in the layer belongs to the window. What it carries
  // was weighted by whatever regime absorbed it -- a burn-in run without the
  // window stamps every cohort one -- and counted here it would score the
  // burn-in's stand as the window's.
  return util::trapezium(t, num) / util::trapezium(t, den);
}

// Offspring production, equal to overall fitness scaled by the birth rate.
template <typename T, typename E>
typename Patch<T,E>::value_type
Patch<T,E>::offspring_production_of(size_t i) const {
  // scale by birth rate function over time
  auto const times = species[i].node_times();
  auto scalars = std::vector<value_type>(times.size());
  for (size_t j = 0; j < times.size(); ++j) {
    scalars[j] = species[i].strategy_ptr()->birth_rate_at(times[j]);
  }
  return fitness_integral(i, scalars, true);
}

// Overall fitness (no scaling, ie scalars set to 1.0).
template <typename T, typename E>
typename Patch<T,E>::value_type
Patch<T,E>::net_reproduction_ratio_of(size_t i) const {
  auto scalars = std::vector<value_type>(species[i].size(), value_type(1.0));
  return fitness_integral(i, scalars);
}

template <typename T, typename E>
std::vector<double> Patch<T,E>::offspring_production() const {
  auto ret = std::vector<double>(species.size());
  for (size_t i = 0; i < species.size(); ++i) {
    ret[i] = odelia::util::to_passive(offspring_production_of(i));
  }
  return ret;
}

template <typename T, typename E>
std::vector<double> Patch<T,E>::net_reproduction_ratios() const {
  auto ret = std::vector<double>(species.size());
  for (size_t i = 0; i < species.size(); ++i) {
    ret[i] = odelia::util::to_passive(net_reproduction_ratio_of(i));
  }
  return ret;
}

// Sum up all offspring produced.
template <typename T, typename E>
double Patch<T,E>::total_offspring_production() const {
  double total = 0.0;
  std::vector<double> offspring = offspring_production();
  for (size_t i = 0; i < species.size(); ++i) {
    total += offspring[i];
  }
  return total;
}

// Check integration errors for each species' reproduction integral.
template <typename T, typename E>
std::vector<std::vector<double>> Patch<T,E>::net_reproduction_ratio_errors() const {
  std::vector<std::vector<double>> ret;
  double total_offspring = total_offspring_production();
  for (size_t i = 0; i < species.size(); ++i) {
    ret.push_back(util::local_error_integration(
        species[i].node_times(),
        species[i].net_reproduction_ratio_by_node_weighted(),
        total_offspring));
  }
  return ret;
}

// Sample the competition error for each species introduced this step and fold
// it into the running per-node max (ignoring NA, matching na.rm=TRUE in R).
template <typename T, typename E>
void Patch<T,E>::collect_competition_errors(const std::vector<size_t>& added) {
  for (size_t idx : added) {
    std::vector<double> v =
        competition_effect_error_by_node(idx);
    std::vector<double>& acc = competition_error_by_node[idx];
    if (acc.size() < v.size()) {
      acc.resize(v.size(), -std::numeric_limits<double>::infinity());
    }
    for (size_t j = 0; j < v.size(); ++j) {
      if (!ISNAN(v[j])) {
        acc[j] = std::max(acc[j], v[j]);
      }
    }
  }
}

// Combine the competition error (sampled during the run) with the reproduction
// error (computed now) into a single per-node error vector per species. An
// all-NA node yields -Inf, matching apply(rbind(...), 2, max, na.rm=TRUE) in R.
template <typename T, typename E>
std::vector<std::vector<double>> Patch<T,E>::refinement_error_by_node() const {
  std::vector<std::vector<double>> repro = net_reproduction_ratio_errors();
  std::vector<std::vector<double>> ret(species.size());
  for (size_t i = 0; i < species.size(); ++i) {
    const std::vector<double>& comp = competition_error_by_node[i];
    const std::vector<double>& rep = repro[i];
    const size_t n = species[i].size();
    std::vector<double> tot(n, -std::numeric_limits<double>::infinity());
    for (size_t j = 0; j < n; ++j) {
      if (j < comp.size() && !ISNAN(comp[j])) {
        tot[j] = std::max(tot[j], comp[j]);
      }
      if (j < rep.size() && !ISNAN(rep[j])) {
        tot[j] = std::max(tot[j], rep[j]);
      }
    }
    ret[i] = tot;
  }
  return ret;
}

// Evaluate every species' inflow boundary condition in the field as it currently
// stands. Owned by the field build rather than by compute_rates(), so that the
// field reads a boundary density derived from this state instead of one carried
// from the previous evaluation.
// An invader reading a recorded field reaches this with that field already
// installed, which is what makes its own inflow condition right to evaluate
// here: the condition is what a species does IN the field, not to it.
template <typename T, typename E>
void Patch<T,E>::compute_boundary_nodes() {
  const double time_ = environment.time;
  const double pr_patch_survival = survival_weighting->pr_survival(time_);
  for (size_t i = 0; i < size(); ++i) {
    const value_type birth_rate = species[i].strategy_ptr()->birth_rate_at(time_);
    species[i].compute_boundary_node(environment, pr_patch_survival, birth_rate);
  }
}

// The field `field_run` made at this evaluation. Inside a step it is the stage's,
// in the first step at or after the time; where a step is too short to move its
// stages past its start, the step after that one; and where a stage's time
// rounds past the time its step is recorded to end at, the step before. Outside
// a step the patch is at a recorded state, and it is the end stage of the last
// row at the time, which is the state after any entry made there.
template <typename T, typename E>
const recorded_field& Patch<T,E>::field_from_run() const {
  const auto& rec = *field_run;
  const double t = environment.time;
  const std::size_t at = stage.value_or(odelia::ode::end_stage);
  const auto made_now = [&](auto row) {
    const recorded_field& f = row->fields[at];
    return f.kept && util::identical(f.time, t);
  };
  if (stage) {
    auto row = std::lower_bound(
        rec.begin(), rec.end(), t,
        [](const auto& r, double u) { return r.time < u; });
    if (row != rec.end() && made_now(row)) {
      return row->fields[at];
    }
    if (row != rec.end()) {
      auto next = std::next(row);
      while (next != rec.end() && next->insertion) {
        ++next;
      }
      if (next != rec.end() && made_now(next)) {
        return next->fields[at];
      }
    }
    if (row != rec.begin()) {
      do {
        --row;
      } while (row != rec.begin() && row->insertion);
      if (made_now(row)) {
        return row->fields[at];
      }
    }
  } else {
    auto row = std::upper_bound(
        rec.begin(), rec.end(), t,
        [](double u, const auto& r) { return u < r.time; });
    if (row != rec.begin() && made_now(--row)) {
      return row->fields[at];
    }
  }
  std::ostringstream m;
  m.precision(17);
  m << "The run this patch reads has no field at t=" << t;
  if (stage) {
    m << " at stage " << at;
  }
  m << ": the two runs did not take the same steps";
  util::stop(m.str());
  return rec.front().fields[at];
}

// Creates splines of resource availability.
//
// The reduction's closing trapezium is the inflow boundary condition
// n_b = birth_rate * pr_estab / g, and n_b needs a field to be evaluated in --
// so the field and the boundary condition are mutually dependent. Ordering the
// build removes the cycle rather than iterating it:
//
//   A0  the reduction excluding the boundary interval   (the ODE state alone)
//   n_b the boundary condition evaluated in A0          (the ODE state alone)
//   A   A0 plus the boundary interval formed from n_b   (the ODE state alone)
//
// so a stage is a function of (y, t) and nothing else. Closing the fixed point by
// iteration instead only attenuates the carried dependence by the contraction
// modulus, which is ~1e-3.
template <typename T, typename E>
void Patch<T,E>::compute_environment() {
  if (size() == 0) {
    return;
  }
  // The boundary node is one end of the birth-date quadrature and its birth date
  // is the current time, so it is stamped before either profile is built. Its own
  // stamp is set in compute_rates(), which the stepper calls *after* the
  // set_ode_state() that brings us here, so reading that stamp would use the
  // previous derivs call's time and shorten the boundary interval by a
  // Runge-Kutta stage. The measured effect is below 1e-6, but the interval is
  // then a function of the step size, which the spatial quadrature has no
  // business depending on, and the whole integral *is* that one interval while a
  // species has a single node. No-op for the height coordinate, where this
  // abscissa is the constant initial height.
  for (auto& s : species) {
    s.set_new_node_birth_date(environment.time);
  }

  // A constant field (use_constant_field) takes precedence over any loaded one.
  if (constant_field) {
    environment.r_init_interpolators(constant_field->interpolators);
    environment.set_ode_state(constant_field->state.begin());
    compute_boundary_nodes();
    return;
  }
  // A field read from a run is exogenous, so this patch puts nothing into the
  // reduction below. Only the inflow condition is its own.
  if (field_run != nullptr) {
    const recorded_field& f = field_from_run();
    environment.r_init_interpolators(f.interpolators);
    environment.set_ode_state(f.state.begin());
    compute_boundary_nodes();
    return;
  }

  compute_environment_excl_capturing();
  compute_boundary_nodes();
  compute_environment_closing();

  // Kept here and nowhere else, because this is where the field comes to exist.
  if (field_slot != nullptr) {
    field_slot->interpolators = environment.get_interpolators_state();
    field_slot->state.assign(environment.ode_size(), 0.0);
    environment.ode_state(field_slot->state.begin());
    field_slot->time = environment.time;
    field_slot->kept = true;
  }
}

// The field without the boundary interval, keeping each species' reduction at
// the point its closing trapezium would be added.
template <typename T, typename E>
void Patch<T,E>::compute_environment_excl_capturing() {
  // The reduction fills one entry per knot, so the only thing needed here is one
  // vector per species; field_splits sizes each of them.
  competition_capture.resize(size());
  auto f = [&](const std::vector<value_type>& x, std::vector<value_type>& y,
               std::vector<value_type>& m) -> void {
    for (size_t k = 0; k < x.size(); ++k) {
      y[k] = 0.0;
      m[k] = 0.0;
    }
    // Species-major, so each knot's sum still runs over the species in index
    // order: the reduction is one pass over a species' nodes for the whole knot
    // set, and asking it per knot is what made the build quadratic.
    for (size_t i = 0; i < size(); ++i) {
      species[i].field_splits(x, competition_capture[i]);
      for (size_t k = 0; k < x.size(); ++k) {
        // without_boundary()'s halves, inside the sums rather than named: at
        // an active scalar a named pair is two statements.
        const with_slope<value_type>& sum = competition_capture[i][k].sum;
        y[k] += (sum.value / 2) / area;
        m[k] += (sum.slope / 2) / area;
      }
    }
  };
  if (size() > 0) {
    environment.compute_environment(f, height_max());
  }
}

// The same field with the boundary interval closed, from the kept reductions and
// the boundary node the call between the two established.
template <typename T, typename E>
void Patch<T,E>::compute_environment_closing() {
  auto f = [&](const std::vector<value_type>& x, std::vector<value_type>& y,
               std::vector<value_type>& m) -> void {
    for (size_t k = 0; k < x.size(); ++k) {
      y[k] = 0.0;
      m[k] = 0.0;
    }
    for (size_t i = 0; i < species.size(); ++i) {
      if (competition_capture[i].size() != x.size()) {
        util::stop("compute_environment_closing: the field without the "
                   "boundary interval was built over a different knot set");
      }
      for (size_t k = 0; k < x.size(); ++k) {
        const with_slope<value_type> fs =
          species[i].close_competition_and_slope(competition_capture[i][k], x[k]);
        y[k] += fs.value / area;
        m[k] += fs.slope / area;
      }
    }
  };
  if (size() > 0) {
    environment.compute_environment(f, height_max());
  }
}



template <typename T, typename E>
void Patch<T,E>::compute_rates() {

  // Computes rates of change for the patch, including all the component species,
  // against the environment the patch experiences.
  environment_type& env = environment;
  double time_ = env.time;

  double pr_patch_survival = survival_weighting->pr_survival(time_);
  // The aggregates every private column reads -- the patch mean and the crown
  // cover -- come from the columns' states, so they are formed before any column
  // is rated.
  if constexpr (HasPrivateWater<T>) {
    private_water_aggregates();
  }
  // Where each species' own loop starts: at its first node, unless workers have
  // rated the ones before.
  if constexpr (SoilSubsystem) {
    env.takes_uptake_response =
      extra_inputs_read_ && !field_given() && soil_gives_uptake_response();
  }
  const std::vector<size_t>* first_node =
    cohort_workers_ != 1 ? rate_cohorts_on_workers(pr_patch_survival) : nullptr;
  for (size_t i = 0; i < size(); ++i) {
    const value_type birth_rate = species[i].strategy_ptr()->birth_rate_at(time_);

    species[i].compute_rates(env, pr_patch_survival, birth_rate,
                             first_node != nullptr ? (*first_node)[i] : 0);
  }
  if constexpr (SoilSubsystem) {
    if (env.takes_uptake_response) {
      env.uptake_response = uptake_response();
    } else {
      env.uptake_response.clear();
    }
  }

  // Produced here and drained by the call below, so it lives here. As a member
  // it would need clearing by hand, and a refusal thrown between the fill and
  // the clear would leave active values on a Patch across a tape reset.
  std::vector<value_type> resource_depletion;
  resource_depletion.reserve(env.n_resources());
  this->append_resource_depletion(resource_depletion);
  // A given field is exogenous: nothing the species take moves it.
  if (!field_given()) {
    if constexpr (HasPrivateWater<T>) {
      // The uptake came out of each plant's own column in its compute_rates;
      // the patch column is the bare ground and takes none. What couples the
      // columns -- mixing, land transfer -- is added once every column has its
      // own rates, below.
      const std::vector<value_type> none(env.n_resources(), value_type(0.0));
      env.compute_rates(none);
      private_water_exchange(resource_depletion);
    } else {
      env.compute_rates(resource_depletion);
    }
  }
}

template <typename T, typename E>
std::vector<double> Patch<T,E>::uptake_response() const requires SoilSubsystem {
  const size_t n = environment.n_resources();
  std::vector<double> ret(n * n, 0.0);
  for (const auto& s : species) {
    const std::vector<double> of_species = s.consumption_response(n);
    for (size_t k = 0; k < ret.size(); ++k) {
      ret[k] += of_species[k] / area;
    }
  }
  if (!std::all_of(ret.begin(), ret.end(),
                   [](double v) -> bool { return util::is_finite(v); })) {
    ++environment.uptake_response_refusals;
    ret.assign(n * n, 0.0);
  }
  return ret;
}

// Cohorts rated on workers.
//
// A species' cohorts share one strategy: its leaf, and the scratch a rate
// evaluation works in. So cohorts rated at once are each rated on a worker's
// copy of it, lent to the cohort for that one evaluation, and everything such
// a copy would leave behind is brought back so that the patch is left as the
// loop over nodes leaves it. What that takes, and why:
//
//   - A copy is assigned from the species' strategy at every evaluation
//     (refresh_worker). One kept from an earlier evaluation would rate cohorts
//     at the traits it was copied at, and a trait difference writes new ones
//     into the live strategy in between.
//   - Each species' last rated node is left to the species' own loop, on the
//     strategy itself, so the strategy is left as a loop over nodes leaves
//     it for what follows: the boundary node seats its newborn and solves
//     its establishment before it takes rates of its own, and a solve
//     outside a rate evaluation reads what the last one left (TF24f's
//     position in its interval, the damage states on TF24t's leaf). No stand
//     tried gave another number with that node on a worker too, so this is
//     what makes the strategy's state the loop's by construction rather
//     than by an audit of what reads it. It rests on a node's evaluation
//     leaving on a strategy nothing of the nodes before it.
//   - What the copies counted is added to the strategy (fold_worker), and the
//     points they solved are stored in cohort order (merge_worker_records).
//   - The environment is one, and read by every worker. Its two values filled
//     on first read fill under a lock, and the clamps noted on it and on its
//     light field are counted per worker and added here.
//   - An error on a worker ends the attempt: nothing is added, the environment's
//     fills are put back, and the caller's own loop rates every node from the
//     first. That loop raises the error where and as it always did -- an
//     infeasible leaf for the stepper to reject the step on, or a stop -- and
//     leaves the tallies a run that stopped there leaves.
template <typename T, typename E>
const std::vector<size_t>*
Patch<T,E>::rate_cohorts_on_workers(double pr_patch_survival) {
  if constexpr (!RatesCohortsOnWorkers<T>) {
    return nullptr;
  } else {
    const bool dealt = cohort_workers_ < -1;
    if (!dealt && (cohort_workers_ < 2 || !parallel::threads_available())) {
      return nullptr;
    }
    const size_t n_workers =
      static_cast<size_t>(dealt ? -cohort_workers_ : cohort_workers_);

    if (!cohort_pool_) {
      cohort_pool_ = std::make_shared<cohort_worker_pool>();
    }
    cohort_worker_pool& pool = *cohort_pool_;

    std::vector<cohort_place>& cohorts = pool.cohorts;
    cohorts.clear();
    std::vector<size_t>& last = pool.first_node;
    last.assign(size(), 0);
    std::vector<T*> primary(size(), nullptr);
    for (size_t i = 0; i < size(); ++i) {
      primary[i] = species[i].strategy_ptr().get();
      // A record being read back is read in the order it was written.
      if (primary[i]->leaf_points->is_loading()) {
        return nullptr;
      }
      const size_t k = species[i].last_rated_node();
      last[i] = k < species[i].size() ? k : 0;
      for (size_t n = 0; n < last[i]; ++n) {
        if (species[i].node_at(n).is_rated()) {
          cohorts.push_back({i, n});
        }
      }
    }
    // Too few to be worth sharing out. Dealt, one is enough: the tests want
    // the path taken.
    const size_t fewest = dealt ? 1 : cohorts_per_worker_min * n_workers;
    if (cohorts.size() < fewest) {
      return nullptr;
    }

    if (pool.workers.size() != n_workers) {
      pool.workers.assign(n_workers, cohort_worker());
    }
    for (cohort_worker& w : pool.workers) {
      if (w.strategy.size() != size()) {
        w.strategy.clear();
        for (size_t i = 0; i < size(); ++i) {
          w.strategy.push_back(std::make_shared<T>(*primary[i]));
        }
      }
      w.refreshed.assign(size(), 0);
      w.context.environment_clamps.assign(CLAMP_SITE_COUNT, 0);
      w.context.light_clamps.assign(CLAMP_SITE_COUNT, 0);
    }

    const environment_type& env = environment;
    // A cohort that is not rated has its rates set to zero and nothing else, so
    // those are done here and only rate evaluations go to workers.
    for (size_t i = 0; i < size(); ++i) {
      for (size_t n = 0; n < last[i]; ++n) {
        node_type& node = species[i].node_at(n);
        if (!node.is_rated()) {
          node.compute_rates(env, pr_patch_survival);
        }
      }
    }
    const auto fills = env.begin_shared_reads();

    auto rate = [&](size_t first, size_t end, size_t slot) -> void {
      cohort_worker& w = pool.workers[slot];
      struct as_worker {
        explicit as_worker(util::worker_context* c) {
          util::set_current_worker(c);
        }
        ~as_worker() { util::set_current_worker(nullptr); }
      } const scope(&w.context);
      for (size_t j = first; j < end; ++j) {
        const cohort_place at = cohorts[j];
        node_type& node = species[at.species].node_at(at.node);
        strategy_type_ptr& copy = w.strategy[at.species];
        if (!w.refreshed[at.species]) {
          T::refresh_worker(*copy, *primary[at.species]);
          w.refreshed[at.species] = 1;
        }
        copy->worker_begin_cohort(at.node);
        const typename individual_type::borrowed_strategy loan(node.individual,
                                                               copy);
        node.compute_rates(env, pr_patch_survival);
      }
    };
    // Dealt, a cohort to a range, so neighbours are rated on different copies.
    const size_t grain =
      dealt ? 1 : std::max<size_t>(1, cohorts.size() / (4 * n_workers));
    if (!parallel::for_each_range(cohorts.size(), cohort_workers_, grain,
                                  rate)) {
      env.restore_fills(fills);
      return nullptr;
    }

    std::vector<const T*> used;
    for (size_t i = 0; i < size(); ++i) {
      used.clear();
      for (const cohort_worker& w : pool.workers) {
        if (w.refreshed[i]) {
          primary[i]->fold_worker(*w.strategy[i]);
          used.push_back(w.strategy[i].get());
        }
      }
      primary[i]->merge_worker_records(used);
    }
    for (const cohort_worker& w : pool.workers) {
      for (size_t s = 0; s < static_cast<size_t>(CLAMP_SITE_COUNT); ++s) {
        environment_clamps().forward[s] += w.context.environment_clamps[s];
        light_field_clamps().forward[s] += w.context.light_clamps[s];
      }
    }
    pool.rated += cohorts.size();
    return &last;
  }
}

template <typename T, typename E>
std::vector<double> Patch<T,E>::private_water_pulse(size_t layer, double depth) {
  using odelia::util::to_passive;
  private_water_aggregates();
  const double scale = 1.0 / std::max(1.0, environment.private_water_cover());
  const double bare = environment.private_water_bare();
  double accepted_w = 0.0, excess_w = 0.0;
  for (auto& sp : species) {
    const auto& st = *sp.strategy_ptr();
    const int slot = st.state_idx_water_first + static_cast<int>(layer);
    sp.for_each_water_column([&](typename species_type::individual_type& ind,
                                 double nw, double, int kind) {
      if (kind == 1) {
        return;
      }
      const double theta = to_passive(ind.state(slot));
      const double accepted =
        std::min(depth, environment.pulse_capacity(ind.state(slot), layer));
      ind.set_state(slot, value_type(theta + accepted / environment.dz[layer]));
      const double share =
        nw * to_passive(st.crown_area(ind.aux(st.aux_idx_competition_effect))) *
        scale;
      accepted_w += share * accepted;
      excess_w += share * (depth - accepted);
    });
  }
  const std::vector<double> own =
    environment.add_resource_pulse(layer, depth);
  environment.adjust_pulse_accumulators(accepted_w - (1.0 - bare) * own[0],
                                        excess_w - (1.0 - bare) * own[1]);
  return {accepted_w + bare * own[0], excess_w + bare * own[1]};
}

// The two passes of private root-zone water (TF24w). Every quantity here
// is a share of the patch's ground: a column's share is its crown area per m2
// of patch, divided by the cover where crowns overlap, and the bare ground is
// what crowns leave. Shares sum to one, which is what makes both the mixing and
// the land transfer below conserve water.
//
// Pass 1, before the columns are rated: the area-weighted mean water content per
// layer and the cover, cached on the environment for every column to read.
template <typename T, typename E>
void Patch<T,E>::private_water_aggregates() {
  using odelia::util::to_passive;
  environment_type& env = environment;
  const size_t n = env.n_resources();
  std::vector<double> sum(n, 0.0);
  double cover = 0.0;
  for (auto& sp : species) {
    const auto& st = *sp.strategy_ptr();
    const int first = st.state_idx_water_first;
    sp.for_each_water_column([&](const typename species_type::individual_type& ind,
                                 double nw, double, int kind) {
      if (!(nw > 0.0) || kind == 1) {
        return;
      }
      const double share =
        nw * to_passive(st.crown_area(ind.aux(st.aux_idx_competition_effect)));
      cover += share;
      for (size_t i = 0; i < n; ++i) {
        sum[i] += share * to_passive(ind.state(first + static_cast<int>(i)));
      }
    });
  }
  const double scale = 1.0 / std::max(1.0, cover);
  const double bare = std::max(0.0, 1.0 - cover);
  std::vector<double> mean(n), newborn(n);
  for (size_t i = 0; i < n; ++i) {
    const double own = to_passive(env.vars.state(i));
    mean[i] = sum[i] * scale + bare * own;
    newborn[i] = cover < 1.0 ? own : (cover > 0.0 ? sum[i] / cover : own);
  }
  env.set_private_water_aggregates(mean, newborn, cover);
}

// Pass 2, after every column has its own rates: the terms that couple them.
//
// Land transfer. A column's share moves as its crown grows and its cohort dies,
// and -- once the ground is covered -- as every other crown does the same:
//   cover <= 1:  share' = share * g,  bare' = -sum(share')
//   cover >  1:  share' = share * (g - cover'/cover),  bare' = 0
// with g = A'/A - mu + w'/w: the crown's relative growth rate (crown area is
// the carried leaf area over L_crown, so the two have one relative rate: the
// height's rate through the allometry plus the leaf departure's rate), less
// the mortality rate, plus the growth of the quadrature weight the youngest
// cohort and the boundary node carry (Species::for_each_water_column). The
// height, departure and mortality rates are what the species loop just wrote. Land a shrinking share releases carries its water, and land a
// growing share acquires arrives at the released land's mean content, so the
// patch's water is unchanged by any re-tiling. The kink at cover = 1 is the
// physics: expansion over bare ground is free, expansion into a neighbour is
// not.
//
// Mixing. Every column relaxes toward the area-weighted mean at the
// environment's water_mixing_rate; the private columns added their own term in
// compute_rates, and the bare column's is added here.
//
// The floor on the bare fraction. Below bare_floor the land transfer and the
// mixing treat the bare ground as none. Above it the transfer relaxes the bare
// column toward the released land at bare'/bare, and the ground reopens fast:
// crowns shedding leaves drop the cover by 2 to 6 a year, so at the floor that
// rate is a few times 1e5 a year. An explicit step is stable on it only while
// step * rate stays below about 3.7 (Cash-Karp), and Control's default minimum
// step is 1e-6 years, so a floor of 1e-5 holds the minimum step stable until
// the cover falls by about 37 a year. With a floor of 1e-6 the minimum step
// itself was unstable, whatever gap the column carried was amplified, and the
// run stopped with a soil layer near 1e6.
//
// The bare column under a closed canopy. Below the floor the column counts for
// nothing, but it holds the content the ground takes when it reopens, and left
// to its own rain and drainage it drifts from the rooted columns (with no roots
// it ends about 0.1 wetter). So below the floor it follows the columns' mean
// M. It moves with M's rate scaled by its own room against M's -- room to
// saturation while M rises, to zero while M falls -- which is M's rate where
// the column is at M and makes saturation and zero barriers it cannot cross;
// and it relaxes toward M at bare_hold_rate, to close the gap it brings in
// from bare ground each time the canopy closes, and what a rain pulse gives it
// beyond what the mean gains. Following M's rate rather than relaxing toward M
// against the column's own fluxes leaves no gap that grows with the rain or
// the columns' uptake, and spares the solver the soil dynamics of a column
// with no ground. The relaxation bounds the step at about 3.7 / bare_hold_rate
// years: at 10 a year that is longer than the steps the columns take, and it
// closes a closure's gap within half a year.
//
// The accumulators the environment keeps (infiltration, drainage, uptake) are
// overwritten with the area-weighted totals over every column, so a water
// budget read off them still closes.
template <typename T, typename E>
void Patch<T,E>::private_water_exchange(const std::vector<value_type>& resource_depletion) {
  using odelia::util::to_passive;
  environment_type& env = environment;
  const size_t n = env.n_resources();
  const double cover = env.private_water_cover();
  const double scale = 1.0 / std::max(1.0, cover);
  const double bare = env.private_water_bare();
  const double m = env.water_mixing_rate;
  constexpr double bare_floor = 1e-5;

  struct column {
    typename species_type::individual_type* ind;
    int first;
    double share;
    double growth;  // A'/A - mu
    double share_dt;
  };
  std::vector<column> cols;
  // The boundary node's uptake per m2 of patch, charged to the pool below.
  std::vector<double> boundary_uptake(n, 0.0);
  double infiltration = 0.0, drainage = 0.0, cover_dt = 0.0;
  for (auto& sp : species) {
    const auto& st = *sp.strategy_ptr();
    sp.for_each_water_column([&](typename species_type::individual_type& ind,
                                 double nw, double weight_growth, int kind) {
      if (!(nw > 0.0)) {
        return;
      }
      if (kind == 1) {
        for (size_t i = 0; i < n; ++i) {
          boundary_uptake[i] +=
            nw * to_passive(ind.consumption_rate(static_cast<int>(i))) / area;
        }
        return;
      }
      const value_type& area_leaf_a = ind.aux(st.aux_idx_competition_effect);
      const double share = nw * to_passive(st.crown_area(area_leaf_a)) * scale;
      // A share's relative rate: the crown's growth, less mortality, plus the
      // growth of the ground the quadrature assigns the cohort. The crown is
      // the carried leaf area A*(h) exp(departure), so its relative growth is
      // the allometry's slope at A*(h) times dh/dt over A*(h), plus the
      // departure's own rate.
      const value_type area_leaf_star = st.area_leaf(ind.state(HEIGHT_INDEX));
      const double growth =
        to_passive(ind.rate(HEIGHT_INDEX)) *
          to_passive(st.darea_leaf_dheight(area_leaf_star)) /
          to_passive(area_leaf_star) +
        to_passive(ind.rate(st.state_idx_log_area_leaf_departure)) -
        to_passive(ind.rate(MORTALITY_INDEX)) + weight_growth;
      cols.push_back({&ind, st.state_idx_water_first, share, growth, 0.0});
      cover_dt += share * growth;
      infiltration += share * to_passive(ind.aux(st.aux_idx_water_infiltration));
      drainage += share * to_passive(ind.aux(st.aux_idx_water_drainage));
    });
  }
  // Share rates, and the bare ground's.
  double bare_dt = 0.0;
  for (column& c : cols) {
    c.share_dt = cover > 1.0 ? c.share * (c.growth - cover_dt)
                             : c.share * c.growth;
    bare_dt -= c.share_dt;
  }
  if (cover > 1.0) {
    bare_dt = 0.0;
  }
  // The released land and its water.
  std::vector<double> released(n, 0.0);
  double released_area = 0.0;
  for (const column& c : cols) {
    if (c.share_dt < 0.0) {
      released_area -= c.share_dt;
      for (size_t i = 0; i < n; ++i) {
        released[i] -= c.share_dt * to_passive(c.ind->state(c.first + static_cast<int>(i)));
      }
    }
  }
  if (bare_dt < 0.0) {
    released_area -= bare_dt;
    for (size_t i = 0; i < n; ++i) {
      released[i] -= bare_dt * to_passive(env.vars.state(i));
    }
  }
  // Acquiring columns take land at the released land's mean content. With
  // nothing released nothing is acquired (the shares sum to one), so the
  // branch is not reached with a zero divisor.
  if (released_area > 0.0) {
    for (size_t i = 0; i < n; ++i) {
      released[i] /= released_area;
    }
    for (const column& c : cols) {
      if (c.share_dt > 0.0 && c.share > 0.0) {
        const double rel = c.share_dt / c.share;
        for (size_t i = 0; i < n; ++i) {
          const int slot = c.first + static_cast<int>(i);
          c.ind->add_to_rate(slot, value_type((released[i] - to_passive(c.ind->state(slot))) * rel));
        }
      }
    }
    // A bare fraction below the floor is treated as none: the relaxation rate
    // bare'/bare it would carry is unbounded there, and the water involved is
    // not.
    if (bare_dt > 0.0 && bare >= bare_floor) {
      const double rel = bare_dt / bare;
      for (size_t i = 0; i < n; ++i) {
        env.add_to_rate(i, value_type((released[i] - to_passive(env.vars.state(i))) * rel));
      }
    }
  }
  // The bare column's mixing term; the private columns carry their own.
  if (m > 0.0 && bare >= bare_floor) {
    for (size_t i = 0; i < n; ++i) {
      env.add_to_rate(i, value_type(m * (env.private_water_mean(i) - to_passive(env.vars.state(i)))));
    }
  }
  // The boundary node's uptake, charged to every column alike per unit of
  // ground: the shares sum to one, so exactly that depth leaves the patch.
  for (size_t i = 0; i < n; ++i) {
    if (boundary_uptake[i] != 0.0) {
      const double charge = boundary_uptake[i] / env.dz[i];
      for (const column& c : cols) {
        c.ind->add_to_rate(c.first + static_cast<int>(i), value_type(-charge));
      }
      env.add_to_rate(i, value_type(-charge));
    }
  }
  // The bare column under a closed canopy. M = sum(share * theta) / S with
  // S = sum(share), so M' = (sum(share * theta' + share' * theta) - M S') / S,
  // read from every column's finished rate; S is 1 above cover 1 and the
  // cover below it. The column's own fluxes are replaced, while the
  // accumulators below still book them weighted by the bare fraction, so the
  // budget moves by at most bare_floor of the fluxes replaced, and by nothing
  // while the ground is wholly covered.
  if (bare < bare_floor && !cols.empty()) {
    constexpr double bare_hold_rate = 10.0;  // per year
    double total = 0.0, total_dt = 0.0;
    for (const column& c : cols) {
      total += c.share;
      total_dt += c.share_dt;
    }
    for (size_t i = 0; i < n; ++i) {
      double sum = 0.0, sum_dt = 0.0;
      for (const column& c : cols) {
        const int slot = c.first + static_cast<int>(i);
        const double theta = to_passive(c.ind->state(slot));
        sum += c.share * theta;
        sum_dt += c.share * to_passive(c.ind->rate(slot)) + c.share_dt * theta;
      }
      const double mean = sum / total;
      const double mean_dt = (sum_dt - mean * total_dt) / total;
      const double own = to_passive(env.vars.state(i));
      const double sat =
        env.soil_parameter_value(env.soil_moist_sat_layers, env.soil_moist_sat, i);
      double follow = 0.0;
      if (mean_dt > 0.0 && sat > mean) {
        follow = mean_dt * (sat - own) / (sat - mean);
      } else if (mean_dt < 0.0 && mean > 0.0) {
        follow = mean_dt * own / mean;
      }
      const double target = follow + bare_hold_rate * (mean - own);
      env.add_to_rate(i, value_type(target - to_passive(env.vars.rate(i))));
    }
  }
  // Accumulators: area-weighted over every column. The environment's own
  // compute_rates just wrote the bare column's infiltration and drainage into
  // slots 1 and 2, as if it were the whole patch.
  value_type uptake = 0.0;
  for (size_t i = 0; i < n; ++i) {
    uptake += resource_depletion[i];
  }
  env.set_accumulator_rate(1, value_type(bare * to_passive(env.accumulator_rate(1)) + infiltration));
  env.set_accumulator_rate(2, value_type(bare * to_passive(env.accumulator_rate(2)) + drainage));
  env.set_accumulator_rate(3, uptake);
}

// The whole light environment is rebuilt here, where only the knots below the
// seedling's height change. The knot fractions are fixed, so a narrower rebuild
// would write a subrange of the same positions.
template <typename T, typename E>
void Patch<T,E>::introduce_nodes(const introduction& species_index, double time) {
  if (!census_only_at(species_index, time)) {
    absorb_tall();
  }
  push_nodes(species_index, time);

  // A schedule carrying the same time twice for one species stamps two nodes
  // with it, and the grid both reductions integrate over is those times.
  check_birth_dates_distinct();

  compute_environment();

  // New nodes have just changed the state and the light field, so the stored
  // rates now describe neither. The solver reads them next without checking, so
  // they have to be brought up to date here.
  compute_rates();
}

template <typename T, typename E>
void Patch<T,E>::absorb_tall() {
  if (!(control.absorb_epsilon > 0.0)) {
    return;
  }
  const bool arrival = survival_weighting->is_arrival_weighting();
  for (species_type& s : species) {
    s.absorb_tall(arrival);
  }
}

// The three numbers a node carries that the ODE state does not: its birth date,
// and the patch density and survival there. All three are functions of the time
// it is introduced at, which is what lets a record hold only the time.
template <typename T, typename E>
void Patch<T,E>::push_nodes(const introduction& species_index, double time) {
  const double patch_density = survival_weighting->density(time);
  const double pr_survival = survival_weighting->pr_survival(time);
  for (size_t i : species_index) {
    if (i >= species.size()) {
      util::stop("introduce_nodes: species " +
                 util::to_string(static_cast<int>(i)) + " of a patch holding " +
                 util::to_string(static_cast<int>(species.size())));
    }
    // With the top layer on, a cohort born with no density is frozen at birth
    // (freezes_retired), so a cohort the fitness integral weights would score
    // zero output per seed where it would have accrued some. Refused rather
    // than scored: a zero birth rate is the old idiom for a rare invader.
    if (freezes_retired(control) && patch_density > 0.0 &&
        !(odelia::util::to_passive(species[i].strategy_ptr()->birth_rate_at(time)) > 0.0)) {
      util::stop("Species " + util::to_string(static_cast<int>(i + 1)) +
                 " has birth rate zero at t = " + util::to_string(time) +
                 ". With the top layer on (control$absorb_epsilon > 0) a cohort "
                 "born with no density is frozen at birth and its output per "
                 "seed reads zero. Give the species a small positive birth "
                 "rate, e.g. 1e-6 of the resident's.");
    }
    species[i].introduce_new_node(time, patch_density, pr_survival);
  }
}


template <typename T, typename E>
template <typename Select>
std::pair<size_t, double>
Patch<T,E>::scale_node_densities(size_t species_index, Select select) {
  species_type& sp = species[species_index];
  size_t n_affected = 0;
  double density_removed = 0.0;
  // With the top layer on, a frozen cohort carries nothing and never moves again,
  // so an event passes over it rather than count it.
  const bool skip_retired = freezes_retired(control);
  auto refuse_whole = []() {
    util::stop("An event must leave a positive fraction of each cohort: "
               "removing all of one would take its density to -Inf, which "
               "the density transport cannot carry back.");
  };
  for (auto n = sp.node_begin(); n != sp.node_end(); ++n) {
    if (skip_retired && n->retired()) {
      continue;
    }
    // The selection is on the passive height and phi is a constant, so at an
    // active scalar the event shifts the two states by a constant: the rows it
    // carries are the identity's.
    const double phi = select(odelia::util::to_passive(n->height()));
    if (phi >= 1.0) {
      continue;
    }
    if (!(phi > 0.0)) {
      refuse_whole();
    }
    const double log_phi = std::log(phi);
    const double before = odelia::util::to_passive(n->get_density());
    n->set_log_density(n->get_log_density() + log_phi);
    if (util::is_finite(before)) {
      density_removed += before - odelia::util::to_passive(n->get_density());
    }
    n->individual.set_state("mortality",
                            n->individual.state(MORTALITY_INDEX) - log_phi);
    ++n_affected;
  }
  // The top layer holds trees at its height, and an event reaches them there.
  if (sp.top_density() > 0.0) {
    const double phi = select(sp.top_height());
    if (phi < 1.0) {
      if (!(phi > 0.0)) {
        refuse_whole();
      }
      density_removed += sp.scale_top(phi);
      ++n_affected;
    }
  }
  return {n_affected, density_removed};
}

template <typename T, typename E>
EventRecord Patch<T,E>::apply_event(const ScheduleEvent& event) {
  EventRecord rec;
  rec.time = time();
  rec.type = event.type;
  rec.target = event.target;
  rec.target_index = event.target_index;
  rec.requested = event.params;
  rec.applied = apply_action(event);

  // Anything that changed the vegetation changes the light profile too, and
  // every cohort's rates are computed against it.
  if (event_moves_vegetation(event.type)) {
    // The field is tabulated on fixed fractions of height_max, so a rebuild
    // needs nothing rescaled.
    compute_environment();
  }
  return rec;
}

template <typename T, typename E>
std::vector<double> Patch<T,E>::apply_action(const ScheduleEvent& event) {
  std::vector<double> applied;
  // Which species the event reaches: one, or all of them.
  std::vector<size_t> targets;
  if (event.target == EventTarget::Species) {
    targets.push_back(event.target_index);
  } else {
    for (size_t i = 0; i < species.size(); ++i) {
      targets.push_back(i);
    }
  }
  // Scale the targets' node densities by select(size), summing what
  // scale_node_densities reports: {nodes affected, density removed}.
  auto scale_targets = [&](auto select) {
    std::pair<size_t, double> total{0, 0.0};
    for (size_t i : targets) {
      const auto r = scale_node_densities(i, select);
      total.first += r.first;
      total.second += r.second;
    }
    return total;
  };

  switch (event.type) {
  case EventType::NodeIntroduction:
    // Introductions are batched by the caller so that a run of them costs one
    // environment recompute rather than one each; they never arrive here.
    util::stop("Node introductions are applied via introduce_new_nodes()");
    break;

  case EventType::DeathCheck:
    // Its expectation here is nothing, since density already carries the
    // hazard continuously; but a check is also a leg boundary, which moves the
    // step sequence, so it is refused rather than passed over.
    util::stop("A death check is the stochastic solver's; the deterministic "
               "solver carries mortality on density");
    break;

  case EventType::ResourcePulse: {
    // The environment only: no individual changes, so the competition profile
    // is untouched and the nodes keep their state. The rates are stale
    // afterwards, but the solver recomputes them when it re-reads the system
    // (ode_rates computes them, through before_ode_rates), so there is nothing
    // to do here.
    if (event.target_index >= environment.n_resources()) {
      util::stop("Resource " + util::to_string(event.target_index + 1) +
                 " does not exist: this environment has " +
                 util::to_string(environment.n_resources()) + " resources");
    }
    if constexpr (HasPrivateWater<T>) {
      applied = private_water_pulse(event.target_index, event.params.at(0));
    } else {
      applied = environment.add_resource_pulse(event.target_index,
                                               event.params.at(0));
    }
    break;
  }

  case EventType::Census:
    // A stop and nothing else; see EventType.
    break;

  case EventType::Harvest: {
    // Remove a fraction of the individuals in a size band. One rule covers the
    // cases that matter: a whole-population removal (the default band), taking
    // everything above a size, and the size-selective removal the restoration
    // work asks for.
    //
    // Individuals are removed rather than shrunk. Changing sizes instead would
    // have to keep them in decreasing order, which Species' competition
    // integral relies on, and the unordered fallback exists only on the size
    // coordinate. Removing part of an individual rather than the whole of it
    // is a real and different thing, and needs that question answered first.
    const double fraction = event.params.at(0);
    const double size_min = event.params.at(1);
    const double size_max = event.params.at(2);
    if (!(fraction >= 0.0) || fraction >= 1.0) {
      util::stop("Harvest fraction must be in [0, 1)");
    }
    const double phi = 1.0 - fraction;
    const auto r = scale_targets([&](double size) {
      return (size >= size_min && size <= size_max) ? phi : 1.0;
    });
    applied = {fraction, static_cast<double>(r.first), r.second};
    break;
  }

  case EventType::ClimateExtreme: {
    // An episode of extreme conditions -- heat, cold, salinity, whatever the
    // model's `intensity` means -- that kills in proportion to the dose
    // accumulated above a threshold.
    //
    // This is a worked example of the sub-integration pattern rather than
    // defensible physiology. The event has a nominal duration in the world;
    // the solver's clock does not move across it, so the action steps its own
    // damage variable over that duration under a simple daily cycle and hands
    // back a single survival fraction. The hook is the part worth keeping: a
    // model with a real damage state (TF24's leaf, once it has one) plugs in here, and
    // until one exists a dose-dependent mortality is the honest crude stand-in.
    const double intensity = event.params.at(0);
    const double duration = event.params.at(1);
    const double threshold = event.params.at(2);
    const double sensitivity = event.params.at(3);
    if (!util::is_finite(duration) || duration < 0.0) {
      util::stop("Climate extreme duration must be finite and non-negative");
    }

    const double phi =
      climate_extreme_survival(intensity, duration, threshold, sensitivity);
    const auto r = scale_targets([&](double) { return phi; });
    applied = {1.0 - phi, static_cast<double>(r.first), r.second};
    break;
  }
  }
  return applied;
}

template <typename T, typename E>
void Patch<T,E>::r_set_time(double time) {
  environment.time = time;
}

// Arguments here are:
//   time: time
//   state: vector of ode state; we'll pass an iterator with that in
//   n: number of *individuals* of each species
template <typename T, typename E>
void Patch<T,E>::r_set_state(double time,
                           const std::vector<double>& state,
                           const std::vector<size_t>& n,
                           const std::vector<double>& light_availability) {
  this->load_state(time, state, n);
  environment.r_init_interpolators(light_availability);
}

// ODE interface
template <typename T, typename E>
size_t Patch<T,E>::aux_size() const {
  return odelia::ode::aux_size(species.begin(), species.end()) +
    environment.aux_size();
}

template <typename T, typename E>
template <typename It>
It Patch<T,E>::set_state_and_boundary(It it, double time) {
  it = set_ode_state(it, time);
  compute_boundary_nodes();
  return it;
}

template <typename T, typename E>
Rcpp::List Patch<T, E>::r_get_state() const {
  return Rcpp::List::create(_["time"] = time(),
                            _["patch_density"] = r_density(time()),
                            _["species"] = this->r_species_states(),
                            _["env"] = environment.r_get_state());
}

template <typename T, typename E>
template <typename It>
It Patch<T,E>::ode_aux(It it) const {
  it = odelia::ode::ode_aux(species.begin(), species.end(), it);
  it = environment.ode_aux(it);
  return it;
}

template <typename T, typename E>
template <typename It>
It Patch<T,E>::set_ode_aux(It it) {
  it = odelia::ode::set_ode_aux(species.begin(), species.end(), it);
  it = environment.set_ode_aux(it);
  return it;
}


// The differentiable parameters of every species, species-major, which is the
// order every row indexed by a trait is in. A patch answers for this rather than
// each caller walking the species, because the order is the layout of a gradient
// and a caller that walks it itself is free to walk it differently.
template <typename T, typename E>
std::vector<typename T::value_type*> Patch<T,E>::ad_parameters() {
  std::vector<typename T::value_type*> ret;
  for (size_t i = 0; i < species.size(); ++i) {
    for (typename T::value_type* p :
         species[i].strategy_ptr()->ad_parameters()) {
      ret.push_back(p);
    }
  }
  return ret;
}

// Every species in a patch runs the same model, so this is a count
// per species rather than a walk that builds a vector of pointers to measure its
// length. It is asked several times per gradient.
template <typename T, typename E>
size_t Patch<T,E>::trait_adjoint_size() const {
  size_t n = 0;
  for (size_t i = 0; i < species.size(); ++i) {
    n += species[i].strategy_ptr()->ad_column_count();
  }
  return n;
}

template <typename T, typename E>
std::vector<std::string> Patch<T,E>::trait_adjoint_names() const {
  std::vector<std::string> ret;
  ret.reserve(trait_adjoint_size());
  for (size_t i = 0; i < species.size(); ++i) {
    const std::string species_index =
      util::to_string(static_cast<int>(i + 1)) + ".";
    for (const std::string& n :
         species[i].strategy_ptr()->ad_parameter_names()) {
      ret.push_back(species_index + n);
    }
  }
  return ret;
}


template <typename T, typename E>
typename Patch<T,E>::introduction
Patch<T,E>::introduced_at(double time) const {
  introduction ret;
  for (size_t i = 0; i < species.size(); ++i) {
    for (const double t : parameters.node_schedule_times.at(i)) {
      if (util::identical(t, time)) {
        ret.push_back(i);
        break;
      }
    }
  }
  return ret;
}

template <typename T, typename E>
size_t Patch<T,E>::nodes_at(size_t i, double time) const {
  const size_t base = parameters.initial_state.empty()
                          ? 0
                          : parameters.n_initial_cohorts.at(i);
  size_t n = 0;
  for (const double t : parameters.node_schedule_times.at(i)) {
    if (t < time) {
      ++n;
    }
  }
  return base + n;
}

// Derived rather than read off the recording: the schedule this patch is run
// from says which species gain a node when, so a walk that jumps into the middle of a recording
// works out the shape there instead of being handed a list of what happened.
// The shape only: no field is built and no rate computed, since the state that
// set_recorded_state loads next rebuilds both.
template <typename T, typename E>
void Patch<T,E>::reshape_to(double time) {
  bool moved = false;
  for (size_t i = 0; i < species.size(); ++i) {
    const size_t target = nodes_at(i, time);
    while (species[i].size() > target) {
      species[i].remove_newest_node();
      moved = true;
    }
    if (species[i].size() < target) {
      const size_t base = parameters.initial_state.empty()
                              ? 0
                              : parameters.n_initial_cohorts.at(i);
      // The values a pushed node carries are the state's and arrive with the
      // load; only its stamps are its own, and those are the schedule's date.
      const std::vector<double>& when = parameters.node_schedule_times.at(i);
      const introduction one{i};
      while (species[i].size() < target) {
        push_nodes(one, when.at(species[i].size() - base));
        moved = true;
      }
    }
  }
  if (moved) {
    check_birth_dates_distinct();
  }
}

template <typename T, typename E>
template <typename It>
void Patch<T,E>::apply_insertion(double time, It x,
                                 std::vector<value_type>& y) {
  apply_insertion(introduced_at(time), time, x, y);
}

template <typename T, typename E>
template <typename It>
void Patch<T,E>::apply_insertion(const introduction& species_index, double time,
                                 It x, std::vector<value_type>& y) {
  set_state_and_boundary(x, time);
  bool vegetation_moved = false;
  if (scheduled_actions) {
    for (const ScheduleEvent& action : *scheduled_actions) {
      if (util::identical(action.time_introduction(), time)) {
        apply_action(action);
        vegetation_moved |= event_moves_vegetation(action.type);
      }
    }
  }
  if (!census_only_at(species_index, time)) {
    absorb_tall();
  }
  push_nodes(species_index, time);
  // The field the loaded state built is the one before the actions and the
  // absorbing layer. A walk reads the next step's first rates off this patch,
  // and the run took them in the field after both (introduce_nodes), so it is
  // rebuilt where either can have moved the vegetation: a harvest or a climate
  // extreme, or the layer, which can take cohorts down to its height or flush
  // its own density. A pulse moves only the soil, which the rates read from
  // the state.
  if (vegetation_moved || control.absorb_epsilon > 0.0) {
    compute_environment();
  }
  y.assign(ode_size(), value_type(0.0));
  ode_state(y.begin());
}

// Be the shape this recorded time implies, then take these values. A run loads
// into the shape it already built; a walk over a recording does not know it, so
// it is derived here -- and the width arrived at is checked against the width the
// caller brought, which is what says the schedule and the recording agree.
template <typename T, typename E>
void Patch<T,E>::set_recorded_state(const std::vector<value_type>& y,
                                    double time) {
  reshape_to(time);
  util::check_length(y.size(), ode_size());
  set_state_and_boundary(y.begin(), time);
}

// One tangent direction per input column, over the same map. The node the map pushes is
// removed between columns, so every column is taken from the same width.
template <typename T, typename E>
std::vector<std::vector<double>>
Patch<T,E>::introduction_jacobian(const std::vector<size_t>& species_index,
                                  const std::vector<double>& state_before,
                                  double time_before) {
  const size_t n_state = ode_size();
  const size_t n_trait = trait_adjoint_size();
  const size_t n_out = n_state + species_index.size() * node_type::ode_size();
  util::check_length(state_before.size(), n_state);

  std::vector<double> in(state_before);
  in.reserve(n_state + n_trait);
  for (const typename T::value_type* p : ad_parameters()) {
    in.push_back(odelia::util::to_passive(*p));
  }
  util::check_length(in.size(), n_state + n_trait);

  auto active = this->template rebind<tangent>();
  std::vector<std::vector<double>> ret(n_out,
                                       std::vector<double>(in.size(), 0.0));
  for (size_t c = 0; c < in.size(); ++c) {
    std::vector<tangent> x(in.size());
    for (size_t j = 0; j < in.size(); ++j) {
      x[j] = in[j];
      set_direction(x[j], (j == c) ? 1.0 : 0.0);
    }
    // The traits first, for the reason the transpose writes them first: a
    // quantity the state determines reads them while deriving it.
    size_t at = n_state;
    for (tangent* p : active.ad_parameters()) {
      *p = x[at++];
    }
    util::check_length(at, x.size());
    std::vector<tangent> y(n_out);
    active.apply_insertion(species_index, time_before, x.begin(), y);
    for (size_t r = 0; r < n_out; ++r) {
      ret[r][c] = derivative_along(y[r]);
    }
    for (size_t i : species_index) {
      active.species[i].remove_newest_node();
    }
  }
  return ret;
}

template <typename T, typename E>
void Patch<T,E>::tolerance_scales(double, std::vector<double>& scales) const {
  scales.assign(ode_size(), 1.0);
  if constexpr (HasSoil<E>) {
    const size_t first = ode_size() - environment.ode_size();
    const size_t n = environment.n_resources();
    std::fill_n(scales.begin() + static_cast<std::ptrdiff_t>(first), n,
                control.ode_tol_scale_soil);
  }
}

template <typename T, typename E>
bool Patch<T,E>::ode_state_valid(const std::vector<double>& y) const {
  // The environment block first, and separately: it is the trailing part of the
  // ODE vector, it is where integrator overshoot shows up (TF24's soil water,
  // driven past its bounds by a step inherited across a discrete change), and
  // the completed step's state never reaches check_finite_ode_state(), which
  // runs per stage. Finiteness -- a node's log_density is legitimately -Inf, so
  // this must not be extended over the species block -- and, for a soil, each
  // layer at or below its saturation.
  state_refusal_.clear();
  const size_t n_env = environment.ode_size();
  if (n_env > 0 && y.size() >= n_env) {
    for (size_t i = y.size() - n_env; i < y.size(); ++i) {
      if (!util::is_finite(y[i])) {
        state_refusal_ = "environment state " +
                         util::to_string(i - (y.size() - n_env) + 1) +
                         " is " + util::format_double(y[i]);
        return false;
      }
    }
    if constexpr (HasSoil<E>) {
      const auto first = y.begin() + static_cast<std::ptrdiff_t>(y.size() - n_env);
      state_refusal_ = environment.saturation_refusal(first);
      if (!state_refusal_.empty()) {
        return false;
      }
    }
  }

  // Resolved on the concrete strategy, so a model that appends or inserts a
  // state gets its own positions rather than its base's. Named rather than
  // indexed because a strategy that declared the index would be declaring
  // something its own state_names() already says.
  static const std::vector<size_t> bounded = [] {
    const std::vector<std::string> names = T::state_names();
    std::vector<size_t> ret;
    for (const std::string& name : T::non_negative_states()) {
      const auto found = std::find(names.begin(), names.end(), name);
      if (found == names.end()) {
        util::stop("Model declares '" + name + "' as a non-negative state "
                   "and does not carry it");
      }
      ret.push_back(static_cast<size_t>(found - names.begin()));
    }
    return ret;
  }();
  if (bounded.empty()) {
    return true;
  }
  // Asked as "is it inside", so a NaN fails: NaN < 0.0 is false, and a test
  // for being outside lets it through.
  const auto inside = [](double v) { return v >= 0.0 && util::is_finite(v); };
  const auto refuse = [&](size_t s, const std::string& where, size_t i,
                          double v) {
    state_refusal_ = "species " + util::to_string(s + 1) + ", " + where + ": '" +
                     T::state_names()[i] + "' is " + util::format_double(v) +
                     ", outside [0, Inf)";
    return false;
  };
  const size_t stride = node_type::ode_size();
  size_t at = 0;
  for (size_t s = 0; s < species.size(); ++s) {
    const auto& sp = species[s];
    for (size_t k = 0; k < sp.size(); ++k, at += stride) {
      for (const size_t i : bounded) {
        if (!inside(y[at + i])) {
          return refuse(s, "node " + util::to_string(k + 1), i, y[at + i]);
        }
      }
    }
    at += sp.open_ode_size();
    // The top layer's block follows the species' nodes. Its individual holds the
    // same bounded states as a node's; it is checked once it carries density.
    // A non-finite density is refused first: tested only as "> 0", a NaN layer
    // would read as an empty one and its pool would go unchecked.
    if (sp.top_ode_size() > 0) {
      const size_t density_at = at + individual_type::ode_size();
      if (!util::is_finite(y[density_at])) {
        state_refusal_ = "species " + util::to_string(s + 1) +
                         ": the top layer's density is " +
                         util::format_double(y[density_at]);
        return false;
      }
      if (y[density_at] > 0.0) {
        for (const size_t i : bounded) {
          if (!inside(y[at + i])) {
            return refuse(s, "top layer", i, y[at + i]);
          }
        }
      }
      at += sp.top_ode_size();
    }
  }
  return true;
}

}

#endif
