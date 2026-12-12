// -*-c++-*-
#ifndef PLANT_PLANT_DETERMINISTIC_PATCH_RUNNER_H_
#define PLANT_PLANT_DETERMINISTIC_PATCH_RUNNER_H_

#include <plant/solvers/schedule.h>
#include <plant/gradients/census_gradient.h>
#include <odelia/ode_solver.hpp>
#include <plant/community/patch.h>
#include <plant/solvers/patch_runner.h>
#include <plant/solvers/events.h>

#include <odelia/sweep.hpp>

#include <algorithm>
#include <limits>
#include <map>
#include <cmath>
#include <limits>
#include <span>
#include <tuple>

using namespace Rcpp;

namespace plant {

// A census differentiated on both of its input sets, one row per metric each.
// Kept as a pair because they come out of one recording: handing them back
// separately is what let two callers take two recordings of one function.
struct census_rows {
  odelia::ode::adjoint_batch state;  // one column per ODE state entry
  odelia::ode::adjoint_batch trait;  // one column per registered trait
};

// A strategy whose inner solve can find no row for a census metric, and says so
// by recording a refusal rather than throwing through a live tape. A model with
// no inner solve (FF16) declares none, and the two readers below compile to
// "nothing was refused" for it.
template <typename T>
concept RecordsRefusal = requires(T& s) {
  { s.recorded_refusal->happened() } -> std::convertible_to<bool>;
};

// The refusal any of a patch's species recorded, with the one thing a species
// knows about itself filled in. Read after a recording rather than during one:
// what a leaf could not record is not something a void interface can return, so
// it is left where the leaf is and collected here.
template <typename Patch>
refusal recorded_refusal(Patch& patch) {
  if constexpr (RecordsRefusal<typename Patch::strategy_type>) {
    for (size_t i = 0; i < patch.size(); ++i) {
      refusal why = *patch.at_species(i).strategy_ptr()->recorded_refusal;
      if (why.happened()) {
        why.species = static_cast<int>(i + 1);
        return why;
      }
    }
  }
  return refusal{};
}

// It latches for as long as the storage behind it lives, so it is cleared where
// the call that reads it starts rather than trusted to be clean.
template <typename Patch>
void clear_recorded_refusal(Patch& patch) {
  if constexpr (RecordsRefusal<typename Patch::strategy_type>) {
    for (size_t i = 0; i < patch.size(); ++i) {
      *patch.at_species(i).strategy_ptr()->recorded_refusal = refusal{};
    }
  }
}

// `f` called as on a thread that is not R's, with `context` the thread's
// worker context: util::stop() throws a plain exception there, handed back as
// its message (empty on success), and the environment and its light field
// count their clamps into `context`, zeroed first. The thread's own context
// is put back after.
template <class F>
std::string run_as_worker(util::worker_context& context, F&& f) {
  context.environment_clamps.assign(CLAMP_SITE_COUNT, 0);
  context.light_clamps.assign(CLAMP_SITE_COUNT, 0);
  util::worker_context* const outer = util::current_worker();
  util::set_current_worker(&context);
  std::string why;
  try {
    f();
  } catch (const std::exception& e) {
    why = e.what();
  } catch (...) {
    why = "an exception that is not a std::exception";
  }
  util::set_current_worker(outer);
  return why;
}

// DeterministicPatchRunner: plant's deterministic solver, which integrates the
// size-density PDE by
// the method of characteristics.
//
// Owns a Patch (the population being integrated), a Schedule (when each
// species' nodes are introduced), and an ODE Solver. It steps the patch
// forward by repeatedly: introducing all nodes due at the current time, then
// integrating the patch ODE system up to the next introduction time.
//
// The patch owns all of the ecology (fitness, offspring, competition, error
// computations); the deterministic runner is the time-stepping/scheduling layer
// on top of it.
// Most r_* members are thin facades that expose the C++ API to R via RcppR6.
template <typename T, typename E>
class DeterministicPatchRunner : public PatchRunner<DeterministicPatchRunner<T, E>, Patch<T, E>> {
  typedef PatchRunner<DeterministicPatchRunner<T, E>, Patch<T, E>> base_type;
  friend base_type;
  // Both hooks are found by concept, so a member misspelt in a strategy would
  // switch one off with every number finite: a solve that keeps its choices
  // would search again on a replay, or a refusal would go unread. A strategy
  // that declares the record must take part in it, and one that keeps choices
  // has an inner solve that can refuse.
  static_assert(!requires { typename T::solved_values; } || KeepsSolvedChoices<T>,
                "a strategy declaring solved_values must define store_solved, "
                "load_solved and end_solved");
  static_assert(!KeepsSolvedChoices<T> || RecordsRefusal<T>,
                "a strategy that keeps its inner solve's choices must record "
                "its refusals (recorded_refusal)");
public:
  // ---- Type aliases ------------------------------------------------------
  typedef T                strategy_type;
  typedef E                environment_type;
  typedef Individual<T, E> individual_type;
  typedef Node<T, E>       node_type;
  typedef Species<T, E>    species_type;
  using typename base_type::patch_type;
  using typename base_type::parameters_type;

  // ---- Construction ------------------------------------------------------
  // An empty `ev` means "no events supplied": the schedule then comes from
  // p.node_schedule_times.
  DeterministicPatchRunner(parameters_type p, environment_type e, plant::Events ev, plant::Control c);

  // ---- Simulation lifecycle ----------------------------------------------

  // Run the whole schedule, from the run's start time (zero, or a resumed run's
  // export time) to completion. After run_mutant(), the invaders run as a
  // community of their own, on the schedule their parameters make.
  void run();

  // Advance to the first leg boundary at or past `t`, or to the end of the
  // schedule, and refresh `patch`. A run that has not begun begins first, as
  // run() does, so a sequence of these is a run() leg for leg; a finished one
  // is left where it is. What a caller driving a run from outside needs -- a
  // convergence test between legs, an export at a time of its choosing --
  // without a Patch copy per step.
  void run_to(double t);

  // Extend the run into the future, for a patch whose seed rain becomes known
  // one stretch at a time: every species is introduced at each of `times`,
  // ascending and all after the current time, and its birth rate over the
  // stretch they close is set, one vector per species with one rate per time.
  // birth_rate[i][k] holds over (times[k - 1], times[k]], and the first over
  // the stretch from the current time, or from the end of what was appended
  // before where that is later. Nothing appended is revised, and no rate the
  // patch has read changes (Model::birth_rate_appended says how the rate is
  // read). The run carries on with its usual stepping and stops exactly at each
  // added time; a run() or reset() runs the whole extended schedule again under
  // the same rates. A time past max_patch_lifetime raises it, which the
  // "patch_age" weighting refuses, its regime being set by the lifetime.
  // Refused for a runner pinned to recorded steps, and for one holding
  // invaders.
  void extend(const std::vector<double>& times,
              const std::vector<std::vector<double>>& birth_rate);
  // What extend() appended, per species: `from`, the time the first segment
  // starts after; `to`, each segment's end; and `birth_rate`, its rate. Empty
  // for a runner never extended.
  Rcpp::List r_birth_rate_appended() const;

  // run_to(t), on a thread that is not R's, as one of a set of runners
  // advanced together (PatchEngine::advance_together()), through
  // run_as_worker(): nothing on such a thread may raise an R error (hazard
  // 19). The cohorts are rated in the plain loop for the call, whatever
  // `threads` says: the runners are what is shared out, and the cohort loop's
  // own workers would clear this thread's worker context on leaving it.
  // Neither changes a number.
  std::string run_to_off_main_thread(double t);
  // Why this runner cannot be advanced off R's thread, or empty: `collect`
  // copies the patch at each step, and a copy of its Parameters preserves the
  // R closure they carry, which only R's thread may do.
  std::string refusal_off_main_thread() const;
  // Whether run_to(t) lands exactly on `t`: an entry not yet taken, or the end.
  bool stops_at(double t) const { return schedule.stops_at(t); }

  // A thinned record of the run: one summary per `snapshot_interval` years,
  // taken at the run's start and at the first leg boundary at or past each
  // later multiple, where `history` is a copy of the whole patch per leg. Zero,
  // the default, records none. Per species it keeps the node counts, the
  // tallest cohort with density, the trapezium of the carried density over the
  // birth-date grid, and every node's lifetime offspring output; and the
  // environment's own state.
  double snapshot_interval = 0.0;
  struct species_snapshot {
    size_t n_nodes = 0;
    size_t n_live = 0;
    size_t n_retired = 0;
    double height_max = 0.0;
    // The trapezium of the carried density over the birth-date grid, plus what
    // the top layer carries.
    double density = 0.0;
    double top_density = 0.0;
    std::vector<double> fecundity;
  };
  struct snapshot {
    double time = 0.0;
    std::vector<species_snapshot> species;
    std::vector<double> environment;
  };
  Rcpp::List r_snapshots() const;

  // Integrate `p`'s strategies as invaders of this runner's last run: they take its
  // steps, meet its pulses, harvests and extremes, and read the field it made at each
  // rate evaluation, which none of them moves. Destructive -- `p` becomes this
  // runner's parameters, and its outputs are `p`'s.
  void run_mutant(parameters_type p);
  // Integrate `p`'s strategies as invaders of a stand at a fixed point: every
  // one of them stands in ONE field, the resident's as it stands now, constant for
  // the whole of their run. Where run_mutant() reads a resident's
  // recorded field step by step, a fixed point has a single field, so nothing
  // is recorded and nothing read back, and an invader takes its own steps. The
  // field is taken at the first call, from the state the resident has reached
  // -- run it to its fixed point first -- and every later call stands in the
  // same one. Destructive, as run_mutant() is: `p` becomes this runner's
  // parameters, and its outputs are `p`'s.
  void run_mutant_constant(parameters_type p);

  // Run, keeping the state at each accepted step, and return one row per step.
  //
  // A run pinned to this run's times and sizes reproduces these states bit for
  // bit, and is cheaper because it attempts no step it will reject. A rejected
  // attempt can move patch state that is not ODE state, but whatever it leaves
  // behind is rebuilt from the state before anything reads it.
  // The record the run kept, read in place off the solver: one row per accepted
  // step carrying its time, the size that reached it and the state there. Not a
  // copy and not a re-pairing -- the solver holds exactly this.
  using recording = std::span<const odelia::ode::step_record<patch_type>>;
  recording store_recording();

  // Set before run() to keep the state at every accepted step. The reverse pass
  // needs those states and cannot recover them from a finished run, so a run that
  // did not keep them has to be repeated -- one whole forward integration. Off by
  // default because the store is one double per state entry per step and a forward
  // run has no use for it.
  bool keep_states = false;

  // How many workers rate the patch's cohorts (Patch::set_cohort_workers): 1
  // rates them one after another. Set before run(). It changes how long a run
  // takes and nothing it computes, which is why it is here and not in Control.
  int threads = 1;
  // Whether a run that begins from an initial state refuses one whose cohorts'
  // log densities fall faster than 100 per year
  // (Patch::check_initial_density_rates). A field of the runner, as `threads`
  // is, and not of Parameters, because it changes no number a run computes,
  // only whether it starts: R clears it for a state export_patch_state()
  // made, which is one a run was already integrating, and keeps it for a
  // state written by hand.
  bool check_initial_state = true;
  // The trade-off closure the parameters carry (Parameters::hyperpar), which no
  // run reads. A patch engine builds its runners without it, so that building,
  // copying and destroying one calls no R, and gives it back to the copies it
  // hands to R.
  void set_hyperpar(SEXP f) { parameters.hyperpar = f; }
  // Whether run_mutant() takes invaders that start from a state of their own,
  // p.initial_state. Off, such a state is refused as one add_mutant() kept
  // from a resident's export. Invaders that cross a disturbance that does not
  // reset the patch resume from where the residents' previous run left them.
  bool invaders_from_state = false;
  // How many cohort rate evaluations the run's workers made; zero for a run
  // that rated every cohort in the plain loop, whatever it was asked.
  size_t r_cohorts_rated_on_workers() {
    return solver.get_system_ref().cohorts_rated_on_workers();
  }

  // Adaptively refine the node-introduction schedule entirely in C++:
  // repeatedly run, flag nodes whose combined error exceeds schedule_eps,
  // and bisect the interval below each flagged node (upwind scheme), up to
  // schedule_nsteps times. An interval whose ends are adjacent doubles cannot
  // be bisected: it is left, its node recorded in unsplittable_node_times, and
  // a pass that can split nothing it flags ends the refinement. Ends on a run
  // of the schedule it leaves, keeping states if keep_states is set.
  void refine_schedule();

  // Return patch, schedule and solver to their t = 0 state; clear history.
  void reset();

  // The field run_mutant_constant() holds; empty until its first call.
  recorded_field constant_field;
  // Whether the last run was run_mutant_constant()'s, which the gradient refuses.
  bool ran_in_constant_field = false;
  // True once every scheduled node introduction has been consumed; the
  // solver's time. Both PatchRunner's.
  using base_type::complete;
  using base_type::time;

  // Every metric the stand reports at the end of a run, in the order
  // stand_metrics() lists them. The codomain is the list's length.
  std::vector<double> census() const;

  // One stand metric: a census sum over the species, or one species' fitness.
  // One list serves the value, the forward tangent and the reverse sweep, so a
  // metric is added here and nowhere else.
  struct stand_metric {
    enum class kind { census, net_reproduction_ratio, offspring_production };
    kind what;
    // The census metric, or the species, this one reads.
    size_t index;
    std::string name;
  };

  // The census metrics the strategy declares, then, for a strategy that
  // declares its fitness differentiable, each species' net reproduction ratio
  // and offspring production, named for the species as a column is:
  // "1.net_reproduction_ratio". Built per call because the species count is
  // the run's; the order is fixed by this function alone.
  std::vector<stand_metric> stand_metrics() const {
    std::vector<stand_metric> ret;
    const auto& census_list = metrics_of<patch_type>();
    for (size_t m = 0; m < census_list.size(); ++m) {
      ret.push_back({stand_metric::kind::census, m, census_list[m].name});
    }
    if constexpr (DeclaresFitnessMetrics<T>) {
      for (size_t i = 0; i < patch.size(); ++i) {
        const std::string species = util::to_string(static_cast<int>(i + 1));
        ret.push_back({stand_metric::kind::net_reproduction_ratio, i,
                       species + ".net_reproduction_ratio"});
        ret.push_back({stand_metric::kind::offspring_production, i,
                       species + ".offspring_production"});
      }
    }
    return ret;
  }

  // Which of the two kinds a metric is, for the R side to split on.
  static const char* metric_kind_name(const stand_metric& m) {
    return m.what == stand_metric::kind::census ? "census" : "fitness";
  }

  // One metric read off `p`, at whatever scalar it carries. Templated on the
  // patch so the value and its derivative are the same reduction at two
  // scalars.
  template <class P>
  static typename P::value_type metric_value(const P& p, const stand_metric& m) {
    switch (m.what) {
    case stand_metric::kind::census:
      return census_sum(p, metrics_of<P>()[m.index]);
    case stand_metric::kind::net_reproduction_ratio:
      return p.net_reproduction_ratio_of(m.index);
    case stand_metric::kind::offspring_production:
      return p.offspring_production_of(m.index);
    }
    util::stop("metric_value: unknown metric kind");
    return typename P::value_type(0.0); // not reached
  }

  // What a census of this model reads, at whatever scalar `P` carries. The one
  // place a strategy is asked, and the one place the question is refused for a
  // strategy that does not answer it: a census over a list nothing declared
  // would otherwise fail inside whichever loop reached for it.
  template <class P>
  static const auto& metrics_of() {
    static_assert(Censusable<typename P::strategy_type>,
                  "a census of this model is being taken, so its strategy must "
                  "declare census_metrics()");
    return P::strategy_type::census_metrics();
  }

  // One metric summed over every species of `p`, in species order, with each
  // species' term appended to `by_species` where one is given. Templated on
  // the patch so the value and its derivative are the same reduction at two
  // scalars.
  template <class P>
  static typename P::value_type census_sum(
      const P& p, const census_metric<typename P::strategy_type>& metric,
      std::vector<typename P::value_type>* by_species = nullptr) {
    typename P::value_type tot = 0.0;
    for (size_t i = 0; i < p.size(); ++i) {
      const typename P::value_type term = p.at_species(i).census_integral(metric);
      tot += term;
      if (by_species) {
        by_species->push_back(term);
      }
    }
    return tot;
  }

  // The reverse pass runs on the birth-date coordinate only, and refuses the
  // other one here rather than answering it. On the height coordinate the
  // abscissa is state, so the quadrature weights carry a derivative nothing
  // supplies and the density rate carries a compression term the recorded step
  // does not compute: the sweep is then the transpose of a function the forward
  // model is not evaluating. Nothing about the arithmetic
  // complains, and the two coordinates are different functions rather than two
  // discretisations of one -- one census metric's trait sensitivity changes
  // sign between them -- so the answer would be finite, plausible and wrong.
  // An invader starts from an empty patch in the resident's world. Parameters
  // that carry an initial state -- a resident's export, kept by add_mutant() on
  // resumed parameters -- would initialise it with the resident's stand under the
  // invader's traits.
  static void require_invader_starts_empty(const parameters_type& p,
                                           const char* entry) {
    if (!p.initial_state.empty()) {
      util::stop(std::string(entry) + ": an invader starts from an empty patch, "
                 "but these parameters carry an initial state (a resident's "
                 "export, kept by add_mutant() on resumed parameters, perhaps). "
                 "Clear p$initial_state, p$n_initial_cohorts, "
                 "p$initial_node_times, p$initial_patch_density and "
                 "p$initial_pr_patch_survival.");
    }
  }

  // The sweep crosses an event with that event's own Jacobian: a harvest or a
  // climate extreme as a shift in log density, a pulse as the map it applied,
  // capped or not.
  //
  // With the absorbing top layer on, a harvest or a climate extreme is not a
  // shift in log density. The layer carries its density and weights as they
  // are, and the event scales them by its survival fraction. An event at an
  // introduction instant also comes between the recorded state and the
  // absorption the sweep replays from it. Both would leave every number finite
  // and wrong (17% in S_D's fitness column on a test stand), so an event that
  // reached any cohort is refused.
  void require_transposable_events(const char* entry) const {
    const bool layer = control.absorb_epsilon > 0.0;
    for (const EventRecord& rec : event_log) {
      if (layer &&
          (rec.type == EventType::Harvest ||
           rec.type == EventType::ClimateExtreme) &&
          rec.applied.size() > 1 && rec.applied[1] > 0.0) {
        util::stop(std::string(entry) + ": the event at t = " +
                   util::format_double(rec.time) + " removed density with the "
                   "absorbing top layer on, and the gradient does not "
                   "transpose an event on the layer. Set "
                   "control$absorb_epsilon = 0, or difference the metric.");
      }
    }
  }

  void require_birth_date_coordinate(const char* entry) const {
    // A private root-zone column couples cohorts through the patch -- the
    // mixing and land-transfer terms of Patch::private_water_exchange -- outside
    // the per-cohort block the recording describes, so its gradient would be a
    // different function's. No census is declared for TF24w, so no gradient
    // entry point is compiled for it, and this keeps it that way.
    static_assert(!HasPrivateWater<T>,
                  "TF24w's private root-zone water is not differentiable");
    if (!plant::density_in_birth_date(control,
                                      T::density_in_birth_date_default)) {
      util::stop(std::string(entry) +
                 ": the reverse-mode gradient runs on the birth-date "
                 "size-density coordinate only. Set "
                 "control$node_density_coordinate = \"birth_date\" and re-run.");
    }
    // The absorbing top layer needs nothing here. Absorption runs inside the
    // insertion map the sweep transposes, at the sweep's scalar, so what an
    // absorbed cohort carries into the layer and the height the layer is pinned
    // at are differentiated with it. Which cohorts go is a selection on state,
    // read off the recorded values and held fixed, as a pinned-step difference
    // holds it while no cohort sits at the absorbing height.

    // A constant field is exogenous to the run that stands in it, but the sweep's
    // rebound patches rebuild their field from their own state, so a sweep of a
    // run in one would transpose a different run's field. run_mutant_constant()
    // clears the field before it returns, so what is asked is whether the run
    // these outputs came from stood in one, not whether one is in use now.
    if (patch.has_constant_field() || ran_in_constant_field) {
      util::stop(std::string(entry) +
                 ": this run stands in a constant field (run_mutant_constant), which "
                 "the gradient does not transpose.");
    }
  }

  // What a strategy rules out whatever its trajectory, refused before the run
  // is recorded -- which can mean repeating it -- rather than met in the first
  // differentiated rate evaluation. Asked only by the entry points that
  // differentiate the rates: the census's state adjoint at one state does not
  // read a sapwood controller's sensitivity, and answers with one on.
  void require_differentiable_rates(const char* entry) const {
    if constexpr (requires(const T& s) {
                    { s.gradient_refusal() } -> std::convertible_to<std::string>;
                  }) {
      for (size_t i = 0; i < patch.size(); ++i) {
        const std::string why =
          patch.at_species(i).strategy_ptr()->gradient_refusal();
        if (!why.empty()) {
          util::stop(std::string(entry) + ": species " +
                     util::to_string(static_cast<int>(i + 1)) + ": " + why);
        }
      }
    }
  }

  // d(census)/d(ODE state) and d(census)/d(trait) at the current time, one row
  // per metric each, from one recording. The state half is what the reverse pass
  // starts from; the trait half is what no sweep produces, because a metric
  // reads the traits itself and the boundary node's own quantities are rebuilt
  // when the state is set. Columns as ode_state writes them, and as
  // census_trait_gradient reports them.
  census_rows census_state_and_trait_rows() const;

  // d(census)/d(trait), one row per metric and one column per trait in each
  // strategy's ad_parameters() order, species-major. Requires an adaptive run to
  // have resolved the schedule this runs on.
  //
  // `extra_stops` names recorded steps at which the sweep stops and resumes. The
  // adjoint recursion is linear in the step, so composition over steps is
  // associative and any split must give the same numbers bit for bit; a
  // difference is something carried across a step boundary that is not the
  // adjoint. Splits outside a segment's interior are ignored, so a caller may
  // pass a boundary index without special-casing it.
  //
  // Returns the numbers AND what each of them is. The two travel together
  // because a row of doubles cannot say whether it is an answer: a refusal
  // anywhere in a metric's sweep makes that metric's whole gradient undefined,
  // and not-a-number is the only mark a bare matrix carries. Within a metric
  // that answered, every column is a number the sweep computed -- an exact zero
  // included, which is why a parameter no gradient exists for is refused by name
  // rather than given a column.
  census_gradient
  // `which_metrics` names the rows to sweep, empty meaning every one. A metric
  // not asked for is not started and not swept, so asking for one costs one --
  // which is what a caller differentiating a single census wants and what
  // computing all of them and subsetting the answer does not give.
  census_trait_gradient(const std::vector<size_t>& extra_stops = {},
                        const std::vector<std::string>& which_metrics = {});

  // Whether the forward route can walk this model. A strategy that keeps its
  // inner solve's choices cannot be walked: the walk at the lane scalar would
  // solve those values again rather than load what the run chose, and so
  // differentiate a function the run never computed.
  static constexpr std::size_t forward_lanes_max = 8;
  static constexpr bool walks_forward =
    !KeepsSolvedChoices<T> &&
    PatchRebindable<T, E, odelia::ode::tangent_lanes<forward_lanes_max>>;

  // The same rows as census_trait_gradient, for the trait columns named in
  // `columns` (positions in its column order) and no others, by forward
  // tangents of the recorded run, one direction per lane. A walk costs about
  // a run plus a share per lane, and the sweep costs the same whatever the
  // number of columns, so this is the cheaper route for a few columns and the
  // sweep for many. Each answer's columns follow `columns`.
  //
  // The tangent carries the census's own reading of the traits with it, so the
  // direct term the sweep starts from is in the answer without being added.
  // Refused as the sweep refuses: the same requirements, and a refusal any
  // species recorded during a walk, or a derivative that is not finite (the
  // forward form of an adjoint that overflowed), costs every metric. Only the
  // columns asked for are checked, where the sweep's overflow can be in any.
  census_gradient
  census_trait_gradient_forward(const std::vector<size_t>& columns,
                                const std::vector<std::string>& which_metrics = {});

  // The node census: the terms a census sums, before they are summed. One row
  // per column of each species' size distribution (Species::node_census), the
  // species in order, and in each row the column's density, then each census
  // metric, then each node metric the strategy declares, as
  // node_quantity_names() lists them. A summary of the size distribution that
  // no census metric expresses -- a count of stems in a diameter class -- is
  // a function of these, so its derivative is theirs carried through it.
  std::vector<std::string> node_quantity_names() const;

  // The node census at whatever scalar `P` carries, flattened row by row.
  // Templated on the patch so the value, the forward tangent and the seeded
  // recording read one function at three scalars.
  template <class P>
  static std::vector<typename P::value_type> node_outputs(const P& p) {
    std::vector<typename P::value_type> out;
    const auto& census = metrics_of<P>();
    for (size_t i = 0; i < p.size(); ++i) {
      if constexpr (DeclaresNodeMetrics<typename P::strategy_type>) {
        p.at_species(i).node_census(out, census,
                                    P::strategy_type::node_metrics());
      } else {
        p.at_species(i).node_census(out, census);
      }
    }
    return out;
  }

  // The node census at each of `times`, in order: each row's time, species
  // (1-based) and abscissa, and the values flattened row by row, the times
  // after one another. No times is the current state, which needs no
  // recording; any time is read off the recording, at the row the run reached
  // it (arrival_row), so the run must have landed there.
  struct node_table {
    std::vector<double> time;
    std::vector<int> species;
    std::vector<double> abscissa;
    std::vector<double> values;
  };
  node_table node_census_at(const std::vector<double>& times);

  // The recorded row at which the run reached `time`: the step that landed
  // there, before anything scheduled at that instant applied. A run lands on
  // every scheduled time -- an introduction, an event, a census -- and on the
  // end of the run; any other time is refused, naming `entry`.
  size_t arrival_row(recording rec, double time, const char* entry) const;

  // arrival_row for each of `times`, which must ascend strictly; the run's
  // last row for no times.
  std::vector<size_t> census_rows_at(recording rec,
                                     const std::vector<double>& times,
                                     const char* entry) const;

  // d(node census)/d(trait) by forward tangents of the recorded run: one row per
  // entry of node_census_at(times)'s values, one column per entry of `columns`
  // (positions in the census gradient's column order). One walk reads every
  // time on its way. The cost is the forward route's, a walk per
  // forward_lanes_max columns, and does not depend on the number of rows, which
  // is why the node census is differentiated this way and not by the sweep,
  // whose cost is a walk back per row. Requirements and refusals are
  // census_trait_gradient_forward's.
  census_gradient
  node_trait_gradient_forward(const std::vector<size_t>& columns,
                              const std::vector<double>& times = {});

  // The trait gradient of sum_r seed[r] * values[r], over node_census_at(times)'s
  // values, by one reverse sweep: what a caller with a scalar summary of the node
  // census -- a calibration loss -- needs, holding that summary's derivative with
  // respect to each row, at the cost of one census metric whatever the number of
  // rows or times. The sweep runs back from the last time and takes each
  // earlier time's share of the seed on as it reaches that time's row. One row
  // of the census gradient's columns. Requirements and refusals are
  // census_trait_gradient's.
  census_gradient seeded_trait_gradient(const std::vector<double>& seed,
                                        const std::vector<double>& times = {});

  // The four references the ladder checks census_trait_gradient against.

  // The same quantity differenced, by moving the prepared strategy exactly where
  // the recording sets its direction. It referees the trait half above while sharing none of
  // it: that one records the census and sweeps a tape, this one evaluates the
  // census twice. A difference that rebuilt from Parameters would re-run
  // preparation and carry the birth-size channel the differentiated path imposes
  // to zero, so this one perturbs in place.
  std::vector<std::vector<double>> census_trait_difference(double rel);

  // One exact directional derivative of the census, by a forward tangent of the
  // same trajectory stepped at the sizes the run recorded. `direction` carries
  // one weight per trait, species-major in each strategy's ad_parameters()
  // order; a coordinate direction gives one Jacobian column and a mixed one a
  // contraction. Returns one tangent per metric, and writes the metrics the
  // pinned run itself reached: a reference whose value disagrees with the model is a
  // reference to a different function, and the gap is this check's own floor.
  std::vector<double> census_trait_tangent(const std::vector<double>& direction,
                                           std::vector<double>& value);

  // One exact directional derivative of the census with respect to the first
  // recorded state, by a forward tangent stepped at the sizes the run recorded.
  // `direction` carries one weight per component of that state.
  //
  // No trait, no derived quantity and no census direct term is on this path, so
  // it isolates how the trajectory carries a perturbation to a state a cohort
  // starts at, and census_initial_state_pinned is what referees it.
  //
  // `segment` picks where the direction is set, and only a state a sweep can be
  // RE-ENTERED at will do -- one whose width matches a piece's start, since a
  // walk resuming anywhere else is a width apart from the rows it would carry.
  // `j >= 1` is the state reached just after the jth introduction, which no
  // record holds and the map rebuilds. 0 is the first recorded state, and what
  // it carries is the run's setup: nothing, an introduction the schedule placed
  // at the initial time, or the cohorts a resumed patch was initialised with, which
  // can be several per species at birth dates before the run began.
  std::vector<double>
  census_initial_state_tangent(const std::vector<double>& direction,
                               std::vector<double>& value,
                               size_t segment = 0);

  // The census a plain-double run on the recorded steps reaches from
  // `state0`. Differencing it moves the state the tangent above sets, through
  // the same steps and the same introductions, so the two differentiate one
  // function and a disagreement is the propagation's own.
  std::vector<double>
  census_initial_state_pinned(const std::vector<double>& state0,
                              size_t segment = 0);

  // The pinned run both entry points above take. `fill` fills the scalar state
  // the run starts from, given the recorded one.
  //
  // Storing a trajectory runs the model, so the filling is handed in rather than
  // applied by the caller: a caller reading the recorded state for itself would
  // store twice and run twice.
  template <class Scalar, class Fill>
  std::vector<Scalar> pinned_run_from(size_t from_segment, Fill fill);

  // The Control entries that move the trajectory or move which states answer,
  // and so move the gradient: the tolerances and the step of the solves inside
  // a rate evaluation, the schedule's refinement tolerance, and the curvature
  // floor. The floor is here for the second reason rather than the first: it
  // changes no forward number and still decides which rows exist. One list for
  // every model, so an entry a model does not read can refuse a comparison of
  // two of its gradients that are equal, and none can let through two that
  // differ in it.
  //
  // ⚠️ EACH NAME BESIDE ITS VALUE, because three of the six are 1e-3 at the
  // defaults. Attached by position one file away, a transposed ci_abs_tol and
  // gradient_curvature_floor would leave both readable and plausible, and
  // stand_gradient_compare() refusing on the wrong pair. census_gradient.cpp
  // states the rule: a name is what crosses, because a position means a
  // different entry as soon as the list changes.
  std::vector<std::pair<std::string, double>> gradient_control() const {
    return {{"GSS_tol_abs", control.GSS_tol_abs},
            {"ci_abs_tol", control.ci_abs_tol},
            {"node_gradient_eps", control.node_gradient_eps},
            {"schedule_eps", control.schedule_eps},
            {"gradient_curvature_floor", control.gradient_curvature_floor},
            {"offspring_height_tol", control.offspring_height_tol}};
  }

  // ---- R interface -------------------------------------------------------

  // Run / parameters / state access: r_parameters(), r_patch(), r_get_state(),
  // r_schedule() and the schedule setters are PatchRunner's.

  // Every diagnostic below reads the LIVE system rather than r_patch(), and the
  // reason is narrower than r_patch() being a snapshot: it is live for the tallies
  // a strategy owns and stale for the ones the environment owns.
  //
  // Species::strategy_ptr() hands back the shared_ptr by value, so a copied Patch
  // shares one strategy with the live one and every tally on it aliases -- which
  // is why the ladder reads leaf_placements() straight off r_patch(). The
  // environment is a Patch member by value, so its half is a real copy, and a
  // sweep advances the live one afterwards through be_at_step's
  // compute_environment. Reading the live system is what covers both halves under
  // one rule.

  // The classification tally the FORWARD run built, one row per species and one
  // column per operating-point kind.
  std::vector<std::vector<size_t>> operating_point_counts() {
    const patch_type& live = solver.get_system_ref();
    std::vector<std::vector<size_t>> ret;
    ret.reserve(live.size());
    for (size_t i = 0; i < live.size(); ++i) {
      ret.push_back(live.at_species(i).strategy_ptr()->operating_point_counts);
    }
    return ret;
  }
  // The same for the clamp sites, which are counted for the same reason: a
  // clamped row and a true zero are the same number.
  //
  // The sites live in several objects and the list is one, so the environment's
  // tallies are ADDED to the species' rather than reported beside them -- a
  // caller asking how often a site fired is asking about the site, not about
  // which object happened to reach it. The environment is one, so its counts
  // land on the first row. A model whose strategy or environment keeps no tally
  // of its own (FF16's environment, FF16's leaf) contributes none.
  std::vector<std::vector<size_t>> clamp_counts() {
    const patch_type& live = solver.get_system_ref();
    std::vector<std::vector<size_t>> ret;
    ret.reserve(live.size());
    for (size_t i = 0; i < live.size(); ++i) {
      const auto s = live.at_species(i).strategy_ptr();
      std::vector<size_t> row = s->clamps.forward;
      // The leaf's own sites keep ONE tally across both paths, because the leaf
      // solves in double on both and every rebound copy shares its storage. So the
      // forward share is the total less what the sweep was measured to take.
      if constexpr (requires { s->leaf.clamp_counts(); }) {
        const std::vector<std::size_t> leaf_total = s->leaf.clamp_counts();
        const std::vector<size_t>& swept = *s->clamps.differentiated;
        for (std::size_t k = 0; k < leaf_total.size(); ++k) {
          const std::size_t at = CLAMP_LEAF_FIRST + k;
          if (at >= CLAMP_SITE_COUNT) { break; }
          row[at] += leaf_total[k] > swept[at] ? leaf_total[k] - swept[at] : 0;
        }
      }
      ret.push_back(row);
    }
    for_each_environment_tally(live, [&](const clamp_counter& c) {
      add_environment_clamps(ret, c.forward);
    });
    return ret;
  }
  // And the same sites counted where the sweep runs, which is the only path a
  // clamp severs a row on. The forward tally cannot stand in for this one: the
  // sweep visits the recorded steps rather than every solve.
  std::vector<std::vector<size_t>> clamp_counts_differentiated() {
    const patch_type& live = solver.get_system_ref();
    std::vector<std::vector<size_t>> ret;
    ret.reserve(live.size());
    for (size_t i = 0; i < live.size(); ++i) {
      ret.push_back(*live.at_species(i).strategy_ptr()->clamps.differentiated);
    }
    for_each_environment_tally(live, [&](const clamp_counter& c) {
      add_environment_clamps(ret, *c.differentiated);
    });
    return ret;
  }
  // The smallest profit curvature the differentiated path met, one per species.
  // A guard that held and a guard nothing reached report the same green, so the
  // distance to the floor is carried out beside the refusals it did not raise.
  std::vector<double> curvature_margins() {
    const patch_type& live = solver.get_system_ref();
    std::vector<double> ret;
    ret.reserve(live.size());
    for (size_t i = 0; i < live.size(); ++i) {
      ret.push_back(*live.at_species(i).strategy_ptr()->curvature_margin);
    }
    return ret;
  }

  // Every diagnostic this runner reports, back to where a run starts from: the
  // operating-point tally, the strategy's clamp counts on both paths, the leaf's
  // and its root model's, the curvature margin, and the environment's clamps.
  //
  // One call rather than five, because a caller wanting one of them before a run
  // wants all of them: a count carried in from an earlier run reads as this run's.
  // A model that keeps no leaf tally or no operating-point tally (FF16) clears
  // the tallies it has. The leaf's reset is guarded by the READER's test, so a
  // leaf whose tally clamp_counts() reads is always cleared here: guarded by
  // its own name, a renamed reset would compile and leave the previous run's
  // counts in the forward share.
  void clear_diagnostics() {
    const patch_type& live = solver.get_system_ref();
    for (size_t i = 0; i < live.size(); ++i) {
      const auto s = live.at_species(i).strategy_ptr();
      s->clamps.clear();
      if constexpr (requires { s->operating_point_counts; }) {
        std::vector<size_t>& c = s->operating_point_counts;
        c.assign(c.size(), 0);
      }
      if constexpr (requires { s->leaf.clamp_counts(); }) {
        s->leaf.clear_clamp_counts();
      }
      if constexpr (requires { s->curvature_margin; }) {
        *s->curvature_margin = -1.0;
      }
    }
    for_each_environment_tally(live, [](clamp_counter& c) { c.clear(); });
  }
  const std::vector<patch_type> &r_history() const { return history; }
  // One recorded step, 1-based as R counts, and how many there are. Reading
  // `history` hands R a copy of every recorded patch; these copy only the one
  // asked for.
  const patch_type& r_history_at(util::index step) const {
    return history[step.check_bounds(history.size())];
  }
  size_t r_history_size() const { return history.size(); }

  // How many times the inflow boundary was evaluated over one sweep. It is
  // evaluated once per rate evaluation, and a step is recorded once and swept
  // per metric, so the count is six per step and does not scale with the metrics
  // asked for. A row that acts once per stage is multiplied by that count, so
  // the count is part of the row and belongs beside its value.
  size_t boundary_condition_evaluations() { return solver.recorded_rates(); }
  void clear_boundary_condition_evaluations() { solver.clear_recorded_rates(); }

  // The schedule read back out in the R-facing wire format, so that a run
  // whose schedule was refined can be re-run, or inspected, as events.
  Events r_events() const {
    return events_from_schedule_events(schedule.get_events());
  }
  // What the events actually did, in the order they were applied. Cleared by
  // reset(), so it always describes the run you are looking at.
  EventLog r_event_log() const { return event_log_from_records(event_log); }
  Control r_control() const { return control; }

  // ODE times: the step times the solver actually used on the last run. Carried
  // back on the parameters (`p$ode_times`) they pin the next run to those steps --
  // holding them is what says so, and no flag says it separately.
  std::vector<double> r_ode_times() const;

  // The size of the step that reached each of r_ode_times(), NaN first. Carried
  // BESIDE the times the next run repeats this one exactly; with the times
  // alone it steps TO each of them and chooses its own sub-steps, which is what
  // a difference of two runs wants -- one grid, each side free to reach it.
  std::vector<double> r_ode_step_sizes() const;
  // Each step's record of substepping the soil, beside its size: its input
  // slopes and substep ends, both empty for a step that took the soil with the
  // rest. A grid of times alone is refused across a step that would substep it.
  std::vector<std::vector<double> > r_ode_soil_input_slopes() const;
  std::vector<std::vector<double> > r_ode_soil_substep_ends() const;

  // The recording as a list of rows, each a time, the step size that reached it,
  // and the state there.
  Rcpp::List r_store_recording();

  // ---- Public state ------------------------------------------------------
  // The two toggles are exposed to R directly (access: field), so they need
  // no getter/setter wrappers.
  bool collect;                    // record a patch snapshot after each step
  bool collect_refinement_errors;  // accumulate competition errors during run
  std::vector<patch_type> history; // per-step patch snapshots when collect
  // Of the last refine_schedule() call: one entry per species, the times of
  // the nodes its last pass flagged but could not bisect below, the interval's
  // ends being adjacent doubles. Each entry is empty unless refinement gave up
  // on one; the whole is empty before any refinement.
  std::vector<std::vector<double>> unsplittable_node_times;

private:
  using base_type::parameters;
  using base_type::patch;
  using base_type::schedule;
  using base_type::solver;

  // PatchRunner's hooks: the run starts where its parameters say, which a
  // schedule built in R does not know; and a new schedule waits for the next
  // run, which resets. A stochastic runner's schedule carries its death checks,
  // which this solver has nothing to draw from, so it is refused here rather
  // than at the first check part-way through a run.
  void prepare_schedule(Schedule& x) const {
    const std::vector<ScheduleEvent> events = x.get_events();
    for (const auto& e : events) {
      if (e.type == EventType::DeathCheck) {
        util::stop("This schedule holds the stochastic runner's death checks, "
                   "which the deterministic solver does not take");
      }
    }
    require_partial_harvests(events);
    x.set_start_time(parameters.initial_time);
  }
  void schedule_changed() {}

  // The rows `which_metrics` names, as positions in stand_metrics(), empty
  // meaning every one; an unknown name is refused, naming `entry`.
  std::vector<size_t> metric_rows(const std::vector<std::string>& which_metrics,
                                  const char* entry) const;

  // One forward walk over the recording, carrying columns[first] onwards, one
  // per lane and at most W. At each recorded row in `stops`, ascending, it reads
  // the outputs `read` returns from the patch it has reached, and writes each
  // one's derivative into out[m][first + k], the stops' outputs after one
  // another. Lanes past the last column carry nothing.
  template <std::size_t W, class Read>
  void forward_pass(recording rec, const std::vector<size_t>& columns,
                    size_t first, const std::vector<size_t>& stops, Read& read,
                    std::vector<std::vector<double>>& out);

  // Every forward walk `columns` needs, of the `n_out` outputs `read` returns
  // at the rows of `times` (census_rows_at), refused as a whole on a refusal
  // any walk recorded or a derivative that is not finite. The caller has
  // checked the requirements, naming `entry`.
  template <class Read>
  census_gradient forward_columns(const char* entry,
                                  const std::vector<size_t>& columns,
                                  size_t n_out,
                                  const std::vector<double>& times, Read read);

  // The environment's tallies: its own, where it keeps one, and its light
  // field's, which every model's has.
  template <class F>
  static void for_each_environment_tally(const patch_type& live, F&& f) {
    if constexpr (requires(const environment_type& e) { e.clamps; }) {
      f(live.environment_clamps());
    }
    f(live.light_field_clamps());
  }

  // One environment serves every species, so its tally has no species of its own;
  // it lands on the first row rather than being dropped or duplicated. Private
  // because the two readers above are the only callers.
  static void add_environment_clamps(std::vector<std::vector<size_t>>& ret,
                                     const std::vector<size_t>& env) {
    if (ret.empty()) {
      ret.push_back(env);
      return;
    }
    for (size_t s = 0; s < env.size() && s < ret[0].size(); ++s) {
      ret[0][s] += env[s];
    }
  }

  // Uniform grid for fixed-step forward-Euler integration (control.fixed_time_step).
  static std::vector<double> uniform_euler_times(double t0, double t1, double dt);

  // Advance one event: introduce every node due at the current time, then
  // integrate to the next introduction (or over the pinned ode times). Returns
  // the species introduced. The solver owns the patch system, so the live state
  // is solver.get_system_ref(); run() refreshes the `patch` snapshot once, after
  // its loop, rather than per event.
  std::vector<size_t> run_next();
  // Integrate from t0 to t_end in whichever of the three modes the schedule
  // and control select; see the definition.
  void integrate_to(double t0, double t_end);

  // run() without leaving an invasion: the schedule as it is now.
  void run_schedule();
  // Everything run() does before its loop: put the run at its start and record
  // what a start records. run_to() calls it once, run() every time.
  void begin();
  // A fitness window the run cannot score -- one reaching past the run's end,
  // or holding no cohort of any species -- reads NaN after the whole run, so it
  // is refused before it. Asked of the schedule the run will walk, which events
  // may have built, and of the cohorts a resume initialises.
  void check_fitness_window() const;
  // One leg, with the bookkeeping the loop keeps per leg: refinement errors,
  // the history copy, a snapshot where one is due.
  void step_leg();

  // Rethrow the exception being handled, naming the state the patch refused
  // when the solver stopped because it could not leave one: odelia reports only
  // that ode_state_valid() refused, and the patch kept why. Matched on odelia's
  // wording, so a change to it loses the name and nothing else.
  [[noreturn]] void rethrow_naming_refusal() {
    try {
      throw;
    } catch (const std::exception& e) {
      const std::string what = e.what();
      const std::string& why = solver.get_system_ref().state_refusal();
      if (!why.empty() &&
          what.find("ode_state_valid() refused") != std::string::npos) {
        util::stop(what + "; the refused state: " + why);
      }
      throw;
    }
  }
  void take_snapshot();
  bool begun = false;
  double next_snapshot = 0.0;
  std::vector<snapshot> snapshots;

  Control control;
  // Lives on the runner rather than the patch: the patch is copied into
  // `history` once per step, and a log that grew with the run would be copied
  // with it every time.
  std::vector<EventRecord> event_log;
  // The field at each state of the last recorded run that no step reached: its
  // start, then each entry's, after the entry's actions and introductions.
  std::vector<recorded_field> entry_fields;
  // The run invaders read: its steps and the field each rate evaluation was
  // taken in, kept from the first invasion until the next run(). Shared with
  // every patch that reads it, which keeps it alive however long they outlive it.
  std::shared_ptr<const std::vector<field_row>> invaded_run;
  // Its actions, which its invaders meet too.
  std::vector<ScheduleEvent> invaded_actions;
  // The earliest birth date among its cohorts, exported ones included; +inf
  // for a run with none. A cohort born after it has a cell reaching back to the
  // cohort before, which an invader's first cohort cannot have.
  double invaded_run_first_birth = std::numeric_limits<double>::infinity();
  // The stepper reads the patch's scales only through this concept, so a
  // signature that drifted from it would leave every run unscaled, silently.
  static_assert(odelia::ode::ScalesTolerances<patch_type>);
};

// ---- Construction --------------------------------------------------------

template <typename T, typename E>
DeterministicPatchRunner<T, E>::DeterministicPatchRunner(parameters_type p, environment_type e, Events ev, Control c)
    : base_type(p, e, c,
                [&ev](const parameters_type& q) { return make_schedule(q, ev); }),
      control(c) {

  parameters.validate();
  // Events that name introductions replace p's; the parameters then say so,
  // as a schedule set from R makes them, since reset() hands their times to
  // the patch, and a result's parameters are read as the schedule it ran.
  parameters.node_schedule_times = schedule.get_times();
  check_fitness_window();
  require_partial_harvests(schedule.get_events());

  collect = false;
  collect_refinement_errors = false;
  solver.set_collect(false);
}

template <typename T, typename E>
void DeterministicPatchRunner<T, E>::check_fitness_window() const {
  if (parameters.fitness_weighting != "window") {
    return;
  }
  const double start = parameters.fitness_window_start;
  const double end = parameters.fitness_window_end;
  const double max_time = schedule.get_max_time();
  // A cohort introduced at the run's end is never integrated, so the window
  // has to close before it -- by the longest lifespan that matters, which is
  // the caller's to judge.
  if (!(end < max_time)) {
    util::stop("The fitness window ends at " + util::to_string(end) +
               ", at or after the run's end (max_patch_lifetime = " +
               util::to_string(max_time) + "), so its last arrivals are never "
               "integrated. Run past the window by the longest lifespan.");
  }
  auto inside = [&](double t) { return t >= start && t <= end; };
  for (const std::vector<double>& times : schedule.get_times()) {
    if (std::any_of(times.begin(), times.end(), inside)) {
      return;
    }
  }
  if (std::any_of(parameters.initial_node_times.begin(),
                  parameters.initial_node_times.end(), inside)) {
    return;
  }
  util::stop("No cohort of any species is introduced inside the fitness window [" +
             util::to_string(start) + ", " + util::to_string(end) +
             "], so there is nothing to score.");
}

// Build a uniform grid {t0, t0 + dt, ..., t1} with spacing dt, starting exactly
// at t0 and ending exactly at t1 (the final interval may be shorter than dt).
// Used to drive forward-Euler integration between schedule events.
template <typename T, typename E>
std::vector<double> DeterministicPatchRunner<T, E>::uniform_euler_times(double t0, double t1,
                                                   double dt) {
  std::vector<double> times;
  times.push_back(t0);
  if (t1 <= t0) {
    return times;
  }
  // Number of (mostly dt-sized) intervals; the small tolerance avoids spawning
  // a spurious tiny final interval when (t1 - t0) is an FP-near multiple of dt.
  const size_t n =
      static_cast<size_t>(std::ceil((t1 - t0) / dt - 1e-10));
  for (size_t i = 1; i < n; ++i) {
    times.push_back(t0 + static_cast<double>(i) * dt);
  }
  times.push_back(t1); // exact endpoint
  return times;
}

// ---- Simulation lifecycle ------------------------------------------------

template <typename T, typename E> void DeterministicPatchRunner<T, E>::run() {
  if (invaded_run) {
    patch.read_fields_of(nullptr);
    invaded_run.reset();
    invaded_actions.clear();
    invaded_run_first_birth = std::numeric_limits<double>::infinity();
    schedule = make_schedule(parameters);
  }
  run_schedule();
}

template <typename T, typename E> void DeterministicPatchRunner<T, E>::run_schedule() {
  begin();
  try {
    while (!complete()) {
      step_leg();
    }
  } catch (...) {
    // A leg that threw leaves the solver mid-step; the next run begins afresh.
    begun = false;
    rethrow_naming_refusal();
  }
  // Expose the final state through the `patch` accessor after the loop.
  patch = solver.get_system_ref();
}

template <typename T, typename E> void DeterministicPatchRunner<T, E>::run_to(double t) {
  // NaN compares false with every time, so it would silently do nothing.
  if (std::isnan(t)) {
    util::stop("run_to: the target time is NaN");
  }
  if (!begun) {
    begin();
  }
  try {
    while (!complete() && time() < t) {
      step_leg();
    }
  } catch (...) {
    // A leg that threw leaves the solver mid-step, so a caller that catches and
    // calls run_to() again begins afresh rather than continuing from it.
    begun = false;
    rethrow_naming_refusal();
  }
  patch = solver.get_system_ref();
}

template <typename T, typename E>
void DeterministicPatchRunner<T, E>::extend(
    const std::vector<double>& times,
    const std::vector<std::vector<double>>& birth_rate) {
  // Everything is checked before anything is written, so a refusal leaves the
  // runner as it was.
  if (invaded_run) {
    util::stop("extend: this runner last ran invaders (run_mutant), which take "
               "their residents' steps; extend the residents before invading");
  }
  if (schedule.using_ode_steps()) {
    util::stop("extend: this runner is pinned to recorded ODE steps "
               "(p$ode_times), which end at max_patch_lifetime; clear them to "
               "extend it");
  }
  if (times.empty()) {
    util::stop("extend: no times were given");
  }
  for (size_t k = 0; k < times.size(); ++k) {
    if (!std::isfinite(times[k])) {
      util::stop("extend: time " + util::to_string(k + 1) + " is not finite");
    }
    if (k > 0 && !(times[k] > times[k - 1])) {
      util::stop("extend: the times must be strictly increasing; time " +
                 util::to_string(k + 1) + " is not after the one before");
    }
  }
  const size_t n_species = patch.size();
  if (birth_rate.size() != n_species) {
    util::stop("extend: one vector of birth rates per species is needed: " +
               util::to_string(n_species) + " species, and " +
               util::to_string(birth_rate.size()) + " vectors were given");
  }
  for (size_t i = 0; i < n_species; ++i) {
    if (birth_rate[i].size() != times.size()) {
      util::stop("extend: species " + util::to_string(i + 1) + " has " +
                 util::to_string(birth_rate[i].size()) + " birth rates for " +
                 util::to_string(times.size()) + " times");
    }
    for (const double b : birth_rate[i]) {
      if (!(std::isfinite(b) && b >= 0.0)) {
        util::stop("extend: species " + util::to_string(i + 1) +
                   " is given a birth rate of " + util::format_double(b) +
                   "; a birth rate is finite and not negative");
      }
    }
  }
  // How far the patch has read its birth rate: to the solver's time, or to the
  // live patch's, which a leg's final stage can leave an ulp past it.
  const double now = std::max(time(), solver.get_system_ref().time());
  if (!(times.front() > now)) {
    util::stop("extend: the first time, t = " +
               util::format_double(times.front()) + ", is not after the "
               "current time, t = " + util::format_double(now) +
               "; a patch is extended into the future only");
  }
  // Every species is appended to together, so the first one's record is
  // everyone's.
  const T& first = *patch.at_species(0).strategy_ptr();
  if (!first.birth_rate_appended_to.empty() &&
      !(times.front() > first.birth_rate_appended_to.back())) {
    util::stop("extend: the first time, t = " +
               util::format_double(times.front()) + ", is not after the end "
               "of the birth rate appended before, t = " +
               util::format_double(first.birth_rate_appended_to.back()) +
               "; an appended birth rate is never revised");
  }
  if (times.back() > schedule.get_max_time() &&
      parameters.fitness_weighting == "patch_age") {
    util::stop("extend: t = " + util::format_double(times.back()) +
               " is past max_patch_lifetime = " +
               util::format_double(schedule.get_max_time()) + ", and under the "
               "\"patch_age\" weighting the lifetime sets the distribution of "
               "patch ages, which raising it would change for every cohort "
               "already born. Build the runner with the lifetime it needs, or "
               "weight fitness by \"none\" or \"window\"");
  }

  schedule.extend(times);
  parameters.max_patch_lifetime = schedule.get_max_time();
  // A record of the steps the last run took (refine_schedule() leaves one) no
  // longer describes this one, and would pin a new runner to a shorter run.
  parameters.ode_times.clear();
  parameters.ode_step_sizes.clear();
  parameters.ode_soil_input_slopes.clear();
  parameters.ode_soil_substep_ends.clear();
  // Both patches read the schedule they run on to rebuild the shape at a
  // recorded step (Patch::introduced_at); the live one is the solver's.
  parameters.node_schedule_times = schedule.get_times();
  patch.set_introduction_times(parameters.node_schedule_times);
  solver.get_system_ref().set_introduction_times(parameters.node_schedule_times);
  // The strategies are the ones the species run, which the runner's patch and
  // the solver's share, and which a reset keeps: so a run() repeats the
  // extended run. The parameters' copies are left as they were built.
  for (size_t i = 0; i < n_species; ++i) {
    T& s = *patch.at_species(i).strategy_ptr();
    if (s.birth_rate_appended_to.empty()) {
      s.birth_rate_appended_from = now;
    } else if (s.birth_rate_appended_to.back() < now) {
      // The last rate has held since its end, and holds on up to now.
      s.birth_rate_appended_to.push_back(now);
      s.birth_rate_appended.push_back(s.birth_rate_appended.back());
    }
    s.birth_rate_appended_to.insert(s.birth_rate_appended_to.end(),
                                    times.begin(), times.end());
    s.birth_rate_appended.insert(s.birth_rate_appended.end(),
                                 birth_rate[i].begin(), birth_rate[i].end());
  }
}

template <typename T, typename E>
Rcpp::List DeterministicPatchRunner<T, E>::r_birth_rate_appended() const {
  Rcpp::List ret(patch.size());
  for (size_t i = 0; i < patch.size(); ++i) {
    const T& s = *patch.at_species(i).strategy_ptr();
    ret[i] = Rcpp::List::create(
        Rcpp::_["from"] = s.birth_rate_appended_to.empty()
                            ? NA_REAL : s.birth_rate_appended_from,
        Rcpp::_["to"] = s.birth_rate_appended_to,
        Rcpp::_["birth_rate"] = s.birth_rate_appended);
  }
  return ret;
}

template <typename T, typename E>
std::string DeterministicPatchRunner<T, E>::refusal_off_main_thread() const {
  if (collect) {
    return "it collects the patch at every step (collect = TRUE), and a copy "
           "of a patch preserves the R closure its parameters carry, which only "
           "R's thread may do";
  }
  return "";
}

template <typename T, typename E>
std::string DeterministicPatchRunner<T, E>::run_to_off_main_thread(double t) {
  // The clamps counted into the context are added back below, so a tally
  // reads what a run on R's thread leaves.
  util::worker_context context;
  const int cohort_threads = threads;
  threads = 1;
  solver.get_system_ref().set_cohort_workers(1);
  const std::string why = run_as_worker(context, [&]() { run_to(t); });
  threads = cohort_threads;
  solver.get_system_ref().set_cohort_workers(cohort_threads);
  patch.set_cohort_workers(cohort_threads);
  // Into the live patch, and into the copy run_to() took of it when it
  // finished, which a failed run_to() did not take.
  auto add_counts = [&context](const patch_type& p) -> void {
    for (size_t s = 0; s < static_cast<size_t>(CLAMP_SITE_COUNT); ++s) {
      p.light_field_clamps().forward[s] += context.light_clamps[s];
      if constexpr (requires(const environment_type& e) { e.clamps; }) {
        p.environment_clamps().forward[s] += context.environment_clamps[s];
      }
    }
  };
  add_counts(solver.get_system_ref());
  if (why.empty()) {
    add_counts(patch);
  }
  return why;
}

template <typename T, typename E> void DeterministicPatchRunner<T, E>::begin() {
  // Set before reset(), which records the state the run starts from. One flag, and
  // it is the solver's: the choices this run's rate evaluations make are the same
  // recording as its states, so what keeps the states is what says the choices are
  // kept too.
  solver.set_keep_states(keep_states);
  patch.set_keep_field(keep_states);
  patch.set_cohort_workers(threads);
  reset();
  if (check_initial_state && !parameters.initial_state.empty()) {
    solver.get_system_ref().check_initial_density_rates();
  }
  entry_fields.clear();
  if (keep_states) {
    entry_fields.push_back(solver.get_system_ref().current_field());
  }
  // A run is a walk over its schedule's entries and integrates nothing between
  // them, so a resume with no entry left -- exported after its last
  // introduction -- would report its initialised state as the run's end. A run from
  // empty with no schedule is an empty run, and stays one.
  if (!parameters.initial_state.empty() && complete() &&
      time() < schedule.get_max_time()) {
    util::stop("This run has no introductions left (a resume exported after the "
               "last one?), so it would stop at t = " + util::to_string(time()) +
               " rather than run to max_patch_lifetime = " +
               util::to_string(schedule.get_max_time()) +
               ". Keep at least one introduction ahead of the export.");
  }
  // The solver owns the live patch system; operate on it directly during the
  // run and avoid per-step copies into the `patch` member.
  if (collect) {
    history.push_back(solver.get_system_ref());
  }
  if (snapshot_interval > 0.0) {
    take_snapshot();
  }
  begun = true;
}

template <typename T, typename E> void DeterministicPatchRunner<T, E>::step_leg() {
  std::vector<size_t> added = run_next();
  if (collect_refinement_errors) {
    solver.get_system_ref().collect_competition_errors(added);
  }
  if (collect) {
    history.push_back(solver.get_system_ref());
  }
  if (snapshot_interval > 0.0 && time() >= next_snapshot) {
    take_snapshot();
  }
}

template <typename T, typename E> void DeterministicPatchRunner<T, E>::take_snapshot() {
  const patch_type& live = solver.get_system_ref();
  snapshot s;
  s.time = time();
  for (size_t i = 0; i < live.size(); ++i) {
    const species_type& sp = live.at_species(i);
    species_snapshot ss;
    ss.n_nodes = sp.size();
    double tallest = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> density;
    density.reserve(sp.size());
    for (auto it = sp.node_begin(); it != sp.node_end(); ++it) {
      const double d = odelia::util::to_passive(it->get_density());
      density.push_back(d);
      if (d > 0.0) {
        ++ss.n_live;
        const double h = odelia::util::to_passive(it->height());
        if (!(h <= tallest)) {
          tallest = h;
        }
      }
      if (it->retired()) {
        ++ss.n_retired;
      }
      ss.fecundity.push_back(odelia::util::to_passive(it->fecundity()));
    }
    // The top layer is a cohort with density, pinned at its height.
    ss.top_density = sp.top_density();
    if (ss.top_density > 0.0 && !(sp.top_height() <= tallest)) {
      tallest = sp.top_height();
    }
    ss.height_max = tallest;
    // The carried density integrated over the birth-date grid: individuals per
    // unit area on that coordinate.
    ss.density = (sp.size() > 1 ? util::trapezium(sp.node_times(), density) : 0.0) +
      ss.top_density;
    s.species.push_back(std::move(ss));
  }
  // The environment's block is the tail of the state vector.
  std::vector<double> state(live.ode_size());
  live.ode_state(state.begin());
  s.environment.assign(state.begin() + live.node_ode_size(), state.end());
  snapshots.push_back(std::move(s));
  next_snapshot = (std::floor(time() / snapshot_interval) + 1.0) * snapshot_interval;
}

template <typename T, typename E> Rcpp::List DeterministicPatchRunner<T, E>::r_snapshots() const {
  Rcpp::List ret(snapshots.size());
  for (size_t k = 0; k < snapshots.size(); ++k) {
    const snapshot& s = snapshots[k];
    Rcpp::List species(s.species.size());
    for (size_t i = 0; i < s.species.size(); ++i) {
      const species_snapshot& ss = s.species[i];
      species[i] = Rcpp::List::create(
          Rcpp::_["n_nodes"] = static_cast<int>(ss.n_nodes),
          Rcpp::_["n_live"] = static_cast<int>(ss.n_live),
          Rcpp::_["n_retired"] = static_cast<int>(ss.n_retired),
          Rcpp::_["height_max"] = ss.height_max,
          Rcpp::_["density"] = ss.density,
          Rcpp::_["top_density"] = ss.top_density,
          Rcpp::_["fecundity"] = ss.fecundity);
    }
    ret[k] = Rcpp::List::create(Rcpp::_["time"] = s.time,
                                Rcpp::_["species"] = species,
                                Rcpp::_["environment"] = s.environment);
  }
  return ret;
}

template <typename T, typename E>
std::vector<size_t> DeterministicPatchRunner<T, E>::run_next() {
  std::vector<size_t> ret;
  const double t0 = time();
  // The live patch system is owned by the solver; mutate it in place.
  auto &sys = solver.get_system_ref();

  const schedule_entry& intro = schedule.next();

  // Resume support: if the next scheduled entry is in the future, integrate
  // the gap up to it without introducing any node. This happens on the first
  // step of a run resumed from an exported state -- the patch is already
  // populated (in reset()) and starts at parameters.initial_time, which falls
  // before the first residual schedule entry -- and on the first step of an
  // invader starting inside a resident's window with no cohorts yet. It never
  // happens for a run from empty, whose schedule starts at t0 = 0, so the
  // normal path below is unchanged. The gap is crossed the same three ways the
  // intervals below are, a pinned schedule included: a resumed run's recording
  // starts at the resumed time and its first interval is this one.
  if (intro.time > t0) {
    solver.set_state_from_system();
    integrate_to(t0, intro.time);
    return ret; // empty: nothing introduced this step
  }

  double t_end;
  this->take_entry(t0, t_end);
  // The species this introduction names, which the schedule grouped when it was
  // set rather than the run regrouping them by walking equal times.
  ret = intro.species;

  // Every action at this instant applies before the introductions, so a node
  // introduced here sees the post-event environment. The schedule holds
  // them already ordered by event_type_rank, so this is a walk and not a sort --
  // and `intro` stays valid across the pop, which only moved the cursor.
  for (const auto& a : intro.actions) {
    event_log.push_back(sys.apply_event(a));
  }
  sys.introduce_nodes(ret, intro.time);
  solver.set_state_from_system();
  // The insertion, as its own row: it holds the wider state the introduction just
  // reached, which is what the next step runs from and which no step reached.
  // Recorded here because this is where the width changes.
  solver.push_insertion();
  if (keep_states) {
    entry_fields.push_back(sys.current_field());
  }

  integrate_to(t0, t_end);

  return ret;
}

// One interval of the run, from the instant the solver stands at to the next
// scheduled entry. Three integration modes:
//  - a recorded schedule (an invader taking its residents' steps): step
//    exactly to the cached times via the full RKCK stepper, by their recorded
//    step sizes when the schedule carries them;
//  - fixed-step forward Euler (control.fixed_time_step > 0): walk a uniform
//    sub-grid between this instant and the next;
//  - otherwise: adaptive, error-controlled RKCK to the next instant.
template <typename T, typename E>
void DeterministicPatchRunner<T, E>::integrate_to(double t0, double t_end) {
  if (schedule.using_ode_steps()) {
    if (control.fixed_time_step > 0.0) {
      // A recorded field is kept per rate evaluation, and forward Euler makes
      // one per step where RKCK makes six -- so a schedule recorded under one
      // cannot be run under the other. Refuse rather than mis-integrate.
      util::stop("fixed_time_step (forward Euler) is not supported for a pinned "
                 "ODE schedule");
    }
    // Each recorded step carries the size it took and the time it reached, so a
    // pinned run lands where the run landed rather than a rounding short of it.
    // Stepping to the times instead would take different steps, because a size
    // differenced back out of two recorded times is not the size that was taken.
    //
    // A size is NaN where the schedule is a grid rather than a recording, and
    // the step is taken TO that time instead. The step reaching the interval's
    // end is taken as recorded, which is the arithmetic of a step to it where
    // the soil was not substepped; a schedule holding no step there steps to it.
    // Deciding that per interval rather than per schedule is what silently
    // integrated those intervals adaptively.
    const std::vector<odelia::ode::schedule_row> inside =
        schedule.schedule_within(t0, t_end);
    if (!inside.empty()) {
      solver.advance_schedule(inside);
    }
    if (!util::identical(solver.time(), t_end)) {
      solver.advance_fixed({solver.time(), t_end});
    }
  } else if (control.fixed_time_step > 0.0) {
    solver.advance_euler(
        uniform_euler_times(t0, t_end, control.fixed_time_step));
  } else {
    solver.advance_adaptive({solver.time(), t_end});
  }
}

// An invader grows in a field it does not move: every strategy in `p` is an
// invader, and one with the traits of the run it reads comes back with that
// run's fitness.
//
// A run that kept no field is run again on its own steps to keep one.
template <typename T, typename E>
void DeterministicPatchRunner<T, E>::run_mutant(parameters_type p) {
  // A private root-zone column exchanges water with the others outside any
  // field a recording keeps, so an invader of it would reproduce nothing: a
  // copy of a TF24w resident scored its first cohort 60% off.
  if constexpr (HasPrivateWater<T>) {
    util::stop("run_mutant: TF24w's private root-zone water is not in the "
               "field a replay reads, so its invaders cannot be replayed; run "
               "them beside the residents instead");
  }
  if (!invaders_from_state) {
    require_invader_starts_empty(p, "run_mutant");
  }
  if (!invaded_run) {
    if (solver.steps_taken().size() < 2) {
      util::stop("Run a resident first to generate a competitive landscape");
    }
    if (entry_fields.empty()) {
      schedule.set_ode_steps(solver.steps_taken());
      const bool kept = keep_states;
      keep_states = true;
      run_schedule();
      keep_states = kept;
    }
    // Every action of the residents' run, pulses included. A pulse moves only
    // the environment, which an invader reads from the recording, but the
    // residents' run stopped there and re-rated in the post-pulse field. An
    // invader that stepped through would start its next step from rates taken
    // in the pre-pulse field.
    for (const auto& e : schedule.get_events()) {
      if (e.type == EventType::NodeIntroduction) {
        continue;
      }
      if (e.target == EventTarget::Species) {
        util::stop("run_mutant: the resident's run has a harvest or climate "
                   "extreme at t = " + util::to_string(e.time_introduction()) +
                   " on one species, and an invader is none of them");
      }
      invaded_actions.push_back(e);
    }
    const recording rec = solver.recording();
    const size_t entries = std::count_if(
        rec.begin(), rec.end(), [](const auto& row) { return row.insertion; });
    util::check_length(entry_fields.size(), entries + 1);
    auto entry = entry_fields.begin();
    std::vector<field_row> rows;
    rows.reserve(rec.size());
    for (const auto& row : rec) {
      field_row r{row, {}};
      for (size_t i = 0; i < row.solved.size(); ++i) {
        r.fields[i] = row.solved[i].field;
      }
      if (&row == &rec.front() || row.insertion) {
        r.fields[odelia::ode::end_stage] = *entry++;
      }
      rows.push_back(std::move(r));
    }
    invaded_run =
        std::make_shared<const std::vector<field_row>>(std::move(rows));
    for (const double t : parameters.initial_node_times) {
      invaded_run_first_birth = std::min(invaded_run_first_birth, t);
    }
    for (const auto& times : parameters.node_schedule_times) {
      if (!times.empty()) {
        invaded_run_first_birth = std::min(invaded_run_first_birth, times.front());
      }
    }
  }
  // On the birth-date coordinate a cohort's density carries establishment
  // averaged over its cell, and a species' first cell starts at its first
  // birth date. A residents' cohort born after their first reaches back over
  // the interval before it; an invader's first cohort, born at the same date,
  // does not, whether the residents introduced before it or resumed from an
  // export. Under rain pulses, where establishment is close to a switch, a
  // copy of the resident scored that cohort 10-20% off. A window weighting it
  // would score the difference.
  if (p.disturbance != nullptr && p.disturbance->is_arrival_weighting() &&
      plant::density_in_birth_date(control, T::density_in_birth_date_default)) {
    for (size_t i = 0; i < p.node_schedule_times.size(); ++i) {
      const std::vector<double>& times = p.node_schedule_times[i];
      if (!times.empty() && times.front() > invaded_run_first_birth &&
          p.disturbance->density(times.front()) > 0.0) {
        util::stop("run_mutant: species " + util::to_string(i + 1) +
                   "'s first cohort, born at t = " +
                   util::to_string(times.front()) + ", is weighted by the "
                   "window, but its establishment cannot reach back before "
                   "its birth as the residents' cohort born then does. Open "
                   "the window after the invaders' first introduction, or "
                   "introduce them earlier");
      }
    }
  }
  if (!util::identical(p.initial_time, invaded_run->front().time)) {
    util::stop("run_mutant: the residents' run starts at t = " +
               util::to_string(invaded_run->front().time) +
               ", so its invaders start there; set p$initial_time to that "
               "(it is " + util::to_string(p.initial_time) + ")");
  }
  // An introduction the residents did not make falls between their evaluations,
  // where no field was kept.
  std::vector<double> introduced;
  for (const auto& row : *invaded_run) {
    if (row.insertion) {
      introduced.push_back(row.time);
    }
  }
  for (size_t i = 0; i < p.node_schedule_times.size(); ++i) {
    for (const double t : p.node_schedule_times[i]) {
      if (std::none_of(introduced.begin(), introduced.end(),
                       [t](double u) { return util::identical(u, t); })) {
        util::stop("run_mutant: species " + util::to_string(i + 1) +
                   " is introduced at t = " + util::to_string(t) +
                   ", where the resident introduced nothing");
      }
    }
  }
  parameters = p;
  patch.overwrite_parameters(parameters);
  patch.read_fields_of(invaded_run);
  schedule = make_schedule(parameters);
  for (const auto& a : invaded_actions) {
    schedule.add_action(a);
  }
  schedule.set_ode_steps(*invaded_run);
  run_schedule();
}

template <typename T, typename E>
void DeterministicPatchRunner<T, E>::run_mutant_constant(parameters_type p) {
  require_invader_starts_empty(p, "run_mutant_constant");
  if (!constant_field.kept) {
    if (!begun) {
      util::stop("Run the resident to its fixed point before taking its field "
                 "for an invader");
    }
    // Built afresh from the state the resident is at, rather than read off
    // whichever rate evaluation last touched the environment, which is a
    // stage of the last step and not its end.
    patch_type& live = solver.get_system_ref();
    live.r_compute_environment();
    constant_field = live.current_field();
  }
  parameters = p;
  patch.overwrite_parameters(parameters);
  patch.read_fields_of(nullptr);
  schedule = make_schedule(parameters);
  // reset() copies the patch into the solver, so the constant field reaches every
  // rate evaluation of the run.
  patch.use_constant_field(constant_field);
  // Cleared once the invaders have run, or failed to: their outputs are in
  // `patch`, and a later run of this runner -- a resident's, a pinned run, a recording
  // -- must build its own field. The next call uses
  // DeterministicPatchRunner::constant_field again.
  try {
    run();
  } catch (...) {
    patch.clear_constant_field();
    solver.get_system_ref().clear_constant_field();
    throw;
  }
  patch.clear_constant_field();
  solver.get_system_ref().clear_constant_field();
  // Cleared, but what the run left behind -- its outputs, and any recording it
  // kept -- was made in the constant field. Cleared by the next reset().
  ran_in_constant_field = true;
}

template <typename T, typename E>
typename DeterministicPatchRunner<T, E>::recording DeterministicPatchRunner<T, E>::store_recording() {
  // Run only if this run kept no states to read. Reading does not consume them,
  // and a walk puts the patch back on the last recorded step when it is done, so
  // a second consumer reads the same record rather than repeating the run.
  //
  // Asked of this flag and not of the solver: run() is what sets the solver's
  // from this one, so asking the solver is asking it what it was just told.
  if (!keep_states) {
    keep_states = true;
    run_schedule();
  }

  // Handed back as the solver holds it. The state, the time it was reached at and
  // the size that reached it are one record there, so nothing here pairs them and
  // nothing copies them -- projecting the three apart and rebuilding the same row
  // would be work whose only product is a chance to mispair.
  return solver.recording();
}

template <typename T, typename E>
void DeterministicPatchRunner<T, E>::refine_schedule() {
  // Refinement pairs each node's error with a schedule time, and a frozen cohort
  // has no error to pair; the top layer would also make each iteration depend on
  // which cohorts the last one absorbed.
  if (control.absorb_epsilon > 0.0) {
    util::stop("refine_schedule: refining the node schedule with the absorbing "
               "top layer on is not supported. Refine with "
               "control$absorb_epsilon = 0 and run the refined schedule with it.");
  }
  collect_refinement_errors = true;
  const double eps = control.schedule_eps;
  // A pass is bisected against and discarded, so it keeps no states; states
  // asked for are kept by the run the result stands on.
  const bool keep = keep_states;
  keep_states = false;
  unsplittable_node_times.assign(schedule.get_times().size(), std::vector<double>());

  // Whether the last pass's run is of the schedule refinement leaves: it
  // converged, or could split nothing it flagged.
  bool ran_final = false;
  for (size_t step = 0; step < control.schedule_nsteps; ++step) {
    try {
      run(); // resets, then runs with collect_refinement_errors set
    } catch (...) {
      keep_states = keep;
      throw;
    }

    const std::vector<std::vector<double>> node_error = patch.refinement_error_by_node();
    std::vector<std::vector<double>> times = schedule.get_times();

    // Flag nodes whose refinement error exceeds the threshold. A species' nodes
    // are its starting ones, which a resumed run holds and no time here made,
    // then one per time, so its last times.size() errors are the schedule's.
    // A node's interval reaches back to the node before, so the first
    // scheduled node has none here to bisect.
    std::vector<std::vector<bool>> split(node_error.size());
    bool any = false;
    for (size_t i = 0; i < node_error.size(); ++i) {
      if (node_error[i].size() < times[i].size()) {
        util::stop("refine_schedule: species " + util::to_string(i + 1) +
                   " holds fewer nodes than its schedule introduced");
      }
      const size_t held = node_error[i].size() - times[i].size();
      split[i].assign(times[i].size(), false);
      for (size_t j = 1; j < times[i].size(); ++j) {
        if (node_error[i][held + j] > eps) {
          split[i][j] = true;
          any = true;
        }
      }
    }
    for (std::vector<double>& nodes : unsplittable_node_times) {
      nodes.clear();
    }
    if (!any) {
      ran_final = true; // no interval needs refining
      break;
    }

    // Bisect flagged intervals and install the denser schedule. Steps pinned
    // from the parameters were taken on the schedule before it. An interval
    // halved down to adjacent doubles has no midpoint left to introduce a node
    // at, so it is recorded and left whole: a node error that does not fall
    // with the interval's width (a jump the trapezium rule straddles) is
    // otherwise bisected pass after pass until the midpoint rounds onto an end.
    // Where nothing flagged could be split, another pass would rerun the same
    // schedule, so refinement stops on it, unconverged.
    bool any_split = false;
    for (size_t i = 0; i < times.size(); ++i) {
      const size_t before = times[i].size();
      times[i] = util::bisect_flagged_intervals(times[i], split[i], unsplittable_node_times[i]);
      any_split = any_split || times[i].size() > before;
    }
    if (!any_split) {
      ran_final = true;
      break;
    }
    schedule.set_times(times);
    schedule.r_clear_ode_steps();
  }

  // Leave Parameters self-describing: the schedule here, and below the ODE
  // times of the run that took it. Set before that run, as reset() hands it to
  // the patch, whose walks over the run's record read it.
  parameters.node_schedule_times = schedule.get_times();

  // The result reports the schedule it leaves, so a refinement that ran out of
  // passes runs the schedule its last bisection made (and one allowed no pass
  // runs the schedule it was given).
  keep_states = keep;
  if (!ran_final || keep_states) {
    run();
  }

  // Carried out in the parameters so a later run of them takes this schedule,
  // which is what these two fields are for on the way IN. Read off the solver's
  // one record rather than through two accessors: a time and the size that
  // reached it are paired there, and pairing them again here is a chance to
  // pair them wrong.
  const std::vector<odelia::ode::schedule_row> taken = solver.steps_taken();
  parameters.ode_times.clear();
  parameters.ode_step_sizes.clear();
  parameters.ode_times.reserve(taken.size());
  parameters.ode_step_sizes.reserve(taken.size());
  for (const odelia::ode::schedule_row& step : taken) {
    parameters.ode_times.push_back(step.time);
    parameters.ode_step_sizes.push_back(step.step_size);
  }
  parameters.ode_soil_input_slopes =
    substep_field(taken, &odelia::ode::subsystem_substeps::input_slope);
  parameters.ode_soil_substep_ends =
    substep_field(taken, &odelia::ode::subsystem_substeps::ends);
}

template <typename T, typename E> void DeterministicPatchRunner<T, E>::reset() {
  // The schedule may have been changed since the patch was built, and a
  // reconciliation during the sweep reads it to work out the shape at a step.
  // Refreshed where the run that uses it begins, which is the one place both
  // the patch and the solver are put back to t = 0.
  patch.set_introduction_times(parameters.node_schedule_times);
  // The insertion map applies the actions too, so it is handed the ones this
  // run applies.
  std::vector<ScheduleEvent> actions;
  for (const ScheduleEvent& e : schedule.get_events()) {
    if (!e.is_node_introduction()) {
      actions.push_back(e);
    }
  }
  patch.set_scheduled_actions(std::move(actions));
  this->restart();
  // Sync the snapshot back from the solver's reset system.
  patch = solver.get_system_ref();
  history.clear();
  event_log.clear();
  snapshots.clear();
  begun = false;
  ran_in_constant_field = false;
}


// ---- R interface ---------------------------------------------------------
//
// The fitness values and the per-node error signals are read from the patch,
// which computes them (patch.h).

template <typename T, typename E>
std::vector<double> DeterministicPatchRunner<T, E>::r_ode_times() const {
  return solver.times();
}

template <typename T, typename E>
std::vector<double> DeterministicPatchRunner<T, E>::r_ode_step_sizes() const {
  return solver.step_sizes();
}

template <typename T, typename E>
std::vector<std::vector<double> > DeterministicPatchRunner<T, E>::r_ode_soil_input_slopes() const {
  return substep_field(solver.steps_taken(),
                       &odelia::ode::subsystem_substeps::input_slope);
}

template <typename T, typename E>
std::vector<std::vector<double> > DeterministicPatchRunner<T, E>::r_ode_soil_substep_ends() const {
  return substep_field(solver.steps_taken(),
                       &odelia::ode::subsystem_substeps::ends);
}

template <typename T, typename E>
Rcpp::List DeterministicPatchRunner<T, E>::r_store_recording() {
  const recording rec = store_recording();
  Rcpp::List ret(rec.size());
  for (size_t i = 0; i < rec.size(); ++i) {
    ret[i] = Rcpp::List::create(
        Rcpp::_["time"] = rec[i].time,
        Rcpp::_["step_size"] = rec[i].step_size,
        // Which of the two kinds a row is.
        // odelia records an insertion; to a reader of plant it is the
        // introduction that made it.
        Rcpp::_["introduction"] = rec[i].insertion,
        Rcpp::_["state"] = rec[i].state);
  }
  return ret;
}

template <typename T, typename E>
std::vector<double> DeterministicPatchRunner<T, E>::census() const {
  const std::vector<stand_metric> metrics = stand_metrics();
  std::vector<double> ret;
  ret.reserve(metrics.size());
  for (const stand_metric& metric : metrics) {
    ret.push_back(odelia::util::to_passive(metric_value(patch, metric)));
  }
  return ret;
}

template <typename T, typename E>
std::vector<std::string> DeterministicPatchRunner<T, E>::node_quantity_names() const {
  std::vector<std::string> ret{"density"};
  for (const auto& metric : metrics_of<patch_type>()) {
    ret.push_back(metric.name);
  }
  if constexpr (DeclaresNodeMetrics<T>) {
    for (const auto& metric : T::node_metrics()) {
      ret.push_back(metric.name);
    }
  }
  return ret;
}

// The census differentiated with respect to the state AND the traits, from ONE
// recording of one metric algebra, so the seam between the halves is the solver's
// own rather than a second one written here.
//
// The order the halves are written in is the reason they are one recording rather
// than two calls: the traits are placed first and the state loaded after, so a
// quantity the state determines is derived at the traits the recording registered.
// Loading the state first derives it at the values they had before.
//
// set_state_and_boundary rebuilds the environment and the boundary node from the state
// it is given. Both are on the census's path -- the boundary node is the
// reduction's lower grid point and is not ODE state -- so the recording must carry
// that rebuild. Loading the state without it leaves the boundary node at the values
// it was copied with, and its whole contribution to the seed is then exactly zero
// with nothing thrown. Loading it with set_ode_state alone leaves the condition at
// its first evaluation, which is not the one census() reads.
//
// One patch, one tape, one recording, and an adjoint per metric. The recording does
// not depend on which metric is being asked for -- it writes every metric into y
// and only the adjoint picks one out -- so one recording serves every metric.
//
// ⚠️ Clear the tape once, before the recording, and never between metrics.
// Clearing a tape returns its derivative-slot counter to zero, so an active value
// built outside a sweep loop and read inside it refers, after a clear, to a slot
// that now belongs to something else: every metric after the first comes back
// wrong, with nothing raised, while the first is right. Sweeping a batch keeps
// to this: between sweeps only the derivative slots are returned to zero.
template <typename T, typename E>
census_rows DeterministicPatchRunner<T, E>::census_state_and_trait_rows() const {
  require_birth_date_coordinate("census_state_and_trait_rows");
  using scalar = odelia::ode::adjoint_scalar<double>;

  std::vector<double> state(patch.ode_size());
  patch.ode_state(state.begin());

  const std::vector<stand_metric> metrics = stand_metrics();
  const size_t n_metric = metrics.size();
  census_rows ret;
  ret.trait.assign(n_metric, patch.trait_adjoint_size());

  auto reduce = [&](auto& active, typename std::vector<scalar>::const_iterator x,
                    std::vector<scalar>& y) -> void {
    // The traits carry their derivative from where they sit on the strategy; this
    // buffer is the state and nothing else.
    active.set_state_and_boundary(x, time());
    for (size_t m = 0; m < metrics.size(); ++m) {
      y[m] = metric_value(active, metrics[m]);
    }
  };
  // One recording, so the tape and the rebind are odelia's to make. A sweep taking
  // many hands in the tape it holds for the sweep.
  odelia::ode::state_and_parameter_adjoints(
      patch, state, odelia::ode::adjoint_batch::identity(n_metric), reduce,
      ret.state, ret.trait);
  return ret;
}

// The census twice per trait, at the current state, with the strategy moved
// in place.
// See the declaration for why it perturbs rather than rebuilds.
template <typename T, typename E>
std::vector<std::vector<double>>
DeterministicPatchRunner<T, E>::census_trait_difference(double rel) {
  require_birth_date_coordinate("census_trait_difference");
  const std::vector<stand_metric> metrics = stand_metrics();
  const size_t n_metric = metrics.size();
  const size_t n_state = patch.ode_size();

  std::vector<double> state(n_state);
  patch.ode_state(state.begin());
  const double time_ = time();

  // The patch answers for this order; walking the species here would be free to
  // walk it differently.
  const std::vector<typename T::value_type*> pars = patch.ad_parameters();

  // The state is re-set on every evaluation, which is what makes the moved trait
  // reach the quantities a state determines -- the boundary node among them.
  auto census_at = [&](std::vector<double>& out) -> void {
    patch.set_state_and_boundary(state.begin(), time_);
    out.clear();
    for (const stand_metric& metric : metrics) {
      out.push_back(odelia::util::to_passive(metric_value(patch, metric)));
    }
  };

  std::vector<std::vector<double>> ret(n_metric,
                                       std::vector<double>(pars.size(), 0.0));
  std::vector<double> up, dn;
  for (size_t c = 0; c < pars.size(); ++c) {
    const double base = odelia::util::to_passive(*pars[c]);
    const double h = std::max(std::abs(base) * rel, rel);
    *pars[c] = base + h;
    census_at(up);
    *pars[c] = base - h;
    census_at(dn);
    *pars[c] = base;
    for (size_t m = 0; m < n_metric; ++m) {
      ret[m][c] = (up[m] - dn[m]) / (2.0 * h);
    }
  }
  // Leave the patch where it was found, so this call is repeatable beside the
  // recording that shares its state.
  census_at(up);
  return ret;
}

// Named rather than positional: a caller indexing by position gets a different
// metric's gradient when the list changes, and nothing says so.
template <typename T, typename E>
std::vector<size_t>
DeterministicPatchRunner<T, E>::metric_rows(const std::vector<std::string>& which_metrics,
                                            const char* entry) const {
  const std::vector<stand_metric> metrics = stand_metrics();
  std::vector<size_t> rows;
  if (which_metrics.empty()) {
    rows.resize(metrics.size());
    for (size_t m = 0; m < rows.size(); ++m) {
      rows[m] = m;
    }
    return rows;
  }
  for (const std::string& want : which_metrics) {
    size_t at = metrics.size();
    for (size_t m = 0; m < metrics.size(); ++m) {
      if (want == metrics[m].name) {
        at = m;
        break;
      }
    }
    if (at == metrics.size()) {
      std::string known;
      for (const stand_metric& metric : metrics) {
        known += known.empty() ? "" : ", ";
        known += metric.name;
      }
      util::stop(std::string(entry) + ": this model has no metric `" +
                 want + "`; it has " + known);
    }
    rows.push_back(at);
  }
  return rows;
}

// Set lambda on the states the census reads at T, then run the reverse pass
// back over the recorded steps. The trait adjoints accumulate across every
// cohort and every step, so the accumulator is cleared once per metric and read
// once the sweep is done, into an accumulator owned here.
template <typename T, typename E>
census_gradient
DeterministicPatchRunner<T, E>::census_trait_gradient(const std::vector<size_t>& extra_stops,
                                 const std::vector<std::string>& which_metrics) {
  require_birth_date_coordinate("census_trait_gradient");
  require_differentiable_rates("census_trait_gradient");
  // Which rows to sweep, resolved against the strategy's own list before
  // anything runs, so the shape of the answer is known on the refusal path too.
  const std::vector<size_t> rows =
    metric_rows(which_metrics, "census_trait_gradient");
  // The sweep needs the state at every accepted step, and reads them off the
  // solver itself. store_recording() repeats the run to get them unless
  // keep_states kept them the first time, and either way it may run, so the
  // adjoints below are taken after it.
  // The run's own event log says whether the sweep can cross its events, so
  // this is asked before a recording that may repeat the whole run.
  require_transposable_events("census_trait_gradient");
  store_recording();

  patch_type& live = solver.get_system_ref();

  // Cleared here so that a previous call's degeneracy cannot refuse this one.
  clear_recorded_refusal(live);
  // The adjoints and the direct term are on the gradient path too, so a refusal is
  // reachable before the sweep as well as inside it. Polled at both, and the
  // shape of the answer is known from what the caller asked for and the patch's
  // trait width either way -- so a refusal before the sweep costs the sweep and
  // nothing else.
  census_rows both = census_state_and_trait_rows();
  const size_t width = live.trait_adjoint_size();
  refusal why = recorded_refusal(live);
  odelia::ode::adjoint_batch trait_adjoint;
  census_gradient ret;
  if (!why.happened()) {
    // Every metric's sweep visits the same trajectory and differs only in its
    // adjoint, so they are carried TOGETHER: a block is recorded once and swept once
    // per metric. The recording is a model evaluation and a sweep is arithmetic,
    // so each metric after the first costs almost nothing.
    odelia::ode::adjoint_batch lambda = both.state.select(rows);

    // The accumulator the sweep adds into, owned here for the length of the sweep
    // rather than kept on the patch between calls. Every writer reaches it through
    // the driver, so a row that does not match the adjoints is a length mismatch.
    //
    // It STARTS at the direct term, which is what the total derivative is: the
    // census reads the traits as well as the state, so a metric's gradient is that
    // reading plus the sum over the trajectory. Started there rather than added at the end
    // because a term added last is a term that can be left out, and a gradient
    // missing it is a plausible number rather than an error.
    trait_adjoint = both.trait.select(rows);
    util::check_length(trait_adjoint.width(), width);

    // One segment per width, highest first, narrowing across each introduction and
    // transposing the map that took it. The solver owns that walk: what is left
    // here is the census the sweep starts from.
    //
    // ⚠️ CAUGHT BY TYPE, AND NOT BY `runtime_error`. A sweep that leaves the
    // range a double holds is not a bug in the sweep and not a state the model
    // has no meaning for, and this is the one place that can say so: the numbers
    // it would otherwise hand back are the overflow's, one per input, with
    // nothing to distinguish them from an answer. A broader catch here would read
    // a genuine length mismatch in the walk the same way.
    //
    // The refusal names NO SPECIES, and that is the honest grain: what overflowed
    // is an intermediate of one recording spanning every cohort in every stage,
    // so nothing finer has a component to attribute it to -- which is why it is
    // built here rather than recorded on a strategy the way a leaf's is.
    size_t segments = 0;
    try {
      segments = solver.sweep_adjoint(lambda, trait_adjoint, extra_stops);
    } catch (const odelia::util::AdjointOverflowError& e) {
      why = refusal{std::string("stand gradient: ") + e.what(), -1};
    }
    if (!why.happened()) {
      std::vector<std::vector<double>> at_first_state = lambda.to_vectors();

      // Polled again, because the sweep is where most refusals are raised. The
      // two diagnostics cross to the answer only here, on the one path that has
      // a sweep to describe -- so a refusal leaves them at their defaults rather
      // than being cleared back to them.
      why = recorded_refusal(live);
      if (!why.happened()) {
        ret.segments = segments;
        ret.at_first_state = std::move(at_first_state);
      }
    }
  }

  // A refusal costs every metric, and the grain is forced rather than chosen: the
  // row that could not be supplied is an intermediate of a recording spanning six
  // stages and every cohort in them, so no adjoint carries a component to attribute
  // it to.
  ret.gradient.reserve(rows.size());
  ret.why.reserve(rows.size());
  for (size_t m = 0; m < rows.size(); ++m) {
    if (why.happened()) {
      // A sum has no defined value with an undefined term, so the whole metric
      // goes -- not the cohort's column and not the parameter's entry. The
      // numbers are not-a-number rather than absent so that a caller indexing by
      // position still finds the shape it expects.
      ret.gradient.push_back(
          std::vector<double>(width, std::numeric_limits<double>::quiet_NaN()));
      ret.why.push_back(why);
      continue;
    }
    // Nothing is read against a declaration. A parameter no gradient exists for
    // cannot be asked for, so every column here carries a number the sweep
    // computed, and an exact zero in one is the sweep's answer.
    ret.gradient.emplace_back(trait_adjoint[m].begin(), trait_adjoint[m].end());
    ret.why.emplace_back();
  }

  return ret;
}

// The seed's share at each time is one output, the share's weighting of the
// node census at that time, recorded as the census's metrics are
// (census_state_and_trait_rows) on the patch put at that time's row: the traits
// placed first, the state loaded with its boundary node after, every row
// written into the outputs, and the share the one output adjoint that picks out
// their weighted sum. Its trait half is the census's own reading of the traits
// there, and is added where the sweep accumulates; its state half is where the
// sweep starts, at the last time, or what it takes on at an earlier one.
//
// The sweep is linear in its adjoint, so one sweep carrying every time's share
// from where each is taken on is the sum of a sweep per time, at the cost of
// the longest.
template <typename T, typename E>
census_gradient
DeterministicPatchRunner<T, E>::seeded_trait_gradient(const std::vector<double>& seed,
                                                      const std::vector<double>& times) {
  const char* entry = "seeded_trait_gradient";
  require_birth_date_coordinate(entry);
  require_differentiable_rates(entry);
  require_transposable_events(entry);
  const recording rec = store_recording();
  const std::vector<size_t> rows = census_rows_at(rec, times, entry);
  const node_table table = node_census_at(times);
  if (seed.size() != table.values.size()) {
    util::stop(std::string(entry) + ": the seed has " +
               util::to_string(static_cast<int>(seed.size())) +
               " entries and the node census " +
               util::to_string(static_cast<int>(table.values.size())) +
               " (rows times quantities, as node_census() returns it)");
  }
  // Where each time's share of the seed starts: its rows, times the quantities.
  const size_t n_quantity = node_quantity_names().size();
  std::vector<size_t> offset(rows.size() + 1, 0);
  for (size_t r = 0, a = 0; a < rows.size(); ++a) {
    const double t = rec[rows[a]].time;
    size_t n = 0;
    while (r < table.time.size() && util::identical(table.time[r], t)) {
      ++n;
      ++r;
    }
    offset[a + 1] = offset[a] + n * n_quantity;
  }
  util::check_length(offset.back(), seed.size());

  patch_type& live = solver.get_system_ref();
  clear_recorded_refusal(live);
  const size_t width = live.trait_adjoint_size();
  odelia::ode::adjoint_batch trait_adjoint(1, width);

  // The share at time `a`: its state adjoint returned, its trait half added
  // into trait_adjoint. A share of zeros, which includes a time with no
  // cohorts, adds nothing and is not recorded.
  using scalar = odelia::ode::adjoint_scalar<double>;
  auto share = [&](size_t a) -> odelia::ode::adjoint_batch {
    odelia::ode::be_at_step(live, rec, rows[a]);
    std::vector<double> state(live.ode_size());
    live.ode_state(state.begin());
    const std::vector<double> part(seed.begin() + offset[a],
                                   seed.begin() + offset[a + 1]);
    odelia::ode::adjoint_batch ret(1, state.size());
    if (std::all_of(part.begin(), part.end(),
                    [](double w) { return w == 0.0; })) {
      return ret;
    }
    const double t = rec[rows[a]].time;
    auto reduce = [&](auto& active, typename std::vector<scalar>::const_iterator x,
                      std::vector<scalar>& y) -> void {
      active.set_state_and_boundary(x, t);
      const std::vector<scalar> v = node_outputs(active);
      util::check_length(v.size(), y.size());
      std::copy(v.begin(), v.end(), y.begin());
    };
    odelia::ode::state_and_parameter_adjoints(
        live, state, odelia::ode::adjoint_batch::one(part), reduce, ret,
        trait_adjoint);
    return ret;
  };

  refusal why;
  size_t segments = 0;
  std::vector<std::vector<double>> at_first_state;
  try {
    odelia::ode::adjoint_batch lambda = share(rows.size() - 1);
    why = recorded_refusal(live);
    for (size_t a = rows.size(); a-- > 0 && !why.happened();) {
      const size_t below = a > 0 ? rows[a - 1] : 0;
      if (rows[a] > below) {
        try {
          segments += solver.sweep_adjoint(lambda, trait_adjoint, below, rows[a]);
        } catch (const odelia::util::AdjointOverflowError& e) {
          why = refusal{std::string("stand gradient: ") + e.what(), -1};
          break;
        }
        why = recorded_refusal(live);
      }
      if (a > 0 && !why.happened()) {
        const odelia::ode::adjoint_batch taken = share(a - 1);
        util::check_length(taken.width(), lambda.width());
        for (size_t i = 0; i < lambda.width(); ++i) {
          lambda[0][i] += taken[0][i];
        }
        why = recorded_refusal(live);
      }
    }
    if (!why.happened()) {
      at_first_state = lambda.to_vectors();
    }
  } catch (...) {
    odelia::ode::be_at_step(live, rec, rec.size() - 1);
    throw;
  }
  // Leave the double system where the run left it, as every walk does.
  odelia::ode::be_at_step(live, rec, rec.size() - 1);

  census_gradient ret;
  if (why.happened()) {
    ret.gradient.push_back(
        std::vector<double>(width, std::numeric_limits<double>::quiet_NaN()));
    ret.why.push_back(why);
  } else {
    ret.gradient.emplace_back(trait_adjoint[0].begin(), trait_adjoint[0].end());
    ret.why.emplace_back();
    ret.segments = segments;
    ret.at_first_state = std::move(at_first_state);
  }
  return ret;
}

template <typename T, typename E>
typename DeterministicPatchRunner<T, E>::node_table
DeterministicPatchRunner<T, E>::node_census_at(const std::vector<double>& times) {
  require_birth_date_coordinate("node_census");
  node_table ret;
  auto read = [&](const patch_type& p, double t) {
    for (size_t i = 0; i < p.size(); ++i) {
      for (double a : p.at_species(i).node_census_abscissae()) {
        ret.time.push_back(t);
        ret.species.push_back(static_cast<int>(i + 1));
        ret.abscissa.push_back(a);
      }
    }
    for (const auto& v : node_outputs(p)) {
      ret.values.push_back(odelia::util::to_passive(v));
    }
  };
  if (times.empty()) {
    read(patch, time());
    return ret;
  }
  const recording rec = store_recording();
  const std::vector<size_t> rows = census_rows_at(rec, times, "node_census");
  patch_type& live = solver.get_system_ref();
  try {
    for (size_t k : rows) {
      odelia::ode::be_at_step(live, rec, k);
      read(live, rec[k].time);
    }
  } catch (...) {
    odelia::ode::be_at_step(live, rec, rec.size() - 1);
    throw;
  }
  odelia::ode::be_at_step(live, rec, rec.size() - 1);
  return ret;
}

template <typename T, typename E>
size_t DeterministicPatchRunner<T, E>::arrival_row(recording rec, double time,
                                                   const char* entry) const {
  for (size_t k = 0; k < rec.size(); ++k) {
    if (!rec[k].insertion && util::identical(rec[k].time, time)) {
      return k;
    }
  }
  if (rec.empty() || time > rec.back().time || time < rec.front().time) {
    util::stop(std::string(entry) + ": t = " + util::format_double(time) +
               " is outside the run, which covers " +
               (rec.empty() ? std::string("nothing")
                            : util::format_double(rec.front().time) + " to " +
                                  util::format_double(rec.back().time)));
  }
  util::stop(std::string(entry) + ": the run took no step to t = " +
             util::format_double(time) + ", so it holds no state there. Add "
             "census(" + util::format_double(time) + ") to the run's events "
             "so that it lands there, and run it again.");
  return 0; // not reached
}

template <typename T, typename E>
std::vector<size_t>
DeterministicPatchRunner<T, E>::census_rows_at(recording rec,
                                               const std::vector<double>& times,
                                               const char* entry) const {
  if (times.empty()) {
    return {rec.size() - 1};
  }
  std::vector<size_t> ret;
  for (size_t a = 0; a < times.size(); ++a) {
    if (a > 0 && !(times[a] > times[a - 1])) {
      util::stop(std::string(entry) + ": the census times must increase "
                 "strictly");
    }
    ret.push_back(arrival_row(rec, times[a], entry));
  }
  return ret;
}

// The reference the trajectory sweep is checked against. It is a tangent of the
// same forward source: exact, with no step size of its own and no truncation,
// and it traverses both reductions and the introduction boundary while none of
// the transposes under test are on its path.
//
// The recorded step sizes are taken rather than the times, and rather than a
// controller of its own. A tangent run left to choose its own steps
// differentiates the controller, which the model does not contain -- and a size
// differenced back out of two recorded times is not the size that was taken,
// since fl(fl(t + h) - t) != h.
template <typename T, typename E>
std::vector<double>
DeterministicPatchRunner<T, E>::census_trait_tangent(const std::vector<double>& direction,
                                std::vector<double>& value) {
  require_birth_date_coordinate("census_trait_tangent");
  require_differentiable_rates("census_trait_tangent");

  const recording rec = store_recording();
  patch_type& live = solver.get_system_ref();
  odelia::ode::be_at_step(live, rec, 0);
  auto active = live.template rebind<tangent>();

  // Directions set before the state is: the quantities a state determines read
  // the parameters, and would otherwise be derived at the values without them.
  size_t at = 0;
  for (tangent* p : active.ad_parameters()) {
    if (at >= direction.size()) {
      util::stop("census_trait_tangent: one weight per trait, species-major");
    }
    set_direction(*p, direction[at++]);
  }
  util::check_length(direction.size(), at);
  std::vector<tangent> x0(rec[0].state.size());
  for (size_t i = 0; i < x0.size(); ++i) {
    x0[i] = rec[0].state[i];
  }
  active.set_ode_state(x0.begin(), rec[0].time);

  odelia::ode::Solver<decltype(active)> forward(active, make_ode_control(control));
  forward.set_collect(false);
  forward.set_state_from_system();

  // From row 0: the state filled above is that row's, at its own width, and any
  // introduction the run made is a row of its own above it.
  forward.advance_schedule(odelia::ode::schedule_from(
      rec, 0, {forward.time(), std::numeric_limits<double>::quiet_NaN()}));

  // Leave the double system where the run left it, so this call is repeatable
  // beside the sweep that shares its trajectory.
  odelia::ode::be_at_step(solver.get_system_ref(), rec, rec.size() - 1);

  const auto& reached = forward.get_system_ref();
  const std::vector<stand_metric> metrics = stand_metrics();
  std::vector<double> ret;
  ret.reserve(metrics.size());
  value.clear();
  value.reserve(metrics.size());
  // Reduced ONCE per metric, and its value read off the same tangent as its
  // derivative. Two reductions would be two evaluations of one function, which is
  // the shape this whole check exists to catch elsewhere.
  for (const stand_metric& metric : metrics) {
    const tangent reached_metric = metric_value(reached, metric);
    ret.push_back(derivative_along(reached_metric));
    value.push_back(odelia::util::to_passive(reached_metric));
  }
  return ret;
}


// The forward route. Each pass is census_trait_tangent at several directions at
// once, every direction a coordinate one, so a lane is one column; the value
// is computed once per pass for all of them. More columns than lanes take
// further passes, and as the lanes do not mix, the answer does not depend on
// how the columns are split between passes.
template <typename T, typename E>
census_gradient
DeterministicPatchRunner<T, E>::census_trait_gradient_forward(
    const std::vector<size_t>& columns,
    const std::vector<std::string>& which_metrics) {
  static_assert(walks_forward,
                "the forward route walks a model whose strategy keeps no inner "
                "solve's choices");
  const char* entry = "census_trait_gradient_forward";
  // The sweep's requirements, in the sweep's order, so either route refuses
  // the same runs with the same words.
  require_birth_date_coordinate(entry);
  require_differentiable_rates(entry);
  const std::vector<size_t> rows = metric_rows(which_metrics, entry);
  require_transposable_events(entry);
  const std::vector<stand_metric> metrics = stand_metrics();
  auto read = [&](const auto& reached) {
    std::vector<typename std::decay_t<decltype(reached)>::value_type> v;
    v.reserve(rows.size());
    for (size_t m : rows) {
      v.push_back(metric_value(reached, metrics[m]));
    }
    return v;
  };
  return forward_columns(entry, columns, rows.size(), {}, read);
}

template <typename T, typename E>
census_gradient DeterministicPatchRunner<T, E>::node_trait_gradient_forward(
    const std::vector<size_t>& columns, const std::vector<double>& times) {
  static_assert(walks_forward,
                "the forward route walks a model whose strategy keeps no inner "
                "solve's choices");
  const char* entry = "node_trait_gradient_forward";
  require_birth_date_coordinate(entry);
  require_differentiable_rates(entry);
  require_transposable_events(entry);
  auto read = [](const auto& reached) { return node_outputs(reached); };
  const size_t n_out = node_census_at(times).values.size();
  return forward_columns(entry, columns, n_out, times, read);
}

template <typename T, typename E>
template <class Read>
census_gradient DeterministicPatchRunner<T, E>::forward_columns(
    const char* entry, const std::vector<size_t>& columns, size_t n_out,
    const std::vector<double>& times, Read read) {
  const recording rec = store_recording();
  const std::vector<size_t> stops = census_rows_at(rec, times, entry);

  patch_type& live = solver.get_system_ref();
  const size_t width = live.trait_adjoint_size();
  for (size_t c : columns) {
    if (c >= width) {
      util::stop(std::string(entry) + ": column " + util::to_string(c + 1) +
                 " is past the " + util::to_string(width) + " trait columns");
    }
  }

  clear_recorded_refusal(live);
  std::vector<std::vector<double>> out(n_out,
                                       std::vector<double>(columns.size(), 0.0));
  refusal why;
  try {
    for (size_t first = 0; first < columns.size(); first += forward_lanes_max) {
      const size_t n = std::min(forward_lanes_max, columns.size() - first);
      // The lane counts compiled are powers of two, and a pass carries the
      // smallest that holds its columns.
      if (n == 1) {
        forward_pass<1>(rec, columns, first, stops, read, out);
      } else if (n == 2) {
        forward_pass<2>(rec, columns, first, stops, read, out);
      } else if (n <= 4) {
        forward_pass<4>(rec, columns, first, stops, read, out);
      } else {
        forward_pass<forward_lanes_max>(rec, columns, first, stops, read, out);
      }
      // Polled after every pass, which is where a walk raises one; a pass
      // after a refusal would only be thrown away.
      why = recorded_refusal(live);
      if (why.happened()) {
        break;
      }
    }
  } catch (...) {
    odelia::ode::be_at_step(live, rec, rec.size() - 1);
    throw;
  }
  // Leave the double system where the run left it, so this call is repeatable
  // beside the sweep that shares its trajectory.
  odelia::ode::be_at_step(live, rec, rec.size() - 1);

  if (!why.happened()) {
    for (const std::vector<double>& row : out) {
      if (!std::all_of(row.begin(), row.end(),
                       [](double x) { return std::isfinite(x); })) {
        why = refusal{"stand gradient: the forward tangent left the range a "
                      "double holds", -1};
        break;
      }
    }
  }

  census_gradient ret;
  ret.gradient.reserve(n_out);
  ret.why.reserve(n_out);
  for (size_t m = 0; m < n_out; ++m) {
    if (why.happened()) {
      ret.gradient.push_back(std::vector<double>(
          columns.size(), std::numeric_limits<double>::quiet_NaN()));
      ret.why.push_back(why);
    } else {
      ret.gradient.push_back(std::move(out[m]));
      ret.why.emplace_back();
    }
  }
  return ret;
}

// Stepped at the recorded sizes, for the reason census_trait_tangent gives.
template <typename T, typename E>
template <std::size_t W, class Read>
void DeterministicPatchRunner<T, E>::forward_pass(
    recording rec, const std::vector<size_t>& columns, size_t first,
    const std::vector<size_t>& stops, Read& read,
    std::vector<std::vector<double>>& out) {
  using lanes = odelia::ode::tangent_lanes<W>;
  const size_t n = std::min(W, columns.size() - first);
  patch_type& live = solver.get_system_ref();
  odelia::ode::be_at_step(live, rec, 0);
  auto active = live.template rebind<lanes>();

  // Directions set before the state is: the quantities a state determines read
  // the parameters, and would otherwise be derived at the values without them.
  const std::vector<lanes*> pars = active.ad_parameters();
  util::check_length(pars.size(), live.trait_adjoint_size());
  for (size_t k = 0; k < n; ++k) {
    set_direction(*pars[columns[first + k]], k, 1.0);
  }
  std::vector<lanes> x0(rec[0].state.size());
  for (size_t i = 0; i < x0.size(); ++i) {
    x0[i] = rec[0].state[i];
  }
  active.set_ode_state(x0.begin(), rec[0].time);

  odelia::ode::Solver<decltype(active)> forward(active, make_ode_control(control));
  forward.set_collect(false);
  forward.set_state_from_system();
  const std::vector<odelia::ode::schedule_row> whole = odelia::ode::schedule_from(
      rec, 0, {forward.time(), std::numeric_limits<double>::quiet_NaN()});

  // The walk in legs, one to each stop: a leg starts on the row the last one
  // reached, as a head of no step, and takes the recorded rows after it. A
  // walk to the last row alone is one leg over the whole recording.
  size_t at = 0;
  size_t m = 0;
  for (size_t stop : stops) {
    if (stop > at) {
      std::vector<odelia::ode::schedule_row> leg;
      leg.reserve(stop - at + 1);
      if (at == 0) {
        leg.push_back(whole[0]);
      } else {
        leg.push_back({rec[at].time, std::numeric_limits<double>::quiet_NaN()});
      }
      leg.insert(leg.end(), whole.begin() + at + 1, whole.begin() + stop + 1);
      forward.advance_schedule(leg);
      at = stop;
    }
    const std::vector<lanes> v = read(forward.get_system_ref());
    if (m + v.size() > out.size()) {
      util::stop("forward_pass: more outputs than the walk was sized for");
    }
    for (size_t i = 0; i < v.size(); ++i, ++m) {
      for (size_t k = 0; k < n; ++k) {
        out[m][first + k] = derivative_along(v[i], k);
      }
    }
  }
  util::check_length(m, out.size());
}


template <typename T, typename E>
template <class Scalar, class Fill>
std::vector<Scalar> DeterministicPatchRunner<T, E>::pinned_run_from(size_t from_segment,
                                                    Fill fill) {
  const recording rec = store_recording();
  patch_type& live = solver.get_system_ref();

  std::vector<double> base;
  size_t start = 0;
  const double t0 = odelia::ode::state_at_segment(live, rec,
                                                  from_segment, base, start);

  auto active = live.template rebind<Scalar>();
  std::vector<Scalar> x0(base.size());
  fill(x0, base);
  active.set_ode_state(x0.begin(), t0);

  odelia::ode::Solver<decltype(active)> forward(active, make_ode_control(control));
  forward.set_collect(false);
  forward.set_state_from_system();

  // `start` is the row the System was put on, so the schedule is what follows it
  // whether that row is the beginning of the recording or an introduction already
  // applied.
  forward.advance_schedule(odelia::ode::schedule_from(
      rec, start, {forward.time(), std::numeric_limits<double>::quiet_NaN()}));

  // Leave the double system where the run left it, so this call is repeatable
  // beside the sweep that shares its trajectory.
  odelia::ode::be_at_step(live, rec, rec.size() - 1);

  const auto& reached = forward.get_system_ref();
  const std::vector<stand_metric> metrics = stand_metrics();
  std::vector<Scalar> out;
  out.reserve(metrics.size());
  for (const stand_metric& metric : metrics) {
    out.push_back(metric_value(reached, metric));
  }
  return out;
}

template <typename T, typename E>
std::vector<double>
DeterministicPatchRunner<T, E>::census_initial_state_tangent(const std::vector<double>& direction,
                                        std::vector<double>& value,
                                        size_t segment) {
  require_birth_date_coordinate("census_initial_state_tangent");
  require_differentiable_rates("census_initial_state_tangent");

  const std::vector<tangent> reached =
    pinned_run_from<tangent>(segment,
      [&](std::vector<tangent>& x0,
          const std::vector<double>& base) -> void {
        util::check_length(direction.size(), base.size());
        for (size_t i = 0; i < x0.size(); ++i) {
          x0[i] = base[i];
          set_direction(x0[i], direction[i]);
        }
      });

  std::vector<double> ret;
  ret.reserve(reached.size());
  value.clear();
  value.reserve(reached.size());
  for (const tangent& metric : reached) {
    ret.push_back(derivative_along(metric));
    value.push_back(odelia::util::to_passive(metric));
  }
  return ret;
}

template <typename T, typename E>
std::vector<double>
DeterministicPatchRunner<T, E>::census_initial_state_pinned(const std::vector<double>& state0,
                                       size_t segment) {
  require_birth_date_coordinate("census_initial_state_pinned");
  return pinned_run_from<double>(segment,
    [&](std::vector<double>& x0, const std::vector<double>& base) -> void {
      util::check_length(state0.size(), base.size());
      x0 = state0;
    });
}


} // namespace plant

#endif
