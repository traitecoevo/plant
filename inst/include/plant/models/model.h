// -*-c++-*-
#ifndef PLANT_PLANT_MODEL_H_
#define PLANT_PLANT_MODEL_H_

#include <algorithm>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#include <plant/control.h>
#include <plant/community/internals.h>
#include <plant/util.h>
#include <odelia/root_find.hpp>
#include <RcppCommon.h> // NA_REAL
#include <plant/models/extrinsic_drivers.h>
#include <plant/models/pars_table.h>


namespace plant {

// HEIGHT_INDEX, MORTALITY_INDEX and FECUNDITY_INDEX are a claim about the first
// three state slots of EVERY model, made by around fifty readers across this
// package -- the node, the individual, the stochastic node, and the models
// themselves. Nothing checked it. A model that names those three in another
// order has every one of those readers reach its neighbour's slot, and the
// numbers that come back are finite and plausible: a height that is really a
// mortality is a small positive number.
//
// Called from every model's refresh_indices(), which is where the map that would
// falsify it is built, so it costs one pass per strategy and nothing per
// evaluation.
inline void check_state_layout(const std::map<std::string, int>& state_index,
                               size_t claimed_size, const char* model) {
  // state_size() is a literal on every model and the map is built from
  // state_names(), so the two can disagree. They disagree silently: Internals is
  // sized by the literal, and a name the list has past that length resolves to
  // an index no vector holds.
  if (state_index.size() != claimed_size) {
    util::stop(std::string(model) + " names " +
               util::to_string(static_cast<int>(state_index.size())) +
               " states against the " +
               util::to_string(static_cast<int>(claimed_size)) +
               " its state_size() claims");
  }
  const std::pair<const char*, int> claimed[] = {{"height", HEIGHT_INDEX},
                                                 {"mortality", MORTALITY_INDEX},
                                                 {"fecundity", FECUNDITY_INDEX}};
  for (const std::pair<const char*, int>& c : claimed) {
    const std::map<std::string, int>::const_iterator at =
        state_index.find(c.first);
    if (at == state_index.end()) {
      util::stop(std::string(model) + " names no `" + c.first +
                 "` state, which every generic reader of its state addresses by "
                 "position " + util::to_string(c.second));
    }
    if (at->second != c.second) {
      util::stop(std::string(model) + " names `" + c.first + "` state " +
                 util::to_string(at->second) + ", against the " +
                 util::to_string(c.second) +
                 " every generic reader of it assumes");
    }
  }
}

// Whether a cohort's cumulative mortality hazard still moves: it is finite, and
// below the establishment_failure_hazard an unestablished recruit is held at.
// Every mortality_dt returns a zero rate when this is false. The pair of tests
// must not be reduced to one: on finiteness alone the held recruit's finite
// hazard passes, its rate returns, and the run is no longer bit-identical to
// the one an infinite hazard gave, in the state, the rate and so the step the
// controller chooses; on the ceiling alone a hazard that arrives
// non-finite by any other route would not be held.
template <class S>
inline bool mortality_hazard_live(const S& cumulative_mortality) {
  return util::is_finite(cumulative_mortality) &&
         cumulative_mortality < establishment_failure_hazard;
}

template <typename E> 
class Model {
public:
  typedef E             environment_type;
  typedef std::shared_ptr<Model> ptr;

  // update this when the length of state_names changes
  static size_t state_size ();
  // update this when the length of aux_names changes
  size_t aux_size ();

  static std::vector<std::string> state_names();

  // Which of state_names() the model keeps non-negative. The solver rejects a
  // step that lands outside, so the bound holds on the state itself rather than
  // on each reader of it. A strategy with no such state declares none and the
  // check compiles to nothing.
  static std::vector<std::string> non_negative_states() { return {}; }

  // Which density coordinate this model needs when Control leaves the choice on
  // "auto". The height coordinate's compression term is only valid where growth
  // is a function of size alone, so a model that carries state feeding back into
  // growth must say so here. Size-only models leave this false and keep the
  // height coordinate they were calibrated in.
  static constexpr bool density_in_birth_date_default = false;

  std::vector<std::string> aux_names();

  // the index of variables in the internals extra vector
  std::map<std::string, int> state_index; 
  std::map<std::string, int> aux_index;

  // birth rate spline control points for each species
  // default is constant birth_rate of 1.0
  std::vector<double> birth_rate_x;
  std::vector<double> birth_rate_y = {1.0};
  // whether the spline for each species should be constant fn or not (extrapolation on/off)
  bool is_variable_birth_rate = false;

  // The birth rate appended to a running patch, which
  // DeterministicPatchRunner::extend() writes and nothing else does: over
  // (birth_rate_appended_from, birth_rate_appended_to[0]] it is
  // birth_rate_appended[0], over (to[k - 1], to[k]] it is birth_rate_appended[k],
  // and after the last end it stays at the last value. Piecewise constant and
  // left-continuous, so a segment set at its start time changes the rate only
  // after that time, which a patch standing there has not read; and a cohort
  // introduced at an end carries the rate of the segment it closes. At and
  // before `from` the rate is the one birth_rate_x and birth_rate_y describe.
  // Empty for every strategy built from parameters, and not among the fields R
  // sees: it is the state of one runner, not a parameter.
  double birth_rate_appended_from = 0.0;
  std::vector<double> birth_rate_appended_to;
  std::vector<double> birth_rate_appended;
  bool in_appended_birth_rate(double t) const {
    return !birth_rate_appended_to.empty() && t > birth_rate_appended_from;
  }
  // The appended rate at `t`, for a `t` past birth_rate_appended_from.
  double appended_birth_rate_at(double t) const {
    return birth_rate_appended[util::segment_at(birth_rate_appended_to, t)];
  }

  // The birth rate at `t`, as the patch reads it for the inflow condition and
  // the offspring integral. A model that offers the birth rate as a gradient
  // column answers at its own scalar instead (FF16); this one is a double.
  double birth_rate_at(double t) const {
    if (in_appended_birth_rate(t)) [[unlikely]] {
      return appended_birth_rate_at(t);
    }
    return extrinsic_drivers.evaluate("birth_rate", t);
  }
  // Seats the birth rate as the "birth_rate" driver: a monotone spline through
  // (birth_rate_x, birth_rate_y) when it varies, its first value when it does
  // not. Every model's prepare_strategy() calls this.
  void set_birth_rate_driver() {
    if (is_variable_birth_rate) {
      extrinsic_drivers.set_variable("birth_rate", birth_rate_x, birth_rate_y,
                                     odelia::drivers::Slopes::monotone);
    } else {
      extrinsic_drivers.set_constant("birth_rate", birth_rate_y[0]);
    }
  }

  bool collect_all_auxiliary;

  void refresh_indices();

  void compute_rates(const environment_type& environment, Internals<double>& vars);

  void update_dependent_aux(const int index, Internals<double>& vars);

  // Initialise strategy-specific initial ODE states for a newly introduced individual,
  // given its birth environment (called once from Node::compute_initial_conditions
  // before the first compute_rates). Default no-op; strategies that carry an
  // acclimating/tracked state (e.g. TF24f, #525) override this to initialise it at
  // its optimum so there is no birth transient. Resolved on the concrete strategy
  // type by Individual<T,E>, so overriding it here is not required to be virtual.
  void set_initial_states(const environment_type& environment, Internals<double>& vars) {
    (void)environment;
    (void)vars;
  }

  double net_mass_production_dt(const environment_type& environment,
                                double size, double competition_effect_);

  double establishment_probability(const environment_type& environment);

  double fecundity_dt(double net_mass_production_dt,
                      double fraction_allocation_reproduction) const;

  double mortality_dt(double productivity_area, double cumulative_mortality) const;

  double size_0;

  // Every Model needs a set of Control objects -- these govern
  // things to do with how numerical calculations are performed,
  // rather than the biological control that this class has.
  Control control;

  std::string name;

  ExtrinsicDrivers extrinsic_drivers;
};


}

#endif
