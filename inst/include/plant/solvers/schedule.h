// -*-c++-*-
#ifndef PLANT_PLANT_SCHEDULE_H_
#define PLANT_PLANT_SCHEDULE_H_

#include <RcppCommon.h> // SEXP
#include <plant/util.h>
#include <odelia/ode_interface.hpp>

// The "times" methods (set_times, times) refer to the *introduction*
// times.  As such, this really needs that at least one species has an
// introduction time of zero.  This is only enforced in that the model
// will just refuse to run if started with the incorrect time.

namespace plant {

class Events;

// What an event *does* when the solver reaches its time (issue #628).
//
// Every event in the schedule used to be a node introduction; the tag is what
// lets resource pulses, harvests and the rest share one queue, so that
// DeterministicPatchRunner::run_next's stop/apply/resume loop serves all of them.
//
// These names are deliberately taxa- and model-agnostic. This layer is shared
// by every strategy and environment, and nothing about it is specific to
// plants, to water, or to temperature: a resource pulse is water in TF24 and
// could be anything countable in a size-structured animal model, and a climate
// extreme is heat in one model and could be cold, salinity or hypoxia in
// another. Model-specific vocabulary belongs in the model, where it is
// accurate -- TF24_Environment::add_water_pulse() is this same action under
// the name that reads correctly there.
//
// The enumerator order is also the order in which events sharing a time are
// applied, so do not reorder casually. A death check comes first: it settles
// the hazard accumulated over the interval ending at this instant, so the
// individuals it removes died before anything else scheduled here, and the
// rest act only on those still alive. Environment events come next (they set
// the external conditions), removals next, and node introduction last so that
// a newborn's initial conditions are computed against the post-event
// environment.
//
// DeathCheck is the stochastic runner's, which places one on every point of
// its death-check grid (Control::stochastic_death_interval). The deterministic
// solver carries mortality as a continuous hazard on density, so it has
// nothing to draw and refuses one.
//
// A census changes nothing. It is a stop: the run lands on its time, so the
// recording holds the state the stand reached there, which a node census at
// that age reads (DeterministicPatchRunner::arrival_row). It reads the state
// as the run arrived, before anything else scheduled at that instant, whatever
// its rank; it is last only so that adding it moved no other type's rank.
enum class EventType {
  DeathCheck = 0,
  ResourcePulse,
  ClimateExtreme,
  Harvest,
  NodeIntroduction,
  Census
};

// Whether an event of this type can change the vegetation, and so the light
// field every cohort's rates read: a pulse moves only the environment's
// resources, and a census nothing.
inline bool event_moves_vegetation(EventType type) {
  return type != EventType::ResourcePulse && type != EventType::Census;
}

// What an event acts on (issue #628). Separate from the type, because the same
// action can be aimed at different scopes: harvesting a whole patch and
// harvesting one species run the same code over a different set of nodes.
//
// Deliberately no per-cohort target. A cohort has no stable address across a
// run -- nodes are appended and never removed, and refine_schedule() changes
// how many there are -- so "cohort 7" in a schedule written before the run is
// not well defined. Selecting particular cohorts is expressed as a predicate on
// their state (a size range) in the action's parameters instead, which is both
// well defined and what the size-selective harvest use case actually asks for.
enum class EventTarget {
  Patch = 0,     // the whole patch: every species, every node
  Environment,   // the external state: resource pools and drivers
  Species        // one species, named by target_index
};

// Position of a type in the within-time application order. The enumerator
// value *is* the rank; the function exists so that call sites read as intent
// rather than as an incidental cast.
inline int event_type_rank(EventType type) {
  return static_cast<int>(type);
}

// This could be done via a list object, but I think this is OK for
// now.  The main reason for keeping this as a separate class is it
// only makes sense to have a nontrivial constructor, and that's not
// yet supported for RcppR6 lists.
class ScheduleEvent {
public:
  ScheduleEvent(double introduction, size_t target_index_,
                EventType type_ = EventType::NodeIntroduction,
                EventTarget target_ = EventTarget::Species,
                std::vector<double> params_ = std::vector<double>())
    : type(type_), target(target_), target_index(target_index_),
      params(params_) {
    times.push_back(introduction);
  }
  size_t species_index_raw() const {
    return target_index;
  }
  double time_introduction() const {
    return times.front();
  }
  double time_end() const {
    return times.back();
  }
  bool is_node_introduction() const {
    return type == EventType::NodeIntroduction;
  }

  EventType type;
  EventTarget target;
  // Which one, within the target: the species for a species-targeted event,
  // the resource for an environment-targeted one. Zero and unused when the
  // target is the whole patch.
  size_t target_index;
  // Per-type payload: a pulse depth, a harvested fraction, and so on. Kept as
  // a bare vector so the queue stays plain data and crosses the R boundary
  // without a templated binding per (strategy, environment) pair.
  std::vector<double> params;
  std::vector<double> times;

// One instant, and everything that happens at it.
//
// The schedule is ascending by time with ONE row per distinct time, because a
// time naming three species is one introduction: the run introduces them
// together and computes the environment once for the set. Actions at the same
// instant are held sorted by event_type_rank and apply BEFORE the
// introductions, so a newborn's initial conditions are computed against the
// post-event environment -- an ordering made a property of this structure
// rather than re-established by the run loop at every stop.
//
// `times` keeps the [t_intro, ...extra ode times..., t_end] semantics events
// carried before; ode_steps is the recorded schedule a pinned run steps over, and
// schedule_within() serves it.
};

struct schedule_entry {
  double time;
  std::vector<ScheduleEvent> actions;
  std::vector<size_t> species;
  std::vector<double> times;
  double time_introduction() const { return times.front(); }
  double time_end() const { return times.back(); }
};

class Schedule {
public:
  typedef ScheduleEvent Event;
  Schedule(size_t n_species_);
  // Introductions, not species-times: a time naming three species is one.
  size_t size() const;
  size_t get_n_species() const;
  Schedule expand(size_t n_extra, std::vector<double> times);
  void clear_times(size_t species_index);
  void set_times(const std::vector<double>& times_, size_t species_index);
  void set_times(const std::vector<std::vector<double> >& times);
  std::vector<double> times(size_t species_index) const;
  // Puts the walk back at the first introduction. The schedule itself is not
  // consumed by a run, so this restores a position and nothing else.
  // Whole-queue access, in schedule order, for round-tripping through the
  // R-facing `Events` wire format (see events.h). set_all_events() replaces
  // every event, introductions included, so it is the one entry point that
  // does not go through the per-species times interface.
  std::vector<Event> get_events() const;
  void set_all_events(const std::vector<Event>& events_);
  // One action that is not an introduction, at its instant after the actions of
  // its rank already there.
  void add_action(const Event& e);
  // Every action of `type` replaced by `events`, which are all of that type and
  // ascending by time. An instant left with nothing on it goes. One pass over
  // the schedule, where add_action() searches it for each event, so a grid of
  // thousands of points costs what the schedule's length does.
  void replace_actions(EventType type, const std::vector<Event>& events_);
  // Every species introduced at each of `times`, ascending and all after the
  // last instant the walk has taken, joined to the schedule WITHOUT moving the
  // walk: what a running patch is extended by
  // (DeterministicPatchRunner::extend). A species already introduced at one of
  // the times is left as it is. The end of the run rises to the last time where
  // it is below it. Refused on a schedule holding a recording, whose last step
  // is the end of the run.
  void extend(const std::vector<double>& times);
  // Whether a run walking this schedule stops exactly at `t` from where the
  // walk is: at an instant not yet taken, or at the end of the run.
  bool stops_at(double t) const;
  void reset();

  // Where the walk is, where its interval ends, and moving past it. `next()`
  // stays valid across a pop, which only moves the position.
  const schedule_entry& next() const;
  double time_end() const;
  void pop();
  size_t remaining() const;

  // The schedule a pinned run of the interval `(start, end]` takes: the state it
  // starts from, then the recorded steps inside it, the one reaching `end`
  // included. Empty where the recording put no step in there, and empty on a
  // schedule holding no recording.
  std::vector<odelia::ode::schedule_row>
  schedule_within(double start, double end) const;

  double get_max_time() const;
  // The time the run this schedule drives starts at: zero for a run from
  // empty, the exported time for a resumed one. A recorded schedule's first
  // entry is the state the run started from, so it has to be this time, and a
  // pinned run of a resumed run starts there rather than at zero.
  void set_start_time(double t) { start_time = t; }
  std::vector<std::vector<double> > get_times() const;
  bool using_ode_steps() const { return !ode_steps.empty(); }

  // * R interface:
  void r_clear_times(util::index species_index);
  std::vector<double> r_times(util::index species_index) const;
  void r_set_times(std::vector<double> times_, util::index species_index);
  void r_set_max_time(double x);
  std::vector<double> r_ode_times() const;
  std::vector<double> r_ode_step_sizes() const;
  std::vector<std::vector<double> > r_ode_soil_input_slopes() const;
  std::vector<std::vector<double> > r_ode_soil_substep_ends() const;
  // One recording's parts, installed together so none is paired with another
  // run's. A grid passes no sizes and no soil records.
  void r_set_ode_steps(std::vector<double> times, std::vector<double> sizes,
                       std::vector<std::vector<double> > input_slopes,
                       std::vector<std::vector<double> > substep_ends);
  void r_clear_ode_steps();
  // A run's events added to what is here: introductions join their instants,
  // everything else its actions. Checked against the species and max_time.
  void r_add_events(const Events& events);
  // The steps a recorded run took. Its introductions' rows are left out, because
  // a run makes its introductions from this schedule.
  template <class Rows> void set_ode_steps(const Rows& rows) {
    ode_steps.clear();
    for (const odelia::ode::schedule_row& r : rows) {
      if (!r.insertion) {
        ode_steps.push_back({r.time, r.step_size, false, r.subsystem});
      }
    }
    reset();
  }
  // Where the walk is, as a list: the time, the species from one, and the time
  // its interval ends. Each species is one number, counted from one as R counts.
  SEXP r_next_introduction() const;
  SEXP r_all_times() const;
  void r_set_all_times(SEXP x);
  Schedule r_copy() const;

private:
  void insert(double time, size_t species_index);
  // `e` among `actions`, after those of its rank and below.
  static void insert_by_rank(std::vector<Event>& actions, const Event& e);
  std::vector<schedule_entry>::iterator entry_at(double time);

  size_t n_species;
  // Ascending by time, one entry per distinct time, species ascending within an
  // entry -- which is the order Patch::introduced_at rebuilds off the same times,
  // so the two agree.
  std::vector<schedule_entry> schedule;
  // How far the run has got. A position rather than a consumed copy of the
  // schedule, so what the run reads and what a caller set are one object.
  size_t at;
  double max_time;
  double start_time;
  // The recorded ODE steps a run on this schedule takes, when it holds any.
  // Holding them is what pins the run, so no flag says so separately.
  std::vector<odelia::ode::schedule_row> ode_steps;
};

// One field of each step's record of substepping the subsystem, beside its
// size; empty where the step did not substep it.
std::vector<std::vector<double> >
substep_field(const std::vector<odelia::ode::schedule_row>& steps,
              std::vector<double> odelia::ode::subsystem_substeps::*field);

std::vector<double> node_schedule_times_default(double max_time);

template <typename Parameters>
Schedule schedule_default(const Parameters& p) {
  const double max_time = p.max_patch_lifetime;
  Schedule schedule(0);
  schedule.r_set_max_time(max_time);
  std::vector<double> times = node_schedule_times_default(max_time);
  if (times.size() < 1) {
    util::stop("Did not generate any times, surprisingly");
  }
  return schedule.expand(p.size(), times);
}

// The overload that takes an event list is in events.h, which includes this
// header.
template <typename Parameters>
Schedule make_schedule(const Parameters& p) {
  Schedule ret(p.size());
  ret.r_set_max_time(p.max_patch_lifetime);
  ret.set_start_time(p.initial_time);
  ret.set_times(p.node_schedule_times);
  ret.r_set_ode_steps(p.ode_times, p.ode_step_sizes, p.ode_soil_input_slopes,
                      p.ode_soil_substep_ends);
  return ret;
}

}

#endif
