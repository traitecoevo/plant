// -*-c++-*-
#ifndef PLANT_PLANT_EVENTS_H_
#define PLANT_PLANT_EVENTS_H_

#include <plant/solvers/schedule.h>
#include <plant/util.h>

#include <algorithm>
#include <string>
#include <vector>

namespace plant {

// Name <-> tag for the R-facing event types (issue #628). The strings are the
// stable interface: they appear in `events()` output and in saved runs, so
// treat them as an API and add to them rather than renaming them.
EventType event_type_from_string(const std::string& name);
std::string event_type_to_string(EventType type);

EventTarget event_target_from_string(const std::string& name);
std::string event_target_to_string(EventTarget target);

// How many parameters a type expects, so a malformed event is rejected where
// the user can still see which one it was rather than deep inside a run.
size_t event_type_n_params(EventType type);

// The target a type acts on when none is named, and whether it will accept
// being narrowed to a single species. Harvest and climate extremes will (act on
// one species, or on the whole patch); a resource pulse will not, because a
// resource pool belongs to the environment rather than to any one species.
EventTarget event_type_default_target(EventType type);
bool event_type_accepts_species(EventType type);
// Whether a type will act on this target at all, and the list it will take.
bool event_type_allows_target(EventType type, EventTarget target);
std::string event_type_target_list(EventType type);


// The R-facing description of a run's discrete events.
//
// Parallel vectors rather than a vector of structs, because this crosses the R
// boundary as an RcppR6 `list:` class: plain data exposed once, rather than one
// binding per (strategy, environment) pair, which is what a queue of
// polymorphic actions over the templated Patch would have cost.
//
// This is a wire format only -- the schedule is the single source of truth
// during a run. Events goes in when the deterministic runner is built and comes
// back out of the
// schedule afterwards, so a schedule refined mid-run round-trips.
class Events {
public:
  Events() {}

  size_t size() const { return time.size(); }
  // Checked on every crossing from R (RcppR6 validator), so keep it cheap.
  void validate();

  std::vector<double> time;
  std::vector<std::string> type;
  // What each event acts on: "patch", "environment" or "species".
  std::vector<std::string> target;
  // 1-based, matching R. Which species, or which resource, depending on the
  // target; unread when the target is the whole patch.
  std::vector<size_t> target_index;
  // Per-type payload; see event_type_n_params().
  std::vector<std::vector<double> > params;
};

// What a run's events actually did, as opposed to what was asked of them
// (issue #628).
//
// The two are routinely different and the difference is the interesting part:
// a resource pulse is capped at what the pool can hold, so the amount that
// lands is often less than the amount requested, and harvesting a size class
// removes whatever was in that class rather than a fixed number.
// Without this the shortfall is only inferable from an accumulator, which is
// no way to answer "what did this run do".
class EventLog {
public:
  EventLog() {}
  size_t size() const { return time.size(); }
  void validate() {}

  std::vector<double> time;
  std::vector<std::string> type;
  std::vector<std::string> target;
  std::vector<size_t> target_index;
  // What the event asked for: the event's own params, verbatim.
  std::vector<std::vector<double> > requested;
  // What it achieved. Per-type, and documented by the action that fills it:
  // a pulse reports {accepted, shed}; harvest and climate extremes report
  // {fraction_applied, nodes_affected, density_removed}.
  //
  // `nodes_affected` counts numerical cohorts touched, not individuals -- it is
  // bookkeeping about the discretisation. `density_removed` is the quantity
  // actually taken out, summed over those cohorts, and is the number to read
  // when asking what the intervention did. It is a sum of the cohorts' point
  // densities, each per unit of the size (or birth-date) coordinate, not a
  // number of individuals per area.
  //
  // In the stochastic solver a node is an individual: `nodes_affected` counts
  // those drawn for, and `density_removed` is those removed per unit area. The
  // two solvers' third entries are in different units, so across them only
  // `fraction_applied` compares.
  std::vector<std::vector<double> > applied;
};

// One applied event, as the action reports it back to the runner.
class EventRecord {
public:
  double time = 0.0;
  EventType type = EventType::NodeIntroduction;
  EventTarget target = EventTarget::Patch;
  size_t target_index = 0;
  std::vector<double> requested;
  std::vector<double> applied;
};

EventLog event_log_from_records(const std::vector<EventRecord>& records);

// The deterministic solver's own limit on a harvest: it scales each cohort's
// density, so it must leave a positive fraction of it. Refused before a run.
void require_partial_harvests(const std::vector<ScheduleEvent>& events);

// A removal (a harvest or a climate extreme) kills part of a cohort standing at
// its instant and spares one born just after, so a cohort's lifetime output
// jumps at that birth date. The trapezium over birth dates would spread the
// jump over the whole interval reaching back to the cohort before, and score
// the seed that arrived there, most of it removed, as if it had arrived after.
// So each species whose introductions span a removal is introduced at it and
// removal_edge before it, and the jump falls within an interval that narrow.
// A year divided by a million is far below any interval a schedule's
// refinement makes and far above the rounding of a patch age.
//
// A removal of almost everything also starts the stand again: the first
// cohorts after it grow up in the open and shade out those born a little
// later, as the first cohorts of a new patch do. So after the removal the
// species is introduced as the default schedule introduces it from a patch's
// birth, finely at first, for as long as that is finer than its own schedule
// there.
constexpr double removal_edge = 1e-6;
bool event_type_removes(EventType type);
// `times` (one vector per species, sorted) with those introductions added. A
// time already within the edge is kept and not doubled, so applying it to its
// own result changes nothing.
std::vector<std::vector<double>>
introductions_at_removals(std::vector<std::vector<double>> times,
                          const std::vector<ScheduleEvent>& events);
// The same, applied to a schedule's own introductions for its own removals;
// a schedule that needs none is left untouched.
void introduce_at_removals(Schedule& schedule);
// The times of `events`' removals, sorted.
std::vector<double> removal_times(const std::vector<ScheduleEvent>& events);
// Whether a schedule's interval from `before` to `node` is the edge of a
// removal at `node` (one of `removals`, sorted), which the jump falls within
// and refining cannot narrow.
bool is_removal_edge(double before, double node,
                     const std::vector<double>& removals);

// Reject events scheduled past the end of the run. Separate from validate()
// because Events crosses the R boundary without knowing the run's length.
void validate_event_horizon(const Events& events, double max_time);

// Events -> queue entries. Validates species indices against the number of
// species, which Events itself cannot know.
std::vector<ScheduleEvent> to_schedule_events(const Events& events,
                                                  size_t n_species);

// Queue entries -> Events, for reading a (possibly refined) schedule back out.
Events events_from_schedule_events(const std::vector<ScheduleEvent>& events);

// As make_schedule(p) in schedule.h, but with the schedule taken from an
// explicit event list rather than from p.node_schedule_times. An empty list
// means "no events supplied", and falls back to the parameters -- which is what
// keeps every existing caller on exactly the path it was on before events
// existed (#522). A list that names no introduction takes p's beside its
// actions, so a harvest list means the same here as in the stochastic solver,
// whose events cannot name introductions; one that names any replaces p's.
template <typename Parameters>
Schedule make_schedule(const Parameters& p, const Events& events) {
  if (events.size() == 0) {
    return make_schedule(p);
  }
  validate_event_horizon(events, p.max_patch_lifetime);
  Schedule ret(p.size());
  ret.r_set_max_time(p.max_patch_lifetime);
  ret.set_start_time(p.initial_time);
  std::vector<ScheduleEvent> evs = to_schedule_events(events, p.size());
  // A census at the end asks for a stop the run makes anyway, and as an entry
  // of its own it would end the recording on an insertion, which no sweep can
  // start from. So it is dropped.
  evs.erase(std::remove_if(evs.begin(), evs.end(),
                           [&](const ScheduleEvent& e) {
                             return e.type == EventType::Census &&
                                    !(e.time_introduction() < p.max_patch_lifetime);
                           }),
            evs.end());
  ret.set_all_events(evs);
  if (std::none_of(evs.begin(), evs.end(), [](const ScheduleEvent& e) {
        return e.is_node_introduction();
      })) {
    ret.set_times(p.node_schedule_times);
  }
  // A GRID the caller chose, which is the same type a run's own schedule is:
  // an empty size list means every time is stepped TO rather than stepped BY.
  ret.r_set_ode_steps(p.ode_times, {}, {}, {});
  return ret;
}

}

#endif
