// -*-c++-*-
#ifndef PLANT_PLANT_SCHEDULE_UTILS_H_
#define PLANT_PLANT_SCHEDULE_UTILS_H_

#include <plant/solvers/schedule.h>
#include <plant/solvers/events.h>
#include <algorithm>

namespace plant {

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

// As above, but with the schedule taken from an explicit event list rather
// than from p.node_schedule_times. An empty list means "no events supplied",
// and falls back to the parameters -- which is what keeps every existing
// caller on exactly the path it was on before events existed (#522). A list
// that names no introduction takes p's beside its actions, so a harvest list
// means the same here as in the stochastic solver, whose events cannot name
// introductions; one that names any replaces p's.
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
