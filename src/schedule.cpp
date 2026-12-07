#include <plant/numerics/fp_contract.h>
#include <plant/solvers/schedule.h>
#include <plant/solvers/events.h>
#include <plant/parameters.h>
#include <plant/util.h>
#include <Rcpp.h>
#include <algorithm> // all_of, find, lower_bound, remove
#include <cmath> // log2, exp2
#include <limits> // std::numeric_limits

namespace plant {

Schedule::Schedule(size_t n_species_)
  : n_species(n_species_),
    at(0),
    max_time(std::numeric_limits<double>::infinity()),
    start_time(0.0) {
}

size_t Schedule::size() const {
  return schedule.size();
}

size_t Schedule::get_n_species() const {
  return n_species;
}

Schedule Schedule::expand(size_t n_extra,
                          std::vector<double> times) {
  Schedule ret = *this;
  ret.n_species += n_extra;
  for (size_t i = n_species; i < ret.n_species; ++i) {
    ret.set_times(times, i);
  }
  return ret;
}

void Schedule::clear_times(size_t species_index) {
  std::vector<schedule_entry>::iterator it = schedule.begin();
  while (it != schedule.end()) {
    std::vector<size_t>& species = it->species;
    species.erase(std::remove(species.begin(), species.end(), species_index),
                  species.end());
    // A time no species is introduced at is not a time -- unless something else
    // happens there. Every non-introduction event acts on the patch or the
    // environment, so clearing one species' schedule must not take them with it.
    it = (species.empty() && it->actions.empty()) ? schedule.erase(it) : it + 1;
  }
  reset();
}

double Schedule::get_max_time() const {
  return max_time;
}

std::vector<std::vector<double> > Schedule::get_times() const {
  std::vector<std::vector<double> > ret;
  for (size_t i = 0; i < n_species; ++i) {
    ret.push_back(times(i));
  }
  return ret;
}

void Schedule::set_times(const std::vector<double>& times_,
                         size_t species_index) {
  clear_times(species_index);
  for (std::vector<double>::const_iterator t = times_.begin();
       t != times_.end(); ++t) {
    insert(*t, species_index);
  }
  reset();
}

void Schedule::set_times(const std::vector<std::vector<double> >& times_) {
  util::check_length(times_.size(), n_species);
  for (size_t i = 0; i < n_species; ++i) {
    set_times(times_[i], i);
  }
}

std::vector<double> Schedule::times(size_t species_index) const {
  std::vector<double> ret;
  for (const schedule_entry& i : schedule) {
    if (std::find(i.species.begin(), i.species.end(), species_index) !=
        i.species.end()) {
      ret.push_back(i.time);
    }
  }
  return ret;
}

// The queue flattened back to the wire format: an instant's actions in their
// application order, then its introductions, one Event each.
std::vector<ScheduleEvent> Schedule::get_events() const {
  std::vector<Event> ret;
  for (const schedule_entry& e : schedule) {
    for (const Event& a : e.actions) {
      ret.push_back(a);
    }
    for (size_t sp : e.species) {
      ret.push_back(Event(e.time, sp));
    }
  }
  return ret;
}

// Insert one at a time rather than sorting a copy, so the caller's order is
// irrelevant and the grouping and tie-breaking rules live in one place.
// Introductions join their instant's species list; everything else joins its
// actions, held in event_type_rank order and stable within a rank -- two pulses
// at one instant are capped in sequence against the same pool, so the order they
// were given in is the order they must be applied in.
void Schedule::set_all_events(const std::vector<Event>& events_) {
  schedule.clear();
  for (std::vector<Event>::const_iterator e = events_.begin();
       e != events_.end(); ++e) {
    if (e->is_node_introduction()) {
      insert(e->time_introduction(), e->target_index);
    } else {
      add_action(*e);
    }
  }
  reset();
}

void Schedule::add_action(const Event& e) {
  insert_by_rank(entry_at(e.time_introduction())->actions, e);
  reset();
}

void Schedule::insert_by_rank(std::vector<Event>& actions, const Event& e) {
  std::vector<Event>::iterator a = actions.begin();
  while (a != actions.end() &&
         event_type_rank(a->type) <= event_type_rank(e.type)) {
    ++a;
  }
  actions.insert(a, Event(e.time_introduction(), e.target_index, e.type,
                          e.target, e.params));
}

// A merge of two ascending sequences: the schedule's instants, with this type's
// actions taken off, and the new events.
void Schedule::replace_actions(EventType type,
                               const std::vector<Event>& events_) {
  for (size_t i = 0; i < events_.size(); ++i) {
    if (events_[i].type != type) {
      Rcpp::stop("replace_actions: every event must be of the type replaced");
    }
    if (i > 0 && events_[i].time_introduction() <
                 events_[i - 1].time_introduction()) {
      Rcpp::stop("replace_actions: events must be ascending by time");
    }
  }
  std::vector<schedule_entry> merged;
  merged.reserve(schedule.size() + events_.size());
  std::vector<Event>::const_iterator e = events_.begin();
  // The new events before `time`, each on an instant of its own; two at one
  // time share one.
  auto add_new_before = [&](double time) {
    while (e != events_.end() && e->time_introduction() < time) {
      const double t = e->time_introduction();
      if (merged.empty() || !util::identical(merged.back().time, t)) {
        merged.push_back(schedule_entry{t, {}, {}, {t}});
      }
      insert_by_rank(merged.back().actions, *e);
      ++e;
    }
  };
  for (schedule_entry& entry : schedule) {
    add_new_before(entry.time);
    entry.actions.erase(
      std::remove_if(entry.actions.begin(), entry.actions.end(),
                     [type](const Event& a) { return a.type == type; }),
      entry.actions.end());
    while (e != events_.end() &&
           util::identical(e->time_introduction(), entry.time)) {
      insert_by_rank(entry.actions, *e);
      ++e;
    }
    if (!entry.species.empty() || !entry.actions.empty()) {
      merged.push_back(std::move(entry));
    }
  }
  add_new_before(std::numeric_limits<double>::infinity());
  schedule.swap(merged);
  reset();
}

// The walk's position is an index, so a time inserted before it would put the
// walk on a different instant; every time has to fall after the last one taken,
// and then an insertion lands at or after the position, which stays put.
void Schedule::extend(const std::vector<double>& times) {
  if (using_ode_steps()) {
    util::stop("Schedule::extend: this schedule holds a recording, which ends "
               "at the run's end");
  }
  const double taken =
    at > 0 ? schedule[at - 1].time : -std::numeric_limits<double>::infinity();
  for (size_t k = 0; k < times.size(); ++k) {
    if (!(times[k] > taken) || (k > 0 && !(times[k] > times[k - 1]))) {
      util::stop("Schedule::extend: times must be ascending and after the last "
                 "instant taken (t = " + util::to_string(taken) + ")");
    }
  }
  for (const double t : times) {
    std::vector<size_t>& species = entry_at(t)->species;
    for (size_t i = 0; i < n_species; ++i) {
      std::vector<size_t>::iterator s =
        std::lower_bound(species.begin(), species.end(), i);
      if (s == species.end() || *s != i) {
        species.insert(s, i);
      }
    }
  }
  if (!times.empty() && times.back() > max_time) {
    max_time = times.back();
  }
}

bool Schedule::stops_at(double t) const {
  if (util::identical(t, max_time)) {
    return true;
  }
  for (size_t i = at; i < schedule.size(); ++i) {
    if (util::identical(schedule[i].time, t)) {
      return true;
    }
  }
  return false;
}

// Find the instant, or make it. Every entry initialises `times` with its own time, so
// time_introduction() and time_end() are answerable the moment it exists.
std::vector<schedule_entry>::iterator Schedule::entry_at(double time) {
  std::vector<schedule_entry>::iterator it = schedule.begin();
  while (it != schedule.end() && it->time < time) {
    ++it;
  }
  if (it == schedule.end() || !util::identical(it->time, time)) {
    it = schedule.insert(it, schedule_entry{time, {}, {}, {time}});
  }
  return it;
}

void Schedule::reset() {
  at = 0;
}

const schedule_entry& Schedule::next() const {
  if (at >= schedule.size()) {
    Rcpp::stop("All introductions completed");
  }
  return schedule[at];
}

double Schedule::time_end() const {
  if (at >= schedule.size()) {
    Rcpp::stop("All introductions completed");
  }
  return at + 1 < schedule.size() ? schedule[at + 1].time : max_time;
}

void Schedule::pop() {
  if (at >= schedule.size()) {
    Rcpp::stop("Attempt to pop a completed schedule");
  }
  ++at;
}

size_t Schedule::remaining() const {
  return schedule.size() - at;
}

std::vector<odelia::ode::schedule_row>
Schedule::schedule_within(double start, double end) const {
  std::vector<odelia::ode::schedule_row> ret;
  for (const odelia::ode::schedule_row& s : ode_steps) {
    if (s.time <= start || s.time > end) {
      continue;
    }
    if (ret.empty()) {
      // The state the pinned run starts from, which no step reached.
      ret.push_back({start, std::numeric_limits<double>::quiet_NaN()});
    }
    ret.push_back(s);
  }
  return ret;
}

// * R interface
void Schedule::r_clear_times(util::index species_index) {
  clear_times(species_index.check_bounds(n_species));
}

void Schedule::r_set_times(std::vector<double> times_,
                           util::index species_index) {
  if (!util::is_sorted(times_.begin(), times_.end())) {
    Rcpp::stop("Times must be sorted (increasing)");
  }
  if (times_.size() == 0) {
    Rcpp::stop("Need at least one time");
  }
  if (times_.front() < 0) {
    Rcpp::stop("First time must nonnegative");
  }
  if (times_.back() > max_time) {
    Rcpp::stop("Times cannot be greater than max_time");
  }
  set_times(times_, species_index.check_bounds(n_species));
}

// On a copy, swapped in once every event is in, so one refused part-way (a
// species introduced twice at one time) leaves this schedule as it was.
void Schedule::r_add_events(const Events& events) {
  validate_event_horizon(events, max_time);
  Schedule ret = *this;
  for (const Event& e : to_schedule_events(events, n_species)) {
    if (e.is_node_introduction()) {
      ret.insert(e.time_introduction(), e.target_index);
    } else {
      ret.add_action(e);
    }
  }
  ret.reset();
  *this = ret;
}

std::vector<double> Schedule::r_times(util::index species_index) const {
  return times(species_index.check_bounds(n_species));
}

void Schedule::r_set_max_time(double x) {
  if (x < 0) {
    Rcpp::stop("max_time must be nonnegative");
  }
  // A schedule read from a stochastic runner ends in its death checks, which
  // the runner places again whenever it takes a schedule; those past the new
  // end go rather than blocking it. Anything else must fall within it.
  auto only_checks = [](const schedule_entry& e) {
    return e.species.empty() &&
      std::all_of(e.actions.begin(), e.actions.end(), [](const Event& a) {
        return a.type == EventType::DeathCheck;
      });
  };
  std::vector<schedule_entry>::iterator end = schedule.end();
  while (end != schedule.begin() && (end - 1)->time > x && only_checks(*(end - 1))) {
    --end;
  }
  // Guarded on emptiness: this is called on a freshly built schedule, before any
  // time is set, where there is no final scheduled time to be at least.
  if (end != schedule.begin() && x < (end - 1)->time) {
    Rcpp::stop("max_time must be at least the final scheduled time");
  }
  schedule.erase(end, schedule.end());
  max_time = x;
  reset();
}

std::vector<double> Schedule::r_ode_times() const {
  std::vector<double> ret;
  ret.reserve(ode_steps.size());
  for (const odelia::ode::schedule_row& r : ode_steps) {
    ret.push_back(r.time);
  }
  return ret;
}

std::vector<double> Schedule::r_ode_step_sizes() const {
  std::vector<double> ret;
  ret.reserve(ode_steps.size());
  for (const odelia::ode::schedule_row& r : ode_steps) {
    ret.push_back(r.step_size);
  }
  return ret;
}

std::vector<std::vector<double> >
substep_field(const std::vector<odelia::ode::schedule_row>& steps,
              std::vector<double> odelia::ode::subsystem_substeps::*field) {
  std::vector<std::vector<double> > ret;
  ret.reserve(steps.size());
  for (const odelia::ode::schedule_row& step : steps) {
    ret.push_back(step.subsystem ? (*step.subsystem).*field
                                 : std::vector<double>());
  }
  return ret;
}

std::vector<std::vector<double> > Schedule::r_ode_soil_input_slopes() const {
  return substep_field(ode_steps, &odelia::ode::subsystem_substeps::input_slope);
}

std::vector<std::vector<double> > Schedule::r_ode_soil_substep_ends() const {
  return substep_field(ode_steps, &odelia::ode::subsystem_substeps::ends);
}

// The ODE schedule this run takes: times to stop at, and the sizes that reached
// them where a run is pinned to a recording. Both at once, because a size
// belongs to the time it was recorded with and there is no version of this that
// takes one and keeps the other.
//
// Sizes may be omitted, and that is a grid a caller chose rather than a run a
// caller recorded: the solver steps TO each time instead of by a recorded size.
// A schedule holding either pins the run to it -- there is no flag to turn that on, so to
// integrate freely instead, hand over no schedule.
//
// Each step's record of substepping the soil goes with its size, and none may
// be given at all: a recording that substepped the soil then pins a run only where
// no step spans a knot of the rain, and is refused where one does.
void Schedule::r_set_ode_steps(
    std::vector<double> times, std::vector<double> sizes,
    std::vector<std::vector<double> > input_slopes,
    std::vector<std::vector<double> > substep_ends) {
  const bool recorded = !input_slopes.empty() || !substep_ends.empty();
  if (recorded && (input_slopes.size() != sizes.size() ||
                   substep_ends.size() != sizes.size())) {
    Rcpp::stop("ode_soil_input_slopes and ode_soil_substep_ends must be as "
               "long as ode_step_sizes, or both empty");
  }
  for (size_t i = 0; i < input_slopes.size(); ++i) {
    if (input_slopes[i].empty() != substep_ends[i].empty()) {
      Rcpp::stop("A step that substepped the soil needs both its input slopes "
                 "and its substep ends; step " + std::to_string(i + 1) +
                 " has one");
    }
  }
  if (times.empty()) {
    r_clear_ode_steps();
    return;
  }
  if (times.size() < 2) {
    Rcpp::stop("Need at least two times");
  }
  if (sizes.empty()) {
    // A grid: every time is stepped to, so no size is known anywhere.
    sizes.assign(times.size(), std::numeric_limits<double>::quiet_NaN());
  }
  if (sizes.size() != times.size()) {
    Rcpp::stop("ode_step_sizes must be the same length as ode_times");
  }
  if (!util::identical(times.front(), start_time)) {
    Rcpp::stop("First time must be exactly the run's start time (" +
               util::to_string(start_time) + ")");
  }
  if (util::is_finite(max_time) && !util::identical(times.back(), max_time)) {
    Rcpp::stop("Last time must be exactly max_time");
  }
  if (!util::is_sorted(times.begin(), times.end())) {
    Rcpp::stop("ode_times must be sorted");
  }
  if (!std::isnan(sizes.front())) {
    Rcpp::stop("First step size must be NaN, the recorded start that no step "
               "reached");
  }
  ode_steps.clear();
  ode_steps.reserve(times.size());
  for (size_t i = 0; i < times.size(); ++i) {
    ode_steps.push_back({times[i], sizes[i]});
    if (!input_slopes.empty() && !input_slopes[i].empty()) {
      ode_steps.back().subsystem =
        odelia::ode::subsystem_substeps{input_slopes[i], substep_ends[i]};
    }
  }
  if (!util::is_finite(max_time)) {
    max_time = ode_steps.back().time;
  }
  reset();
}

void Schedule::r_clear_ode_steps() {
  ode_steps.clear();
  reset();
}


SEXP Schedule::r_next_introduction() const {
  const schedule_entry& i = next();
  std::vector<size_t> species;
  species.reserve(i.species.size());
  for (const size_t s : i.species) {
    species.push_back(s + 1);
  }
  return Rcpp::List::create(Rcpp::_["time"] = i.time,
                            Rcpp::_["species"] = species,
                            Rcpp::_["time_end"] = time_end());
}

SEXP Schedule::r_all_times() const {
  return Rcpp::wrap(get_times());
}

void Schedule::r_set_all_times(SEXP rx) {
  Rcpp::List x(Rcpp::as<Rcpp::List>(rx));
  // Ensure that we can get all the times out:
  std::vector< std::vector<double> > new_times;
  for (Rcpp::List::iterator el = x.begin(); el != x.end(); ++el) {
    new_times.push_back(Rcpp::as<std::vector<double> >(*el));
  }
  util::check_length(new_times.size(), n_species);
  for (size_t i = 0; i < n_species; ++i) {
    set_times(new_times[i], i);
  }
}

Schedule Schedule::r_copy() const {
  return *this;
}

// * Private methods

// Grouped on exact equality, which is the comparison the run makes when it checks
// it has arrived: a run steps TO a scheduled time and refuses a time that is not
// the one it expected, so two species share an introduction when they share that
// value and not otherwise.
void Schedule::insert(double time, size_t species_index) {
  std::vector<schedule_entry>::iterator it = entry_at(time);
  std::vector<size_t>& species = it->species;
  std::vector<size_t>::iterator s =
    std::lower_bound(species.begin(), species.end(), species_index);
  if (s != species.end() && *s == species_index) {
    // The birth-date coordinate integrates over introduction times and refuses a
    // tie, so this is refused here where it can name what it is rather than
    // later as a duplicate birth date.
    Rcpp::stop("A species cannot be introduced twice at one time");
  }
  species.insert(s, species_index);
}

}

namespace plant {

std::vector<double> node_schedule_times_default(double max_time) {
  const double multiplier=0.2, min_step_size=1e-5, max_step_size=2.0;
  if (min_step_size <= 0) {
    util::stop("The minimum step size must be greater than zero");
  }
  double dt = 0.0, time = 0.0;
  std::vector<double> times;
  times.push_back(time);
  while (time <= max_time) {
    dt = std::exp2(std::floor(std::log2(time * multiplier)));
    time += util::clamp(dt, min_step_size, max_step_size);
    times.push_back(time);
  }
  // Drop the last time; that's not going to be needed:
  times.resize(times.size() - 1);
  return times;
}

}

//' Generate a suitable set of default node introduction times,
//' biased so that introductions are more closely packed at the
//' beginning of time, become increasingly spread out.
//'
//' The reason for the stepped distribution is to keep step sizes as
//' series of doublings.  Doing this limits the range of possible
//' introduction times from an infinite set of possible values to a
//' very limited subset of values (based on combinations of 1, 0.5,
//' 0.25, 0.125 etc).  The reason for doing this is to minimise the
//' number of unique introduction times across all species. The ODE
//' stepper needs to stop at each point where a node is introduced.
//' If each species was selecting a bunch of points that was
//' essentially unique (compared to those selected for all other
//' species), the number of unique node introductions times could
//' get very large, requiring more ODE steps.
//'
//' @title Generate Default Node Introduction Times
//' @param max_time Time to generate introduction times up to (the
//' last introduction time will be at least \code{max_time}).
//' @return Vector of introduction times.
//' @export
//' @author Rich FitzJohn, adapted from original C++ code by Daniel
//' S. Falster.
// [[Rcpp::export]]
std::vector<double> node_schedule_times_default(double max_time) {
  return plant::node_schedule_times_default(max_time);
}
