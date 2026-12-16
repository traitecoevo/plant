// -*-c++-*-
#ifndef PLANT_PLANT_LANDSCAPE_PATCH_RUNNER_H_
#define PLANT_PLANT_LANDSCAPE_PATCH_RUNNER_H_

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <string>
#include <vector>
#include <odelia/drivers.hpp>
#include <odelia/ode_interface.hpp>
#include <plant/gradients/census.h>
#include <plant/solvers/deterministic_patch_runner.h>
#include <plant/solvers/events.h>

namespace plant {
namespace RcppR6 {
template <typename T> class RcppR6;
}

namespace landscape_patch_runner {

// A species' birth rate over calendar time: a piecewise-linear driver, read
// constant beyond its ends. The runner hands the same curve to the strategy, so
// the model's inflow and the seed the runner counts as arrived are one reading.
typedef odelia::drivers::Function birth_rate_curve_type;

inline birth_rate_curve_type linear_curve(const std::vector<double>& x,
                                          const std::vector<double>& y) {
  birth_rate_curve_type c(x, y, odelia::drivers::Slopes::linear);
  c.set_extrapolate(true);
  return c;
}

// The curve up to `end`: its points before `end`, and a point at `end`.
// Appends to (x, y) the knots of `c` before `end`, and `c` at `end`: as few
// as one point, which only a longer curve can hold.
inline void append_up_to(const birth_rate_curve_type& c, double end,
                         std::vector<double>& x, std::vector<double>& y) {
  const std::vector<double> cx = c.get_x(), cy = c.get_y();
  for (size_t k = 0; k < cx.size(); ++k) {
    if (cx[k] < end) {
      x.push_back(cx[k]);
      y.push_back(cy[k]);
    }
  }
  x.push_back(end);
  y.push_back(c.evaluate(end));
}

inline birth_rate_curve_type curve_up_to(const birth_rate_curve_type& c,
                                         double end) {
  std::vector<double> x, y;
  append_up_to(c, end, x, y);
  return linear_curve(x, y);
}

// The share of a store that `dt` years leave, seed in it lasting `lifetime`
// years on average.
inline double store_kept(double dt, double lifetime) {
  return std::exp(-(dt / lifetime));
}

// The store after `dt` years from `store`, while `produced` seed is produced
// at a constant rate over them: d store / dt = (1 - dispersed) output -
// store / lifetime, solved exactly.
inline double store_after(double store, double produced, double dt,
                          double dispersed, double lifetime) {
  const double input = (1 - dispersed) * produced;
  const double k = dt / lifetime;
  const double kept = k > 0 ? -std::expm1(-k) / k : 1.0;
  return store * store_kept(dt, lifetime) + input * kept;
}

// The state a trajectory resumes from: what export_patch_state() reads of a
// patch, without the patch.
struct fork_state {
  double time = 0.0;
  std::vector<double> ode_state;
  std::vector<size_t> n;
  std::vector<std::vector<double>> node_times;
  std::vector<std::vector<double>> patch_density;
  std::vector<std::vector<double>> pr_patch_survival;
};

// How a trajectory was started, which is enough to run it again.
struct trajectory_recipe {
  double t0 = 0.0;
  std::optional<fork_state> state;
  Events outcome;
  std::vector<double> store;
  std::vector<double> release;
  std::vector<double> birth_rate;
  // Per species, the birth rate the state's cohorts were born under.
  std::vector<birth_rate_curve_type> history;
  std::vector<double> draws;
  std::vector<double> stops;
  std::string transition;
  double end = std::numeric_limits<double>::quiet_NaN();
};

}  // namespace landscape_patch_runner

// One patch of the landscape's solvers, finite patches and the trajectory
// graph, followed through a sequence of trajectories. Each trajectory is a
// DeterministicPatchRunner on calendar time that this class builds from a
// recipe (its start point, birth rate and drawn times) and owns, driven through
// its public interface only; this class keeps the patch census at each schedule
// entry a trajectory reaches. It does not derive from PatchRunner, the base the
// deterministic and stochastic runners share, because it integrates nothing
// itself. It steps a trajectory and stops wherever R must act: at a decision
// time (a drawn transition time, which R decides), at the trajectory's end, or
// where it was asked to go. Transition times are drawn in R, and the release a
// start point carries is the solver's to set.
//
// A census row is the patch on arrival at an entry, before that instant's
// actions: time; age, the time since the trajectory's start; the tallest
// plant; the model's census metrics where it declares them; and per species
// its tallest plant, its density (individuals per unit area), the seed it
// has produced since the start, its store, and its share of each census
// metric, the terms the patch's metric sums.
template <typename T, typename E>
class LandscapePatchRunner {
public:
  typedef DeterministicPatchRunner<T, E>             runner_type;
  typedef typename runner_type::parameters_type      parameters_type;
  typedef typename runner_type::patch_type           patch_type;
  typedef E                                          environment_type;
  typedef landscape_patch_runner::fork_state         fork_state;
  typedef landscape_patch_runner::birth_rate_curve_type
                                                     birth_rate_curve_type;
  typedef landscape_patch_runner::trajectory_recipe  trajectory_recipe;

  // The scenario every trajectory runs (its parameters, with the schedule in
  // patch age, the environment, the actions at fixed times and the control),
  // and per species the share of seed output dispersed, the mean life of the
  // seed kept in the store and the period over which a released store
  // arrives. `ramp_width` is the width of the ramp by which the birth rate
  // steps where a trajectory needs it to, and `time_tolerance` how close a
  // schedule time may lie to a stop before the stop replaces it.
  LandscapePatchRunner(parameters_type p, environment_type e, Events actions, Control c,
              std::vector<double> dispersed, std::vector<double> store_lifetime,
              std::vector<double> release_period, double ramp_width,
              double time_tolerance)
    : base(p), environment(e), actions(actions), control(c),
      dispersed(dispersed), store_lifetime(store_lifetime),
      release_period(release_period), ramp_width(ramp_width),
      time_tolerance(time_tolerance) {
    if (base.fitness_weighting != "none") {
      util::stop("LandscapePatchRunner: the scenario's fitness weighting must be \"none\"");
    }
    const size_t n = base.strategies.size();
    if (dispersed.size() != n || store_lifetime.size() != n ||
        release_period.size() != n) {
      util::stop("LandscapePatchRunner: one share dispersed, one store lifetime and one "
                 "release period per species");
    }
    max_age = base.max_patch_lifetime;
    schedule = base.node_schedule_times;
    columns_ = {"time", "age", "height_max"};
    metric_names_ = declared_metric_names();
    columns_.insert(columns_.end(), metric_names_.begin(), metric_names_.end());
    for (size_t i = 1; i <= n; ++i) {
      const std::string species = "_" + util::to_string(static_cast<int>(i));
      for (const char* what : {"height_max", "density", "offspring", "store"}) {
        columns_.push_back(what + species);
      }
      for (const std::string& metric : metric_names_) {
        columns_.push_back(metric + species);
      }
    }
    produced_.assign(n, 0.0);
    arrived_.assign(n, 0.0);
  }

  // Calendar times every trajectory stops at, entered into its schedule.
  std::vector<double> stops;
  // Whether a fork state is kept at every census row, so that a start point
  // can be made from any of them.
  bool keep_states = false;
  // Whether each runner keeps a copy of its patch at every step, for a
  // result's recorded steps.
  bool keep_steps = false;
  // The threads that rate one trajectory's cohorts.
  int threads = 1;

  // A trajectory begun at `t0` from bare ground, with the store it starts
  // with, the seed released into it, its birth rate, its drawn transition times
  // and the transition that made it.
  void start(double t0, std::vector<double> store, std::vector<double> release,
             std::vector<double> birth_rate, std::vector<double> draws,
             std::string transition) {
    trajectory_recipe r;
    r.t0 = t0;
    r.store = store;
    r.release = release;
    r.birth_rate = birth_rate;
    r.draws = draws;
    r.transition = transition;
    begin(std::move(r));
  }

  // A trajectory begun from census row `row` of `source`'s current trajectory
  // (this patch runner's own included), with `outcome` applied at its first
  // instant: the state there, and the birth rate its cohorts were born under.
  void start_from(SEXP from, util::index row, Events outcome,
                  std::vector<double> store, std::vector<double> release,
                  std::vector<double> birth_rate, std::vector<double> draws,
                  std::string transition) {
    const LandscapePatchRunner& source = patch_runner_at(from);
    trajectory_recipe r = source.resumed_at(row.check_bounds(source.n_rows));
    r.outcome = outcome;
    r.store = store;
    r.release = release;
    r.birth_rate = birth_rate;
    r.draws = draws;
    r.transition = transition;
    begin(std::move(r));
  }

  // Every trajectory, census row and kept state freed, leaving the patch runner
  // as it was built, for one nothing will read again: R frees a patch runner
  // only when its collector runs, which the size of a patch runner does not
  // prompt.
  void discard() {
    runner_.reset();
    current = trajectory_recipe();
    past = {};
    curves = {};
    entries_ = {};
    decisions_ = {};
    census_ = {};
    forks_ = {};
    n_rows = 0;
    invaded_.reset();
  }

  // The times at which the patch runner stops and hands the patch to R.
  void set_decisions(std::vector<double> times) {
    decisions_ = util::sorted_unique(times);
  }

  // The current trajectory stepped on to `to`, its census recorded at every
  // schedule entry (`every_entry`) or only where it stops. It stops early, at
  // a decision time ("due") or at the trajectory's end ("complete"), and
  // otherwise arrives at `to` ("arrived"). Where it stops only, each stop is
  // the next decision time, the trajectory's end, or `to`.
  std::string advance(double to, bool every_entry) {
    while (r_time() < to) {
      if (runner().complete()) {
        return "complete";
      }
      const double now = r_time();
      double e;
      if (every_entry) {
        const auto next = std::upper_bound(entries_.begin(), entries_.end(), now);
        if (next == entries_.end() || *next > to) {
          util::stop("cannot stop at t = " + util::format_double(to) +
                     ": a transition started a trajectory with no entry there");
        }
        e = *next;
      } else {
        e = std::min(horizon_, to);
        const auto next = std::upper_bound(decisions_.begin(), decisions_.end(), now);
        if (next != decisions_.end()) {
          e = std::min(e, *next);
        }
      }
      step_to(e);
      if (std::binary_search(decisions_.begin(), decisions_.end(), e)) {
        return "due";
      }
    }
    return "arrived";
  }

  // Every species' ends of the ramp by which a release into a trajectory
  // begun at `t0` would step down to the birth rate, sorted.
  std::vector<double> release_ramp_ends(double t0) const {
    std::vector<double> ret;
    for (double period : release_period) {
      const auto [before, after] = ramp_ends(t0, period);
      ret.push_back(before);
      ret.push_back(after);
    }
    return util::sorted_unique(ret);
  }

  // Trajectories begun on the patch runners listed, all of this model and none
  // twice: the j-th from census row rows[j] of patch runner from[j] with
  // outcomes[j] at its first instant, or where from[j] is NULL from bare ground
  // at t0[j]; with its store, release, birth rate, drawn times and the transition
  // that made it, as start() and start_from() take them. The states and
  // histories they start from are all read before any patch runner begins, so a
  // start point may be one that another patch runner here leaves. A failure
  // names the patch runner that failed.
  void start_together(Rcpp::List patch_runners, Rcpp::List from, std::vector<int> rows,
                      std::vector<Events> outcomes,
                      std::vector<std::vector<double>> store,
                      std::vector<std::vector<double>> release,
                      std::vector<std::vector<double>> birth_rate,
                      std::vector<std::vector<double>> draws,
                      std::vector<std::string> transition,
                      std::vector<double> t0);

  // The patch runners listed, all of this model and none twice, each stepped on
  // to its own time to[j] with its census recorded at every schedule entry, as
  // advance(to[j], true) steps it, and arriving there: none may meet a decision
  // time or its trajectory's end on the way. A failure names the patch runner
  // that failed.
  void advance_each(Rcpp::List patch_runners, std::vector<double> to);

  // Trajectory `k` (1-based, over the past ones and then the current one)
  // run again from its recipe to `end`, keeping its states: bit for bit the
  // run the patch had, up to `end`.
  runner_type replay(util::index k, double end) {
    return run_again(recipe_at(k), end);
  }

  // Invaders `p` through trajectory `k` (counted as replay() counts) up to
  // `end`, in the field its residents make, which they do not move. Each
  // invader's birth rate is its own. A trajectory that resumes from a state
  // (its transition did not reset) carries the invaders on from where the
  // last invasion left them, which must have reached this trajectory's start.
  // Returns per time of `times` (rows) and invader (columns) the seed the
  // invaders have produced since the trajectory's start.
  Rcpp::NumericMatrix invade(util::index k, double end, parameters_type p,
                             std::vector<double> times);

  // * R interface
  double r_time() const { return runner().time(); }
  bool r_complete() const { return runner().complete(); }
  double r_t0() const { return t0_; }
  double r_horizon() const { return horizon_; }
  const std::vector<double>& r_entries() const { return entries_; }
  size_t r_rows() const { return n_rows; }
  const std::vector<std::string>& r_metrics() const { return metric_names_; }
  // The current trajectory's census, one row per entry reached.
  Rcpp::NumericMatrix r_census() const {
    const size_t nc = columns_.size();
    Rcpp::NumericMatrix ret(static_cast<int>(n_rows), static_cast<int>(nc));
    for (size_t r = 0; r < n_rows; ++r) {
      for (size_t c = 0; c < nc; ++c) {
        ret(r, c) = census_[r * nc + c];
      }
    }
    ret.attr("dimnames") = Rcpp::List::create(R_NilValue, Rcpp::wrap(columns_));
    return ret;
  }
  // One row of it, 1-based, named by column.
  Rcpp::NumericVector r_row(util::index k) const {
    const size_t r = k.check_bounds(n_rows);
    const size_t nc = columns_.size();
    Rcpp::NumericVector ret(census_.begin() + r * nc,
                            census_.begin() + (r + 1) * nc);
    ret.attr("names") = Rcpp::wrap(columns_);
    return ret;
  }
  // The patch's seed account where it stands, per species and per unit
  // area: `produced` since the patch started, `arrived` (dispersed seed and
  // releases from its store) and the `store` held.
  Rcpp::List r_seed_account() const {
    const std::vector<std::vector<double>> a = account();
    return Rcpp::List::create(Rcpp::_["time"] = r_time(),
                              Rcpp::_["produced"] = a[0],
                              Rcpp::_["arrived"] = a[1],
                              Rcpp::_["store"] = a[2]);
  }
  // The runner of the last invasion, copied, as the invaders' run.
  runner_type r_invaders() const {
    if (!invaded_) {
      util::stop("LandscapePatchRunner: no invaders have been run in this patch");
    }
    return *invaded_;
  }
  // The current trajectory's runner, copied; its recorded patches with it
  // only when `history` is set.
  runner_type r_runner(bool history) {
    std::vector<patch_type> kept;
    if (!history) {
      kept = std::move(runner().history);
      runner().history.clear();
    }
    runner_type ret = runner();
    if (!history) {
      runner().history = std::move(kept);
    }
    return ret;
  }
  const patch_type& r_patch() const { return runner().r_patch(); }
  parameters_type r_parameters() const { return runner().r_parameters(); }
  EventLog r_event_log() const { return runner().r_event_log(); }

  // Each species' seed output so far, per unit area, at whatever scalar the
  // patch carries, read as zero where a species holds too few cohorts to have
  // one.
  template <class P>
  static std::vector<typename P::value_type> offspring_now(const P& patch) {
    std::vector<typename P::value_type> ret;
    ret.reserve(patch.size());
    for (size_t i = 0; i < patch.size(); ++i) {
      ret.push_back(patch.offspring_production_of(i));
      if (std::isnan(odelia::util::to_passive(ret[i])) &&
          patch.at_species(i).size() < 2) {
        ret[i] = 0.0;
      }
    }
    return ret;
  }

  template <class M>
  static typename M::value_type one(const M&,
                                    const Internals<typename M::value_type>&) {
    return 1.0;
  }

  // The columns of a census row that are functions of the patch's state, in
  // the row's order, at whatever scalar the patch carries: the tallest plant
  // and the model's census metrics, then per species its tallest plant, its
  // density, the seed it has produced since `offspring0`, and its term of each
  // census metric. record() writes them at double between the time and age
  // before them and, per species, puts the store after the first three of that
  // species' block; the seeded sweep over a trajectory's census differentiates
  // them at the active scalar, so the census the graph reads and the census the
  // sweep differentiates are this one function. The store is not a function of
  // the state, and is not here.
  template <class P>
  static std::vector<typename P::value_type>
  census_state(const P& patch, const std::vector<double>& offspring0) {
    using M = typename P::strategy_type;
    using V = typename P::value_type;
    const size_t n = patch.size();
    std::vector<V> ret;
    ret.push_back(patch.height_max());
    // Each metric's terms, metric by metric and species by species within.
    std::vector<V> terms;
    size_t n_metric = 0;
    if constexpr (Censusable<M>) {
      n_metric = M::census_metrics().size();
      terms.reserve(n_metric * n);
      for (const census_metric<M>& m : M::census_metrics()) {
        ret.push_back(runner_type::census_sum(patch, m, &terms));
      }
    }
    std::vector<V> produced = offspring_now(patch);
    util::check_length(offspring0.size(), produced.size());
    const census_metric<M> unit{"density", &LandscapePatchRunner::one<M>};
    for (size_t i = 0; i < n; ++i) {
      const auto& species = patch.at_species(i);
      ret.push_back(species.height_max());
      ret.push_back(species.census_integral(unit));
      ret.push_back(produced[i] - offspring0[i]);
      for (size_t k = 0; k < n_metric; ++k) {
        ret.push_back(terms[k * n + i]);
      }
    }
    return ret;
  }

private:
  size_t n_species() const { return dispersed.size(); }

  // The seed account where the patch stands: produced, arrived, store.
  std::vector<std::vector<double>> account() const {
    const double* row = &census_[(n_rows - 1) * census_columns()];
    const std::vector<double> arrived = trajectory_arrived();
    std::vector<double> produced(n_species()), total(n_species());
    for (size_t i = 0; i < n_species(); ++i) {
      produced[i] = produced_[i] + row[offspring_column(i)];
      total[i] = arrived_[i] + arrived[i];
    }
    return {produced, total, store_};
  }

  // The census column of species i's seed produced since the start: past
  // the patch's columns and the blocks of the species before it, each its
  // tallest plant, density, seed produced, store and census metrics.
  size_t offspring_column(size_t i) const {
    const size_t m = metric_names_.size();
    return 3 + m + (4 + m) * i + 2;
  }

  // The patch runners an R list holds, each once; `entry` names the caller.
  static std::string patch_runner_name(size_t j) {
    return "patch runner " + util::to_string(static_cast<int>(j + 1));
  }

  // The patch runner an R handle holds.
  static LandscapePatchRunner& patch_runner_at(SEXP x) {
    return *Rcpp::as<plant::RcppR6::RcppR6<LandscapePatchRunner>>(x);
  }

  static std::vector<LandscapePatchRunner*> patch_runners_of(Rcpp::List patch_runners,
                                              const std::string& entry) {
    std::vector<LandscapePatchRunner*> ptrs;
    ptrs.reserve(patch_runners.size());
    for (R_xlen_t j = 0; j < patch_runners.size(); ++j) {
      LandscapePatchRunner* const p = &patch_runner_at(patch_runners[j]);
      const auto seen = std::find(ptrs.begin(), ptrs.end(), p);
      if (seen != ptrs.end()) {
        util::stop(entry + ": " + patch_runner_name(static_cast<size_t>(j)) + " is " +
                   patch_runner_name(static_cast<size_t>(seen - ptrs.begin())) + " again, and "
                   "a patch runner is taken once");
      }
      ptrs.push_back(p);
    }
    return ptrs;
  }

  runner_type& runner() {
    if (!runner_) {
      util::stop("LandscapePatchRunner: no trajectory has started");
    }
    return *runner_;
  }
  const runner_type& runner() const {
    if (!runner_) {
      util::stop("LandscapePatchRunner: no trajectory has started");
    }
    return *runner_;
  }

  static std::vector<std::string> declared_metric_names() {
    if constexpr (Censusable<T>) {
      return census_metric_names<T>();
    } else {
      return {};
    }
  }

  // The trajectory the patch is on ends where it stands, its seed joining
  // the patch's account, and the next begins from recipe `r`.
  void begin(trajectory_recipe r) {
    const size_t n = n_species();
    util::check_length(r.store.size(), n);
    util::check_length(r.release.size(), n);
    util::check_length(r.birth_rate.size(), n);
    if (runner_) {
      const std::vector<std::vector<double>> a = account();
      produced_ = a[0];
      arrived_ = a[1];
      current.end = r_time();
      past.push_back(std::move(current));
    }
    r.stops = stops;
    const double horizon = r.t0 + max_age;
    std::vector<birth_rate_curve_type> made;
    parameters_type p = trajectory_parameters(r, horizon, made);
    runner_.emplace(p, environment,
                    trajectory_events(r.t0, horizon, r.outcome), control);
    runner_->collect = keep_steps;
    runner_->threads = threads;
    runner_->check_initial_state = !r.state.has_value();
    // Begins the run, which seats the start point's state, without a step.
    runner_->run_to(r.t0);
    t0_ = r.t0;
    horizon_ = horizon;
    curves = std::move(made);
    std::vector<double> entries;
    for (const std::vector<double>& times : p.node_schedule_times) {
      entries.insert(entries.end(), times.begin(), times.end());
    }
    for (size_t k = 0; k < actions.size(); ++k) {
      if (actions.time[k] >= r.t0 && actions.time[k] < horizon) {
        entries.push_back(actions.time[k]);
      }
    }
    entries.push_back(horizon);
    entries = util::sorted_unique(entries);
    entries.erase(std::remove_if(entries.begin(), entries.end(),
                                 [&](double t) { return t < r.t0; }),
                  entries.end());
    entries_ = entries;
    set_decisions(r.draws);
    store_ = r.store;
    current = std::move(r);
    offspring0 = offspring_now(runner_->r_patch());
    census_.clear();
    forks_.clear();
    n_rows = 0;
    record();
  }

  // The parameters a trajectory's runner starts from, built from recipe `r`
  // to `horizon`: its state, start time and end, the scenario's schedule in
  // patch age shifted to its start and joined with the times it must stop at
  // (the stops, its drawn times and the birth-rate curve's steps), and each
  // species' birth-rate curve. The curves are written to `made`.
  parameters_type trajectory_parameters(const trajectory_recipe& r, double horizon,
                                        std::vector<birth_rate_curve_type>& made) const {
    const size_t n = n_species();
    made.clear();
    std::vector<double> must;
    for (double s : r.stops) {
      if (s > r.t0 && s < horizon) must.push_back(s);
    }
    must.insert(must.end(), r.draws.begin(), r.draws.end());
    for (double d : r.draws) {
      if (d - ramp_width > r.t0) must.push_back(d - ramp_width);
    }
    for (size_t i = 0; i < n; ++i) {
      std::vector<double> knots;
      made.push_back(birth_rate_curve(r.t0, horizon, r.birth_rate[i], r.release[i],
                                     release_period[i],
                                     r.history.empty() ? nullptr : &r.history[i],
                                     knots));
      must.insert(must.end(), knots.begin(), knots.end());
    }
    must = util::sorted_unique(must);

    parameters_type p = base;
    if (r.state) {
      seat_state(p, *r.state);
    }
    p.initial_time = r.t0;
    p.max_patch_lifetime = horizon;
    for (size_t i = 0; i < schedule.size(); ++i) {
      std::vector<double> times;
      for (double age : schedule[i]) {
        const double t = r.t0 + age;
        if (t < horizon) times.push_back(t);
      }
      p.node_schedule_times[i] = schedule[i].empty() ? std::vector<double>() :
        join_times(times, must);
    }
    for (size_t i = 0; i < n; ++i) {
      with_birth_rate(p.strategies[i], made[i]);
    }
    return p;
  }

  // Parameters `p` set to resume from fork state `s`.
  static void seat_state(parameters_type& p, const fork_state& s) {
    p.initial_state = s.ode_state;
    p.n_initial_cohorts = s.n;
    p.initial_node_times.clear();
    p.initial_patch_density.clear();
    p.initial_pr_patch_survival.clear();
    for (size_t i = 0; i < s.node_times.size(); ++i) {
      p.initial_node_times.insert(p.initial_node_times.end(),
                                  s.node_times[i].begin(), s.node_times[i].end());
      p.initial_patch_density.insert(p.initial_patch_density.end(),
                                     s.patch_density[i].begin(),
                                     s.patch_density[i].end());
      p.initial_pr_patch_survival.insert(p.initial_pr_patch_survival.end(),
                                         s.pr_patch_survival[i].begin(),
                                         s.pr_patch_survival[i].end());
    }
    p.initial_established = false;
  }

  // Times joined into a schedule exactly: a time of `base` within
  // time_tolerance of one of `must` gives way to it.
  std::vector<double> join_times(const std::vector<double>& times,
                                 const std::vector<double>& must) const {
    std::vector<double> ret;
    for (double t : times) {
      const bool near = std::any_of(must.begin(), must.end(), [&](double m) {
        return std::abs(m - t) <= time_tolerance;
      });
      if (!near) ret.push_back(t);
    }
    ret.insert(ret.end(), must.begin(), must.end());
    return util::sorted_unique(ret);
  }

  // Where a release over `period` from `t0` ramps down to the birth rate:
  // centred on t0 + period, so that the seed released is the release exactly.
  std::pair<double, double> ramp_ends(double t0, double period) const {
    return {t0 + period + (-ramp_width / 2), t0 + period + ramp_width / 2};
  }

  // The birth rate a species sees over a trajectory from `t0` to `horizon`:
  // the dispersed seed arriving, `birth_rate`, plus a release spread evenly
  // over `period` from t0. The cohort born at t0 reads the trajectory's birth
  // rate. Where the birth rate steps it does so by a ramp of width ramp_width
  // with an introduction at both ends: the release ramps down after `period`,
  // and a trajectory resumed from a state ramps from the birth rate its
  // cohorts were born under (`history`) in the interval before t0, where the
  // trajectory that ended put an introduction.
  // A trapezium over birth dates then integrates the curve exactly, and the
  // seed released is the store, to rounding. The knots after t0 that need an
  // introduction are written to `knots`.
  birth_rate_curve_type birth_rate_curve(double t0, double horizon,
                                         double birth_rate, double release,
                                         double period,
                                         const birth_rate_curve_type* history,
                                         std::vector<double>& knots) const {
    const double edge = ramp_width;
    if (horizon <= t0 + period + edge) {
      util::stop("A trajectory's span, max_patch_lifetime, must exceed the "
                 "release period");
    }
    if (release > 0 && !(period > edge / 2)) {
      util::stop("A release period must exceed half the ramp width, " +
                 util::to_string(edge / 2) + " years, so that its ramp "
                 "begins after the trajectory does");
    }
    const double top = birth_rate + release / period;
    std::vector<double> x, y;
    if (history) {
      landscape_patch_runner::append_up_to(*history, t0 - edge, x, y);
    }
    x.push_back(t0);
    y.push_back(top);
    if (release > 0) {
      const auto [before, after] = ramp_ends(t0, period);
      x.push_back(before);
      y.push_back(top);
      x.push_back(after);
      y.push_back(birth_rate);
      knots.push_back(before);
      knots.push_back(after);
    }
    x.push_back(horizon);
    y.push_back(birth_rate);
    return landscape_patch_runner::linear_curve(x, y);
  }

  // A strategy given a birth-rate curve: one number where the curve is flat,
  // else the curve, which the model reads as the same straight lines.
  static void with_birth_rate(T& strategy, const birth_rate_curve_type& c) {
    const std::vector<double> y = c.get_y();
    const bool flat = std::all_of(y.begin(), y.end(),
                                  [&](double v) { return v == y[0]; });
    if (flat) {
      strategy.birth_rate_y = {y[0]};
      strategy.is_variable_birth_rate = false;
    } else {
      strategy.birth_rate_x = c.get_x();
      strategy.birth_rate_y = y;
      strategy.is_variable_birth_rate = true;
      strategy.birth_rate_interpolation = "linear";
    }
  }

  // The scenario's actions within [t0, end), and `outcome` at t0, ordered as
  // the queue applies them: by time, then by type, keeping the given order
  // among events of one type at one instant.
  Events trajectory_events(double t0, double end, const Events& outcome) const {
    std::vector<std::pair<const Events*, size_t>> order;
    for (size_t k = 0; k < actions.size(); ++k) {
      if (actions.time[k] >= t0 && actions.time[k] < end) order.push_back({&actions, k});
    }
    for (size_t k = 0; k < outcome.size(); ++k) {
      order.push_back({&outcome, k});
    }
    const auto rank = [](const std::pair<const Events*, size_t>& e) {
      return event_type_rank(event_type_from_string(e.first->type[e.second]));
    };
    std::stable_sort(order.begin(), order.end(), [&](const auto& a, const auto& b) {
      const double ta = a.first->time[a.second], tb = b.first->time[b.second];
      if (ta != tb) return ta < tb;
      return rank(a) < rank(b);
    });
    Events ret;
    for (const auto& [from, k] : order) {
      ret.time.push_back(from->time[k]);
      ret.type.push_back(from->type[k]);
      ret.target.push_back(from->target[k]);
      ret.target_index.push_back(from->target_index[k]);
      ret.params.push_back(from->params[k]);
    }
    return ret;
  }

  // A trajectory's residents run again from recipe `r` to `end`, keeping the
  // field they make.
  runner_type run_again(const trajectory_recipe& r, double end) const {
    std::vector<birth_rate_curve_type> made;
    parameters_type p = trajectory_parameters(r, r.t0 + max_age, made);
    p.max_patch_lifetime = end;
    for (std::vector<double>& times : p.node_schedule_times) {
      times.erase(std::remove_if(times.begin(), times.end(),
                                 [&](double t) { return !(t < end); }),
                  times.end());
    }
    runner_type ret(p, environment, trajectory_events(r.t0, end, r.outcome),
                    control);
    ret.threads = threads;
    ret.check_initial_state = !r.state.has_value();
    ret.keep_states = true;
    ret.run();
    return ret;
  }

  const trajectory_recipe& recipe_at(util::index k) const {
    const size_t i = k.check_bounds(past.size() + 1);
    return i < past.size() ? past[i] : current;
  }

  // What a start point made from census row `k` resumes from: the fork state
  // kept there, or the patch as it stands at the current row.
  fork_state state_at(size_t k) const {
    if (k < forks_.size()) {
      return forks_[k];
    }
    if (k + 1 == n_rows) {
      return fork_of(runner().r_patch());
    }
    util::stop("LandscapePatchRunner: census row " + util::to_string(static_cast<int>(k + 1)) +
               " keeps no state; set `keep_states` to make start points at any row");
    return fork_state();
  }

  // A recipe resuming from census row `k` (0-based) of the current
  // trajectory: the state there, and the birth rate its cohorts were born
  // under.
  trajectory_recipe resumed_at(size_t k) const {
    trajectory_recipe r;
    r.state = state_at(k);
    r.t0 = r.state->time;
    r.history = birth_rate_history(r.t0);
    return r;
  }

  static fork_state fork_of(const patch_type& patch) {
    fork_state s;
    s.time = patch.time();
    s.ode_state = odelia::ode::r_ode_state(patch);
    for (size_t i = 0; i < patch.size(); ++i) {
      const auto& species = patch.at_species(i);
      s.n.push_back(species.size());
      s.node_times.push_back(species.node_times());
      s.patch_density.push_back(species.r_patch_densities());
      s.pr_patch_survival.push_back(species.r_pr_patch_survival_at_birth());
    }
    return s;
  }

  // Per species, the birth rate the current trajectory's cohorts were born
  // under up to `time`, as a curve.
  std::vector<birth_rate_curve_type> birth_rate_history(double time) const {
    std::vector<birth_rate_curve_type> ret;
    for (size_t i = 0; i < n_species(); ++i) {
      ret.push_back(landscape_patch_runner::curve_up_to(curves[i], time));
    }
    return ret;
  }

  // The seed that has arrived on the current trajectory, per species, from
  // its start to where it stands: its curve's integral.
  std::vector<double> trajectory_arrived() const {
    const double now = r_time();
    std::vector<double> ret(n_species());
    for (size_t i = 0; i < n_species(); ++i) {
      ret[i] = curves[i].integral(t0_, now);
    }
    return ret;
  }

  size_t census_columns() const { return columns_.size(); }

  // The current trajectory run on to `t`, a schedule entry, and its census
  // recorded there.
  void step_to(double t) {
    runner().run_to(t);
    if (!util::identical(runner().time(), t)) {
      util::stop("LandscapePatchRunner: the runner stopped at t = " +
                 util::format_double(runner().time()) + " on its way to the "
                 "entry at t = " + util::format_double(t));
    }
    record();
  }

  // The census at the entry the runner stands at, as the next row. The store
  // is carried from the row before over the seed produced between them; the
  // density is the stand census's reduction of a metric of one. With
  // `keep_states` the state there is kept.
  void record() {
    const runner_type& r = runner();
    const patch_type& patch = r.r_patch();
    const double time = r.time();
    const size_t n = n_species();
    const size_t nc = census_columns();
    const std::vector<double> state = census_state(patch, offspring0);
    // census_state() is the tallest plant, the metrics, then a block per
    // species: tallest plant, density, seed produced, and the species' terms of
    // the metrics. The store goes in after the first three of each block.
    const size_t m = metric_names_.size();
    const size_t head = 1 + m;
    const size_t block = 3 + m;
    if (n_rows > 0) {
      const double* before = &census_[(n_rows - 1) * nc];
      for (size_t i = 0; i < n; ++i) {
        store_[i] = landscape_patch_runner::store_after(
          store_[i], state[head + block * i + 2] - before[offspring_column(i)],
          time - before[0], dispersed[i], store_lifetime[i]);
      }
    }
    census_.push_back(time);
    census_.push_back(time - t0_);
    census_.insert(census_.end(), state.begin(), state.begin() + head);
    for (size_t i = 0; i < n; ++i) {
      const auto species = state.begin() + head + block * i;
      census_.insert(census_.end(), species, species + 3);
      census_.push_back(store_[i]);
      census_.insert(census_.end(), species + 3, species + block);
    }
    if (keep_states) {
      forks_.push_back(fork_of(patch));
      forks_.back().time = time;
    }
    ++n_rows;
  }

  parameters_type base;
  environment_type environment;
  Events actions;
  Control control;
  std::vector<double> dispersed;
  std::vector<double> store_lifetime;
  std::vector<double> release_period;
  double ramp_width;
  double time_tolerance;
  double max_age = 0.0;
  std::vector<std::vector<double>> schedule;
  std::vector<std::string> columns_;
  std::vector<std::string> metric_names_;

  std::optional<runner_type> runner_;
  trajectory_recipe current;
  std::vector<trajectory_recipe> past;
  double t0_ = 0.0;
  double horizon_ = 0.0;
  std::vector<birth_rate_curve_type> curves;
  std::vector<double> entries_;
  std::vector<double> decisions_;
  std::vector<double> offspring0;
  std::vector<double> store_;
  std::vector<double> produced_;
  std::vector<double> arrived_;
  // Row-major, census_columns() to a row.
  std::vector<double> census_;
  std::vector<fork_state> forks_;
  size_t n_rows = 0;
  // The last invasion's runner, which the invasion of a trajectory resumed
  // from a state carries on from.
  std::optional<runner_type> invaded_;
  size_t invaded_index_ = 0;
};

template <typename T, typename E>
Rcpp::NumericMatrix LandscapePatchRunner<T, E>::invade(util::index k, double end,
                                                       parameters_type p,
                                                       std::vector<double> times) {
  const size_t i = k.check_bounds(past.size() + 1);
  const trajectory_recipe& r = recipe_at(k);
  std::optional<fork_state> from;
  if (r.state) {
    if (!invaded_ || invaded_index_ + 1 != i ||
        std::abs(invaded_->r_patch().time() - r.t0) > time_tolerance) {
      util::stop("LandscapePatchRunner: trajectory " +
                 util::to_string(static_cast<int>(i + 1)) +
                 " resumes from a state, so its invaders resume from the "
                 "invasion of the trajectory before it, run to t = " +
                 util::to_string(r.t0));
    }
    from = fork_of(invaded_->r_patch());
  }
  if (!std::is_sorted(times.begin(), times.end()) ||
      std::any_of(times.begin(), times.end(),
                  [&](double t) { return !(t > r.t0 && t <= end); })) {
    util::stop("LandscapePatchRunner: the invaders' times are increasing, "
               "after the trajectory's start and at most its end");
  }
  runner_type runner = run_again(r, end);
  if (from) {
    seat_state(p, *from);
    runner.invaders_from_state = true;
    runner.check_initial_state = false;
  }
  p.initial_time = r.t0;
  p.max_patch_lifetime = end;
  std::vector<double> all;
  for (const std::vector<double>& t : runner.r_parameters().node_schedule_times) {
    all.insert(all.end(), t.begin(), t.end());
  }
  const size_t m = p.strategies.size();
  p.node_schedule_times.assign(m, util::sorted_unique(all));
  runner.run_mutant(p);
  runner.reset();
  runner.run_to(r.t0);
  const std::vector<double> first = offspring_now(runner.r_patch());
  Rcpp::NumericMatrix ret(static_cast<int>(times.size()), static_cast<int>(m));
  for (size_t x = 0; x < times.size(); ++x) {
    runner.run_to(times[x]);
    if (std::abs(runner.time() - times[x]) > time_tolerance) {
      util::stop("LandscapePatchRunner: the invaders' run has no entry at t = " +
                 util::to_string(times[x]));
    }
    const std::vector<double> now = offspring_now(runner.r_patch());
    for (size_t i = 0; i < m; ++i) {
      ret(static_cast<int>(x), static_cast<int>(i)) = now[i] - first[i];
    }
  }
  invaded_ = std::move(runner);
  invaded_index_ = i;
  return ret;
}

template <typename T, typename E>
void LandscapePatchRunner<T, E>::start_together(Rcpp::List patch_runners, Rcpp::List from,
                                       std::vector<int> rows,
                                       std::vector<Events> outcomes,
                                       std::vector<std::vector<double>> store,
                                       std::vector<std::vector<double>> release,
                                       std::vector<std::vector<double>> birth_rate,
                                       std::vector<std::vector<double>> draws,
                                       std::vector<std::string> transition,
                                       std::vector<double> t0) {
  const size_t n = static_cast<size_t>(patch_runners.size());
  for (size_t size : {static_cast<size_t>(from.size()), rows.size(), outcomes.size(),
                      store.size(), release.size(), birth_rate.size(), draws.size(),
                      transition.size(), t0.size()}) {
    util::check_length(size, n);
  }
  // Every R object is read here, on R's thread, and every start point's
  // state and history taken, before any patch runner is built.
  const std::vector<LandscapePatchRunner*> ptrs = patch_runners_of(patch_runners, "start_together");
  std::vector<trajectory_recipe> recipes(n);
  for (size_t j = 0; j < n; ++j) {
    trajectory_recipe& r = recipes[j];
    const SEXP source = from[static_cast<R_xlen_t>(j)];
    if (Rf_isNull(source)) {
      r.t0 = t0[j];
    } else {
      const LandscapePatchRunner& s = patch_runner_at(source);
      if (rows[j] < 1) {
        util::stop("start_together: " + patch_runner_name(j) + "'s row must be 1 or more");
      }
      r = s.resumed_at(util::index(static_cast<size_t>(rows[j] - 1)).check_bounds(s.n_rows));
      r.outcome = outcomes[j];
    }
    r.store = store[j];
    r.release = release[j];
    r.birth_rate = birth_rate[j];
    r.draws = draws[j];
    r.transition = transition[j];
  }
  for (size_t j = 0; j < n; ++j) {
    try {
      ptrs[j]->begin(std::move(recipes[j]));
    } catch (const std::exception& e) {
      util::stop("start_together: " + patch_runner_name(j) + ": " + e.what());
    }
  }
}

template <typename T, typename E>
void LandscapePatchRunner<T, E>::advance_each(Rcpp::List patch_runners, std::vector<double> to) {
  const size_t n = static_cast<size_t>(patch_runners.size());
  util::check_length(to.size(), n);
  const std::vector<LandscapePatchRunner*> ptrs = patch_runners_of(patch_runners, "advance_each");
  for (size_t j = 0; j < n; ++j) {
    LandscapePatchRunner& e = *ptrs[j];
    try {
      const std::string status = e.advance(to[j], true);
      if (status != "arrived") {
        util::stop("it stopped at t = " + util::format_double(e.r_time()) +
                   " (" + status + ") on its way to t = " +
                   util::format_double(to[j]));
      }
    } catch (const std::exception& ex) {
      util::stop("advance_each: " + patch_runner_name(j) + ": " + ex.what());
    }
  }
}

}  // namespace plant

#endif
