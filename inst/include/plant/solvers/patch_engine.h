// -*-c++-*-
#ifndef PLANT_PLANT_PATCH_ENGINE_H_
#define PLANT_PLANT_PATCH_ENGINE_H_

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <string>
#include <vector>
#include <odelia/ode_interface.hpp>
#include <plant/gradients/census.h>
#include <plant/parallel.h>
#include <plant/solvers/deterministic_patch_runner.h>
#include <plant/solvers/events.h>

namespace plant {
namespace RcppR6 {
template <typename T> class RcppR6;
}

namespace patch_engine {

// A seed rain over calendar time, as the knots of a piecewise-linear curve.
struct rain_curve {
  std::vector<double> x;
  std::vector<double> y;
};

// The curve's value at `v`, between knots linearly and constant beyond its
// ends, as R's approx(rule = 2, ties = "ordered") reads it.
inline double curve_value(const rain_curve& c, double v) {
  const std::vector<double>& x = c.x;
  const std::vector<double>& y = c.y;
  if (x.size() < 2) {
    util::stop("A seed-rain curve needs at least two knots");
  }
  size_t i = 0, j = x.size() - 1;
  if (v < x[i]) return y[i];
  if (v > x[j]) return y[j];
  while (i + 1 < j) {
    const size_t ij = (i + j) / 2;
    if (v < x[ij]) j = ij; else i = ij;
  }
  if (v == x[j]) return y[j];
  if (v == x[i]) return y[i];
  return y[i] + (y[j] - y[i]) * ((v - x[i]) / (x[j] - x[i]));
}

// The curve's integral from `from` to `to`, the seed that arrived, by the
// trapezium on its knots; summed in long double, as R's sum() is.
inline double curve_integral(const rain_curve& c, double from, double to) {
  if (!(to > from)) {
    return 0.0;
  }
  std::vector<double> x = {from};
  for (double k : c.x) {
    if (k > from && k < to) x.push_back(k);
  }
  x.push_back(to);
  long double total = 0.0;
  double before = curve_value(c, x[0]);
  for (size_t k = 1; k < x.size(); ++k) {
    const double after = curve_value(c, x[k]);
    total += (x[k] - x[k - 1]) * (before + after) / 2;
    before = after;
  }
  return static_cast<double>(total);
}

// The curve up to `time`, as the history a trajectory resumed there is
// scored by.
inline rain_curve curve_history(const rain_curve& c, double time) {
  rain_curve ret;
  for (size_t k = 0; k < c.x.size(); ++k) {
    if (c.x[k] < time) {
      ret.x.push_back(c.x[k]);
      ret.y.push_back(c.y[k]);
    }
  }
  ret.x.push_back(time);
  ret.y.push_back(curve_value(c, time));
  return ret;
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

// The store at each of `time`, from `start` at the first, with `produced`
// the seed output since the first: store_after() from each time to the next.
inline std::vector<double> store_along(const std::vector<double>& time,
                                       const std::vector<double>& produced,
                                       double start, double dispersed,
                                       double lifetime) {
  std::vector<double> ret(time.size(), start);
  for (size_t r = 1; r < time.size(); ++r) {
    ret[r] = store_after(ret[r - 1], produced[r] - produced[r - 1],
                         time[r] - time[r - 1], dispersed, lifetime);
  }
  return ret;
}

inline std::vector<double> sorted_unique(std::vector<double> x) {
  std::sort(x.begin(), x.end());
  x.erase(std::unique(x.begin(), x.end()), x.end());
  return x;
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
struct recipe {
  double t0 = 0.0;
  std::optional<fork_state> state;
  Events outcome;
  std::vector<double> store;
  std::vector<double> release;
  std::vector<double> rain;
  // Per species, the seed rain the state's cohorts were born under, and of
  // it the dispersed rain and the releases.
  std::vector<rain_curve> history;
  std::vector<rain_curve> rain_only_history;
  std::vector<rain_curve> release_only_history;
  std::vector<double> draws;
  std::vector<double> stops;
  std::string transition;
  double end = std::numeric_limits<double>::quiet_NaN();
  bool extended = false;
};

}  // namespace patch_engine

// One patch of the landscape's solvers, finite patches and the trajectory
// graph: a sequence of trajectories, each a DeterministicPatchRunner on
// calendar time that this engine builds from a recipe (its start point, seed
// rain and drawn times) and owns, and the patch census at each schedule entry
// a trajectory reaches. The runner is driven through its public interface
// only. The engine steps a trajectory and stops wherever R must act: at a
// decision time (a drawn transition time, which R decides), at the
// trajectory's end, or where it was asked to go. Transition times are drawn
// in R, and the release a start point carries is the solver's to set.
//
// A census row is the patch on arrival at an entry, before that instant's
// actions: time; age, the time since the trajectory's start; the tallest
// plant; the model's census metrics where it declares them; and per species
// its tallest plant, its density (individuals per unit area), the seed it
// has produced since the start, its store, and its share of each census
// metric, the terms the patch's metric sums.
template <typename T, typename E>
class PatchEngine {
public:
  typedef DeterministicPatchRunner<T, E>            runner_type;
  typedef typename runner_type::parameters_type     parameters_type;
  typedef typename runner_type::patch_type          patch_type;
  typedef E                                         environment_type;
  typedef patch_engine::rain_curve                  rain_curve;
  typedef patch_engine::fork_state                  fork_state;
  typedef patch_engine::recipe                      recipe;

  // The scenario every trajectory runs (its parameters, with the schedule in
  // patch age, the environment, the actions at fixed times and the control),
  // and per species the share of seed output dispersed, the mean life of the
  // seed kept in the store and the period over which a released store
  // arrives. `rain_edge` is the width of the ramp by which the seed rain
  // steps where a trajectory needs it to, and `time_tolerance` how close a
  // schedule time may lie to a stop before the stop replaces it.
  PatchEngine(parameters_type p, environment_type e, Events actions, Control c,
              std::vector<double> dispersed, std::vector<double> store_lifetime,
              std::vector<double> release_period, double rain_edge,
              double time_tolerance)
    : base(p), environment(e), actions(actions), control(c),
      dispersed(dispersed), store_lifetime(store_lifetime),
      release_period(release_period), rain_edge(rain_edge),
      time_tolerance(time_tolerance), trade_off(base.hyperpar) {
    // The runners are built without the trade-off closure, which no run
    // reads, so that building, copying or destroying one never calls R; the
    // copies handed to R get it back.
    base.hyperpar = R_NilValue;
    if (base.fitness_weighting != "none") {
      util::stop("PatchEngine: the scenario's fitness weighting must be \"none\"");
    }
    const size_t n = base.strategies.size();
    if (dispersed.size() != n || store_lifetime.size() != n ||
        release_period.size() != n) {
      util::stop("PatchEngine: one share dispersed, one store lifetime and one "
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
  bool collect = false;
  // Whether each runner keeps a copy of its patch at every step, for a
  // result's recorded steps.
  bool steps = false;
  // The threads that rate one trajectory's cohorts.
  int threads = 1;

  // A trajectory begun at `t0` from bare ground, with the store it starts
  // with, the seed released into it, its seed rain, its drawn transition times
  // and the transition that made it.
  void start(double t0, std::vector<double> store, std::vector<double> release,
             std::vector<double> rain, std::vector<double> draws,
             std::string transition) {
    recipe r;
    r.t0 = t0;
    r.store = store;
    r.release = release;
    r.rain = rain;
    r.draws = draws;
    r.transition = transition;
    begin(std::move(r));
  }

  // A trajectory begun from census row `row` of `source`'s current
  // trajectory (this engine's own included), with `outcome` applied at its
  // first instant: the state there, and the seed rain its cohorts were born
  // under.
  void start_from(SEXP from, util::index row, Events outcome,
                  std::vector<double> store, std::vector<double> release,
                  std::vector<double> rain, std::vector<double> draws,
                  std::string transition) {
    const PatchEngine& source = engine_at(from);
    recipe r = source.resumed_at(row.check_bounds(source.n_rows));
    r.outcome = outcome;
    r.store = store;
    r.release = release;
    r.rain = rain;
    r.draws = draws;
    r.transition = transition;
    begin(std::move(r));
  }

  // Every trajectory, census row and kept state freed, leaving the engine as
  // it was built, for one nothing will read again: R frees an engine only
  // when its collector runs, which the size of an engine does not prompt.
  void discard() {
    runner_.reset();
    ridden.reset();
    ridden_curves = {};
    ridden_releases = {};
    current = recipe();
    past = {};
    curves = {};
    entries_ = {};
    decisions_ = {};
    segment_to = {};
    segment_rate = {};
    rain_curves = {};
    release_curves = {};
    segment_rain = {};
    segment_release = {};
    census_ = {};
    forks_ = {};
    attribution_ = {};
    n_rows = 0;
  }

  // The times at which the engine stops and hands the patch to R.
  void set_decisions(std::vector<double> times) {
    decisions_ = patch_engine::sorted_unique(times);
  }

  // The current trajectory stepped on to `to`, its census recorded at every
  // schedule entry (`every_entry`) or only where it stops. It stops early, at
  // a decision time ("due") or at the trajectory's end ("complete"), and
  // otherwise arrives at `to` ("arrived"). Where it stops only, each stop is
  // the next decision time, the trajectory's end, or `to`.
  std::string advance(double to, bool every_entry) {
    return advance_on(to, every_entry, false);
  }

  // advance(), each step run as on a thread that is not R's where
  // `off_main_thread`.
  std::string advance_on(double to, bool every_entry, bool off_main_thread) {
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
      step_to(e, off_main_thread);
      if (std::binary_search(decisions_.begin(), decisions_.end(), e)) {
        return "due";
      }
    }
    return "arrived";
  }

  // The dispersed seed rain set over the stretch from where the patch stands
  // to `to`: every species is introduced at each knot the stretch adds, and
  // the rate over the stretch a knot closes is the rain, plus the trajectory's
  // release while it lasts. The knots are `times`, `to`, the end of the
  // release, and one rain_edge after where the patch stands, so that a step in
  // the rain spreads over that width; a knot at or past the end is not added,
  // and the last rate holds on to it.
  void extend(double to, std::vector<double> rain, std::vector<double> times) {
    util::check_length(rain.size(), n_species());
    const size_t n = n_species();
    const double now = r_time();
    current.rain = rain;
    current.extended = true;
    std::vector<double> knots{now + rain_edge};
    for (size_t i = 0; i < n; ++i) {
      knots.push_back(t0_ + release_period[i]);
    }
    knots.insert(knots.end(), times.begin(), times.end());
    knots.push_back(to);
    knots.erase(std::remove_if(knots.begin(), knots.end(), [&](double k) {
      return !(k > now && k < horizon_);
    }), knots.end());
    knots = patch_engine::sorted_unique(knots);
    if (knots.empty()) {
      return;
    }
    std::vector<std::vector<double>> rates(n, std::vector<double>(knots.size()));
    for (size_t i = 0; i < n; ++i) {
      const double release_end = t0_ + release_period[i];
      const double release_rate = current.release[i] / release_period[i];
      for (size_t k = 0; k < knots.size(); ++k) {
        rates[i][k] = rain[i] + (knots[k] <= release_end ? release_rate : 0.0);
      }
    }
    runner().extend(knots, rates);
    // The segments as the runner holds them: where the last rate has held
    // since its end, it holds on up to now.
    if (segment_to.empty()) {
      segment_from = now;
    } else if (segment_to.back() < now) {
      segment_to.push_back(now);
      segment_rate.push_back(segment_rate.back());
      segment_rain.push_back(segment_rain.back());
      segment_release.push_back(segment_release.back());
    }
    for (size_t k = 0; k < knots.size(); ++k) {
      segment_to.push_back(knots[k]);
      std::vector<double> row(n), released(n);
      for (size_t i = 0; i < n; ++i) {
        row[i] = rates[i][k];
        released[i] = knots[k] <= t0_ + release_period[i] ?
          current.release[i] / release_period[i] : 0.0;
      }
      segment_rate.push_back(row);
      segment_rain.push_back(rain);
      segment_release.push_back(released);
    }
    entries_.insert(entries_.end(), knots.begin(), knots.end());
    entries_ = patch_engine::sorted_unique(entries_);
  }

  // Every species' ends of the ramp by which a release into a trajectory
  // begun at `t0` would step down to the rain, sorted.
  std::vector<double> release_ramp_ends(double t0) const {
    std::vector<double> ret;
    for (double period : release_period) {
      const auto [before, after] = ramp_ends(t0, period);
      ret.push_back(before);
      ret.push_back(after);
    }
    return patch_engine::sorted_unique(ret);
  }

  // At every census row from here on, each species' seed output split by the
  // arrival it came from: the dispersed rain, then the release into this
  // trajectory and into each trajectory whose cohorts it inherits, the k-th
  // started at `t0s[k]` (latest first).
  void attribute(std::vector<double> t0s) {
    lineage_t0 = t0s;
    attributing = true;
  }

  // The engines listed, all of this model and none twice, taken to `time`
  // together: each first given the seed rain rain[j] over the stretch to
  // `time` (extend(), with times[j]), unless `rain` is empty;
  // then each that has no decision time ahead up to `time` and a trajectory
  // that reaches it, run on to `time`, which must be a schedule entry ahead
  // of it, and its census recorded there. On more than one patch thread each
  // engine's extension, run and census are on one thread with its cohorts in
  // the plain loop; the result is the same, bit for bit, for every thread
  // count. Below -1 the engines are dealt over that many slots on R's
  // thread, the last first. A failure names the lowest-numbered engine that
  // failed. Returns `advanced`, which ran, and `rows`, each one's census row
  // at `time`, named (NULL where it did not run).
  Rcpp::List advance_together(Rcpp::List engines, double time, Rcpp::List rain,
                              Rcpp::List times, int patch_threads);

  // The seed account of each engine listed, all of this model: `time`,
  // `complete`, and per species (one row per engine) `produced`, `arrived`
  // and `store`, as r_seed_account() gives them.
  Rcpp::List seed_accounts(Rcpp::List engines);

  // Trajectories begun on the engines listed, all of this model and none
  // twice: the j-th from census row rows[j] of engine from[j] with
  // outcomes[j] at its first instant, or where from[j] is NULL from bare
  // ground at t0[j]; with its store, release, rain, drawn times and the
  // transition that made it, as start() and start_from() take them. The
  // states and histories they start from are read first, on R's thread; on
  // more than one patch thread each engine's runner is then built, seated
  // and censused on one thread, and the result is the same, bit for bit, for
  // every thread count. A failure names the lowest-numbered engine that
  // failed.
  void start_together(Rcpp::List engines, Rcpp::List from, std::vector<int> rows,
                      std::vector<Events> outcomes,
                      std::vector<std::vector<double>> store,
                      std::vector<std::vector<double>> release,
                      std::vector<std::vector<double>> rain,
                      std::vector<std::vector<double>> draws,
                      std::vector<std::string> transition,
                      std::vector<double> t0, int patch_threads);

  // The engines listed, all of this model and none twice, each stepped on to
  // its own time to[j] with its census recorded at every schedule entry, as
  // advance(to[j], true) steps it, and arriving there: none may meet a
  // decision time or its trajectory's end on the way. On more than one patch
  // thread each engine runs on one thread with its cohorts in the plain loop;
  // the result is the same, bit for bit, for every thread count. A failure
  // names the lowest-numbered engine that failed.
  void advance_each(Rcpp::List engines, std::vector<double> to,
                    int patch_threads);

  // Trajectory `k` (1-based, over the past ones and then the current one)
  // run again from its recipe to `end`, keeping its states: bit for bit the
  // run the patch had, up to `end`.
  runner_type replay(util::index k, double end) {
    runner_type ret = run_again(recipe_at(k), end);
    ret.set_hyperpar(trade_off);
    return ret;
  }

  // Invaders `p` carried through trajectory `k` up to `end`, in the field its
  // residents make, which they do not move. Their seed rain is `rates` plus
  // `release` over the release period, and their store starts at `store`
  // and follows `dispersed` and `lifetime`. With `resumed` they start from
  // where the last ride left them, and are scored by the rain they were born
  // under. Returns, at each of `times`, their seed produced since the
  // trajectory's start, the seed that arrived and the store held; and at
  // every entry, its time (`entries`) and per species the seed produced
  // since the start (`produced_at_entries`) and the split of their seed
  // output by arrival (`split`), as attribute() gives it, for trajectories
  // inherited begun at `lineage` (latest first).
  Rcpp::List ride(util::index k, double end, parameters_type p,
                  std::vector<double> rates, std::vector<double> release,
                  std::vector<double> store, bool resumed,
                  std::vector<double> times, std::vector<double> dispersed,
                  std::vector<double> lifetime,
                  std::vector<double> release_period,
                  std::vector<double> lineage);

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
  // area: `produced` since the patch started, `arrived` (the dispersed rain
  // and releases from its store) and the `store` held.
  Rcpp::List r_seed_account() const {
    const std::vector<std::vector<double>> a = account();
    return Rcpp::List::create(Rcpp::_["time"] = r_time(),
                              Rcpp::_["produced"] = a[0],
                              Rcpp::_["arrived"] = a[1],
                              Rcpp::_["store"] = a[2]);
  }
  // Each trajectory the patch has had and the one it is on: when it started,
  // when it ended (NA for the current one), the transition that made it, and
  // whether it resumed from a state.
  Rcpp::List r_recipes() const {
    const size_t n = past.size() + 1;
    std::vector<double> t0(n), end(n);
    std::vector<std::string> transition(n);
    std::vector<bool> resumed(n);
    for (size_t k = 0; k < n; ++k) {
      const recipe& r = k < past.size() ? past[k] : current;
      t0[k] = r.t0;
      end[k] = k < past.size() ? r.end : NA_REAL;
      transition[k] = r.transition;
      resumed[k] = r.state.has_value();
    }
    Rcpp::CharacterVector made(transition.begin(), transition.end());
    for (size_t k = 0; k < n; ++k) {
      if (transition[k].empty()) made[k] = NA_STRING;
    }
    return Rcpp::List::create(Rcpp::_["t0"] = t0, Rcpp::_["end"] = end,
                              Rcpp::_["transition"] = made,
                              Rcpp::_["resumed"] = resumed);
  }
  // Every recipe the patch has had, as plain data that survives saveRDS():
  // what load_recipes() takes.
  Rcpp::List r_recipes_data() const {
    const size_t n = past.size() + (runner_ || loaded ? 1 : 0);
    Rcpp::List ret(n);
    for (size_t k = 0; k < n; ++k) {
      const recipe& r = k < past.size() ? past[k] : current;
      Rcpp::List history(r.history.size());
      for (size_t i = 0; i < r.history.size(); ++i) {
        history[i] = Rcpp::List::create(Rcpp::_["x"] = r.history[i].x,
                                        Rcpp::_["y"] = r.history[i].y);
      }
      SEXP state = R_NilValue;
      if (r.state) {
        state = Rcpp::List::create(
          Rcpp::_["time"] = r.state->time,
          Rcpp::_["ode_state"] = r.state->ode_state,
          Rcpp::_["n"] = r.state->n,
          Rcpp::_["node_times"] = r.state->node_times,
          Rcpp::_["patch_density"] = r.state->patch_density,
          Rcpp::_["pr_patch_survival"] = r.state->pr_patch_survival);
      }
      Rcpp::List outcome = Rcpp::List::create(
        Rcpp::_["time"] = r.outcome.time, Rcpp::_["type"] = r.outcome.type,
        Rcpp::_["target"] = r.outcome.target,
        Rcpp::_["target_index"] = r.outcome.target_index,
        Rcpp::_["params"] = r.outcome.params);
      Rcpp::List one = Rcpp::List::create(
        Rcpp::_["t0"] = r.t0, Rcpp::_["end"] = r.end,
        Rcpp::_["transition"] = r.transition, Rcpp::_["extended"] = r.extended,
        Rcpp::_["store"] = r.store, Rcpp::_["release"] = r.release,
        Rcpp::_["rain"] = r.rain, Rcpp::_["draws"] = r.draws,
        Rcpp::_["stops"] = r.stops);
      one["outcome"] = outcome;
      one["history"] = history;
      one["state"] = state;
      ret[k] = one;
    }
    return ret;
  }

  // The recipes of a patch's trajectories, from r_recipes_data(), so that
  // its trajectories can be run again (replay(), ride()) by an engine that
  // did not run them.
  void load_recipes(Rcpp::List data) {
    if (data.size() == 0) {
      util::stop("PatchEngine: no recipes to load");
    }
    std::vector<recipe> recipes;
    for (R_xlen_t k = 0; k < data.size(); ++k) {
      const Rcpp::List one = data[k];
      recipe r;
      r.t0 = Rcpp::as<double>(one["t0"]);
      r.end = Rcpp::as<double>(one["end"]);
      r.transition = Rcpp::as<std::string>(one["transition"]);
      r.extended = Rcpp::as<bool>(one["extended"]);
      r.store = Rcpp::as<std::vector<double>>(one["store"]);
      r.release = Rcpp::as<std::vector<double>>(one["release"]);
      r.rain = Rcpp::as<std::vector<double>>(one["rain"]);
      r.draws = Rcpp::as<std::vector<double>>(one["draws"]);
      r.stops = Rcpp::as<std::vector<double>>(one["stops"]);
      const Rcpp::List outcome = one["outcome"];
      r.outcome.time = Rcpp::as<std::vector<double>>(outcome["time"]);
      r.outcome.type = Rcpp::as<std::vector<std::string>>(outcome["type"]);
      r.outcome.target = Rcpp::as<std::vector<std::string>>(outcome["target"]);
      r.outcome.target_index = Rcpp::as<std::vector<size_t>>(outcome["target_index"]);
      r.outcome.params = Rcpp::as<std::vector<std::vector<double>>>(outcome["params"]);
      const Rcpp::List history = one["history"];
      for (R_xlen_t i = 0; i < history.size(); ++i) {
        const Rcpp::List c = history[i];
        r.history.push_back(rain_curve{Rcpp::as<std::vector<double>>(c["x"]),
                                       Rcpp::as<std::vector<double>>(c["y"])});
      }
      if (!Rf_isNull(one["state"])) {
        const Rcpp::List st = one["state"];
        fork_state f;
        f.time = Rcpp::as<double>(st["time"]);
        f.ode_state = Rcpp::as<std::vector<double>>(st["ode_state"]);
        f.n = Rcpp::as<std::vector<size_t>>(st["n"]);
        f.node_times = Rcpp::as<std::vector<std::vector<double>>>(st["node_times"]);
        f.patch_density = Rcpp::as<std::vector<std::vector<double>>>(st["patch_density"]);
        f.pr_patch_survival =
          Rcpp::as<std::vector<std::vector<double>>>(st["pr_patch_survival"]);
        r.state = f;
      }
      recipes.push_back(std::move(r));
    }
    current = std::move(recipes.back());
    recipes.pop_back();
    past = std::move(recipes);
    loaded = true;
  }

  // What extend() appended to the current trajectory: `from`, each segment's
  // end `to`, and its `rate`, one row per segment and one column per species;
  // NULL before any extension.
  SEXP r_segments() const {
    if (segment_to.empty()) {
      return R_NilValue;
    }
    Rcpp::NumericMatrix rate(static_cast<int>(segment_to.size()),
                             static_cast<int>(n_species()));
    for (size_t k = 0; k < segment_to.size(); ++k) {
      for (size_t i = 0; i < n_species(); ++i) {
        rate(k, i) = segment_rate[k][i];
      }
    }
    return Rcpp::List::create(Rcpp::_["from"] = segment_from,
                              Rcpp::_["to"] = segment_to,
                              Rcpp::_["rate"] = rate);
  }
  // Per species, the split seed output at each census row: a column for the
  // rain, then one for the release into this trajectory and into each it
  // inherits from; empty unless attribute() was called.
  Rcpp::List r_attribution() const {
    Rcpp::List ret(n_species());
    if (!attributing) {
      return ret;
    }
    const size_t width = lineage_t0.size() + 2;
    for (size_t i = 0; i < n_species(); ++i) {
      Rcpp::NumericMatrix m(static_cast<int>(n_rows), static_cast<int>(width));
      for (size_t r = 0; r < n_rows; ++r) {
        for (size_t c = 0; c < width; ++c) {
          m(r, c) = attribution_[r][i][c];
        }
      }
      ret[i] = m;
    }
    return ret;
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
    ret.set_hyperpar(trade_off);
    return ret;
  }
  // The runner of the last ride, copied, as the invaders' run.
  runner_type r_ride_runner() const {
    if (!ridden) {
      util::stop("PatchEngine: no invaders have ridden this patch");
    }
    return *ridden;
  }
  const patch_type& r_patch() const { return runner().r_patch(); }
  parameters_type r_parameters() const {
    parameters_type p = runner().r_parameters();
    p.hyperpar = trade_off;
    return p;
  }
  EventLog r_event_log() const { return runner().r_event_log(); }
  Rcpp::List r_birth_rate_appended() const {
    return runner().r_birth_rate_appended();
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

  // The engines an R list holds, each once; `entry` names the caller.
  static std::string engine_name(size_t j) {
    return "engine " + util::to_string(static_cast<int>(j + 1));
  }

  // The engine an R handle holds.
  static PatchEngine& engine_at(SEXP x) {
    return *Rcpp::as<plant::RcppR6::RcppR6<PatchEngine>>(x);
  }

  static std::vector<PatchEngine*> engines_of(Rcpp::List engines,
                                              const std::string& entry) {
    std::vector<PatchEngine*> ptrs;
    ptrs.reserve(engines.size());
    for (R_xlen_t j = 0; j < engines.size(); ++j) {
      PatchEngine* const p = &engine_at(engines[j]);
      const auto seen = std::find(ptrs.begin(), ptrs.end(), p);
      if (seen != ptrs.end()) {
        util::stop(entry + ": " + engine_name(static_cast<size_t>(j)) + " is " +
                   engine_name(static_cast<size_t>(seen - ptrs.begin())) + " again, and "
                   "an engine is taken once");
      }
      ptrs.push_back(p);
    }
    return ptrs;
  }

  runner_type& runner() {
    if (!runner_) {
      util::stop("PatchEngine: no trajectory has started");
    }
    return *runner_;
  }
  const runner_type& runner() const {
    if (!runner_) {
      util::stop("PatchEngine: no trajectory has started");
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
  void begin(recipe r, bool off_main_thread = false) {
    const size_t n = n_species();
    util::check_length(r.store.size(), n);
    util::check_length(r.release.size(), n);
    util::check_length(r.rain.size(), n);
    if (runner_) {
      const std::vector<std::vector<double>> a = account();
      produced_ = a[0];
      arrived_ = a[1];
      current.end = r_time();
      past.push_back(std::move(current));
    }
    r.stops = stops;
    const double horizon = r.t0 + max_age;
    std::vector<rain_curve> made;
    parameters_type p = trajectory_parameters(r, horizon, made);
    runner_.emplace(p, environment,
                    trajectory_events(r.t0, horizon, r.outcome), control);
    runner_->collect = steps;
    runner_->threads = threads;
    runner_->check_initial_state = !r.state.has_value();
    // Begins the run, which seats the start point's state, without a step.
    if (off_main_thread) {
      const std::string why = runner_->run_to_off_main_thread(r.t0);
      if (!why.empty()) {
        util::stop(why);
      }
    } else {
      runner_->run_to(r.t0);
    }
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
    entries = patch_engine::sorted_unique(entries);
    entries.erase(std::remove_if(entries.begin(), entries.end(),
                                 [&](double t) { return t < r.t0; }),
                  entries.end());
    entries_ = entries;
    set_decisions(r.draws);
    segment_from = std::numeric_limits<double>::quiet_NaN();
    segment_to.clear();
    segment_rate.clear();
    segment_rain.clear();
    segment_release.clear();
    rain_curves.clear();
    release_curves.clear();
    for (size_t i = 0; i < n; ++i) {
      std::vector<double> knots;
      rain_curves.push_back(seed_rain_curve(
        r.t0, horizon, r.rain[i], 0.0, release_period[i],
        r.rain_only_history.empty() ? nullptr : &r.rain_only_history[i], knots));
      release_curves.push_back(seed_rain_curve(
        r.t0, horizon, 0.0, r.release[i], release_period[i],
        r.release_only_history.empty() ? nullptr : &r.release_only_history[i],
        knots));
    }
    store_ = r.store;
    current = std::move(r);
    offspring0 = offspring_now(runner_->r_patch());
    census_.clear();
    forks_.clear();
    attribution_.clear();
    n_rows = 0;
    record();
  }

  // The parameters a trajectory's runner starts from, built from recipe `r`
  // to `horizon`: its state, start time and end, the scenario's schedule in
  // patch age shifted to its start and joined with the times it must stop at
  // (the stops, its drawn times and the seed-rain curve's steps), and each
  // species' seed rain as its birth rate. The curves are written to `made`.
  parameters_type trajectory_parameters(const recipe& r, double horizon,
                                        std::vector<rain_curve>& made) const {
    const size_t n = n_species();
    made.clear();
    std::vector<double> must;
    for (double s : r.stops) {
      if (s > r.t0 && s < horizon) must.push_back(s);
    }
    must.insert(must.end(), r.draws.begin(), r.draws.end());
    for (double d : r.draws) {
      if (d - rain_edge > r.t0) must.push_back(d - rain_edge);
    }
    for (size_t i = 0; i < n; ++i) {
      std::vector<double> knots;
      made.push_back(seed_rain_curve(r.t0, horizon, r.rain[i], r.release[i],
                                     release_period[i],
                                     r.history.empty() ? nullptr : &r.history[i],
                                     knots));
      must.insert(must.end(), knots.begin(), knots.end());
    }
    must = patch_engine::sorted_unique(must);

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
      with_seed_rain(p.strategies[i], made[i]);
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
    return patch_engine::sorted_unique(ret);
  }

  // Where a release over `period` from `t0` ramps down to the rain: centred
  // on t0 + period, so that the seed released is the release exactly.
  std::pair<double, double> ramp_ends(double t0, double period) const {
    return {t0 + period + (-rain_edge / 2), t0 + period + rain_edge / 2};
  }

  // The seed rain a species sees over a trajectory from `t0` to `horizon`:
  // the dispersed rain, plus a release spread evenly over `period` from t0.
  // The cohort born at t0 reads the trajectory's rain. Where the rain steps it
  // does so by a ramp of width rain_edge with an introduction at both ends:
  // the release ramps down after `period`, and a trajectory resumed from a
  // state ramps from the rain its cohorts were born under (`history`) in the
  // interval before t0, where the trajectory that ended put an introduction.
  // A trapezium over birth dates then integrates the curve exactly, and the
  // seed released is the store, to rounding. The knots after t0 that need an
  // introduction are written to `knots`.
  rain_curve seed_rain_curve(double t0, double horizon, double rain,
                             double release, double period,
                             const rain_curve* history,
                             std::vector<double>& knots) const {
    const double edge = rain_edge;
    if (horizon <= t0 + period + edge) {
      util::stop("A trajectory's span, max_patch_lifetime, must exceed the "
                 "release period");
    }
    const double top = rain + release / period;
    rain_curve c;
    if (history) {
      for (size_t k = 0; k < history->x.size(); ++k) {
        if (history->x[k] < t0 - edge) {
          c.x.push_back(history->x[k]);
          c.y.push_back(history->y[k]);
        }
      }
      c.x.push_back(t0 - edge);
      c.y.push_back(patch_engine::curve_value(*history, t0 - edge));
    }
    c.x.push_back(t0);
    c.y.push_back(top);
    if (release > 0) {
      const auto [before, after] = ramp_ends(t0, period);
      c.x.push_back(before);
      c.y.push_back(top);
      c.x.push_back(after);
      c.y.push_back(rain);
      knots.push_back(before);
      knots.push_back(after);
    }
    c.x.push_back(horizon);
    c.y.push_back(rain);
    return c;
  }

  // A strategy given a seed-rain curve as its birth rate: one number where
  // the curve is flat, else the curve, which the model reads through a
  // monotone spline that passes through every knot.
  static void with_seed_rain(T& strategy, const rain_curve& c) {
    const bool flat = std::all_of(c.y.begin(), c.y.end(),
                                  [&](double y) { return y == c.y[0]; });
    if (flat) {
      strategy.birth_rate_y = {c.y[0]};
      strategy.is_variable_birth_rate = false;
    } else {
      strategy.birth_rate_x = c.x;
      strategy.birth_rate_y = c.y;
      strategy.is_variable_birth_rate = true;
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
  runner_type run_again(const recipe& r, double end) const {
    if (r.extended) {
      util::stop("A trajectory given its seed rain stretch by stretch is not "
                 "run again from its recipe");
    }
    std::vector<rain_curve> made;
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

  const recipe& recipe_at(util::index k) const {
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
    util::stop("PatchEngine: census row " + util::to_string(static_cast<int>(k + 1)) +
               " keeps no state; set `collect` to make start points at any row");
    return fork_state();
  }

  // A recipe resuming from census row `k` (0-based) of the current
  // trajectory: the state there, and the seed rain its cohorts were born
  // under, in total and taken apart.
  recipe resumed_at(size_t k) const {
    recipe r;
    r.state = state_at(k);
    r.t0 = r.state->time;
    r.history = rain_history(r.t0);
    r.rain_only_history = rain_history(r.t0, rate_part::rain);
    r.release_only_history = rain_history(r.t0, rate_part::release);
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

  // Per species, the seed rain the current trajectory's cohorts were born
  // under up to `time`, as a curve: the trajectory's own, and past the start
  // of what extend() appended, each segment's rate from just after its start
  // to its end. A cohort reads the rain at its birth date, and an
  // introduction falls at each segment's end, or rain_edge after its start, so
  // the curve gives every cohort the rate it was born under. With
  // `part`, of that rate the dispersed rain or the releases alone.
  enum class rate_part { total, rain, release };
  std::vector<rain_curve> rain_history(double time,
                                       rate_part part = rate_part::total) const {
    const std::vector<rain_curve>& own = part == rate_part::rain ? rain_curves :
      part == rate_part::release ? release_curves : curves;
    const std::vector<std::vector<double>>& rates =
      part == rate_part::rain ? segment_rain :
      part == rate_part::release ? segment_release : segment_rate;
    std::vector<rain_curve> ret;
    for (size_t i = 0; i < n_species(); ++i) {
      const rain_curve& c = own[i];
      if (segment_to.empty() || !(time > segment_from)) {
        ret.push_back(patch_engine::curve_history(c, time));
        continue;
      }
      rain_curve h;
      for (size_t k = 0; k < c.x.size(); ++k) {
        if (c.x[k] < segment_from) {
          h.x.push_back(c.x[k]);
          h.y.push_back(c.y[k]);
        }
      }
      h.x.push_back(segment_from);
      h.y.push_back(patch_engine::curve_value(c, segment_from));
      for (size_t k = 0; k <= segment_to.size(); ++k) {
        const double from = k == 0 ? segment_from : segment_to[k - 1];
        if (!(from < time)) continue;
        const double to = k < segment_to.size() ? segment_to[k] :
          std::numeric_limits<double>::infinity();
        const double rate = rates[std::min(k, segment_to.size() - 1)][i];
        const double end = std::min(to, time);
        if (from + rain_edge < end) {
          h.x.push_back(from + rain_edge);
          h.y.push_back(rate);
        }
        h.x.push_back(end);
        h.y.push_back(rate);
      }
      ret.push_back(h);
    }
    return ret;
  }

  // The seed that has arrived on the current trajectory, per species, from
  // its start to where it stands: its curve's integral up to the start of
  // what extend() appended, and the segments' after, the last rate holding
  // past the last segment's end.
  std::vector<double> trajectory_arrived() const {
    const double now = r_time();
    std::vector<double> ret(n_species());
    for (size_t i = 0; i < n_species(); ++i) {
      if (segment_to.empty()) {
        ret[i] = patch_engine::curve_integral(curves[i], t0_, now);
        continue;
      }
      long double total = 0.0;
      for (size_t k = 0; k <= segment_to.size(); ++k) {
        const double from = k == 0 ? segment_from : segment_to[k - 1];
        const double to = k < segment_to.size() ? segment_to[k] :
          std::numeric_limits<double>::infinity();
        const double width = std::max(0.0, std::min(to, now) - from);
        total += width * segment_rate[std::min(k, segment_to.size() - 1)][i];
      }
      ret[i] = patch_engine::curve_integral(curves[i], t0_,
                                            std::min(now, segment_from)) +
        static_cast<double>(total);
    }
    return ret;
  }

  // Each species' seed output so far, per unit area, read as zero where a
  // species holds too few cohorts to have one.
  static std::vector<double> offspring_now(const patch_type& patch) {
    std::vector<double> ret = patch.offspring_production();
    for (size_t i = 0; i < ret.size(); ++i) {
      if (std::isnan(ret[i]) && patch.at_species(i).size() < 2) {
        ret[i] = 0.0;
      }
    }
    return ret;
  }

  static typename T::value_type one(const T&,
                                    const Internals<typename T::value_type>&) {
    return 1.0;
  }

  size_t census_columns() const { return columns_.size(); }

  // The current trajectory run on to `t`, a schedule entry, and its census
  // recorded there.
  void step_to(double t, bool off_main_thread = false) {
    if (off_main_thread) {
      const std::string why = runner().run_to_off_main_thread(t);
      if (!why.empty()) {
        util::stop(why);
      }
    } else {
      runner().run_to(t);
    }
    if (!util::identical(runner().time(), t)) {
      util::stop("PatchEngine: the runner stopped at t = " +
                 util::format_double(runner().time()) + " on its way to the "
                 "entry at t = " + util::format_double(t));
    }
    record();
  }

  // The census at the entry the runner stands at, as the next row. The store
  // is carried from the row before over the seed produced between them; the
  // density is the stand census's reduction of a metric of one. With
  // `collect` the state there is kept, and with attribute() the split of
  // each species' seed output.
  void record() {
    const runner_type& r = runner();
    const patch_type& patch = r.r_patch();
    const double time = r.time();
    const size_t n = n_species();
    const size_t nc = census_columns();
    std::vector<double> produced = offspring_now(patch);
    for (size_t i = 0; i < n; ++i) {
      produced[i] = produced[i] - offspring0[i];
    }
    if (n_rows > 0) {
      const double* before = &census_[(n_rows - 1) * nc];
      for (size_t i = 0; i < n; ++i) {
        store_[i] = patch_engine::store_after(
          store_[i], produced[i] - before[offspring_column(i)],
          time - before[0], dispersed[i], store_lifetime[i]);
      }
    }
    census_.push_back(time);
    census_.push_back(time - t0_);
    census_.push_back(patch.height_max());
    // Each metric's terms, metric by metric and species by species within.
    std::vector<double> terms;
    if constexpr (Censusable<T>) {
      terms.reserve(metric_names_.size() * n);
      for (const census_metric<T>& m : T::census_metrics()) {
        census_.push_back(runner_type::census_sum(patch, m, &terms));
      }
    }
    const census_metric<T> unit{"density", &PatchEngine::one};
    for (size_t i = 0; i < n; ++i) {
      const auto& species = patch.at_species(i);
      census_.push_back(species.height_max());
      census_.push_back(species.census_integral(unit));
      census_.push_back(produced[i]);
      census_.push_back(store_[i]);
      for (size_t k = 0; k < metric_names_.size(); ++k) {
        census_.push_back(terms[k * n + i]);
      }
    }
    if (collect) {
      forks_.push_back(fork_of(patch));
      forks_.back().time = time;
    }
    if (attributing) {
      attribution_.push_back(split_seed_output(patch));
    }
    ++n_rows;
  }

  // Per species, the seed output of the cohorts born of the rain, then of
  // the release into this trajectory and into each it inherits from: each
  // cohort's output per seed arriving, times the seed that arrived from each
  // source at its birth date, integrated over birth dates.
  std::vector<std::vector<double>> split_seed_output(const patch_type& patch) const {
    std::vector<double> t0s = {t0_};
    t0s.insert(t0s.end(), lineage_t0.begin(), lineage_t0.end());
    return split_by_arrival(
      patch, t0s,
      [&](size_t i, double t) { return rate_at(rain_curves[i], segment_rain, i, t); },
      [&](size_t i, double t) {
        return rate_at(release_curves[i], segment_release, i, t);
      });
  }

  // A species' seed rate at birth date `t`: the curve, or past the start of
  // what extend() appended, the segment's rate, as the runner reads it.
  double rate_at(const rain_curve& curve,
                 const std::vector<std::vector<double>>& segments, size_t i,
                 double t) const {
    if (segment_to.empty() || !(t > segment_from)) {
      return patch_engine::curve_value(curve, t);
    }
    return segments[util::segment_at(segment_to, t)][i];
  }

  // split_seed_output() for cohorts born at the dispersed rain `rain(i, t)`
  // plus the releases `release(i, t)`, on trajectories begun at `t0s`, the
  // latest first. The two are read apart, not one from the other's
  // difference, so that a release far smaller than the rain keeps its
  // precision.
  template <class Rain, class Release>
  static std::vector<std::vector<double>> split_by_arrival(
      const patch_type& patch, const std::vector<double>& t0s, Rain rain,
      Release release) {
    const size_t width = t0s.size() + 1;
    std::vector<std::vector<double>> ret;
    for (size_t i = 0; i < patch.size(); ++i) {
      const auto& species = patch.at_species(i);
      const std::vector<double> tau = species.node_times();
      if (tau.size() < 2) {
        ret.push_back(std::vector<double>(width, 0.0));
        continue;
      }
      const std::vector<double> out = species.net_reproduction_ratio_by_node_weighted();
      std::vector<size_t> born_on(tau.size());
      std::vector<double> from_rain(tau.size()), released(tau.size());
      for (size_t j = 0; j < tau.size(); ++j) {
        size_t later = 0;
        for (double t : t0s) {
          if (tau[j] < t) ++later;
        }
        born_on[j] = later;
        from_rain[j] = out[j] * rain(i, tau[j]);
        released[j] = release(i, tau[j]);
      }
      std::vector<double> split = {util::trapezium(tau, from_rain)};
      for (size_t k = 0; k < t0s.size(); ++k) {
        std::vector<double> y(tau.size());
        for (size_t j = 0; j < tau.size(); ++j) {
          y[j] = out[j] * released[j] * (born_on[j] == k ? 1.0 : 0.0);
        }
        split.push_back(util::trapezium(tau, y));
      }
      ret.push_back(split);
    }
    return ret;
  }

  // begin() on a thread that is not R's, as one of a set of engines started
  // together: a failure is handed back as its message.
  std::string begin_off_main_thread(recipe r) {
    return off_main_thread([&]() { begin(std::move(r), true); });
  }

  // Whether for_each_engine() runs `n` engines on threads.
  static bool on_threads(size_t n, int patch_threads) {
    return patch_threads < -1 ||
      (patch_threads > 1 && n > 1 && parallel::threads_available());
  }

  // `one(j, off_main_thread)` for engines 0 to n - 1, each returning why it
  // failed, or nothing: in order on R's thread, stopping at the first failure,
  // or on `patch_threads` threads (dealt over that many slots on R's thread
  // below -1), where a failure is raised once every engine is done, the
  // lowest-numbered first: the one a loop in order would have met first.
  template <class F>
  static void for_each_engine(size_t n, int patch_threads,
                              const std::string& entry, F&& one) {
    if (!on_threads(n, patch_threads)) {
      for (size_t j = 0; j < n; ++j) {
        std::string why;
        try {
          why = one(j, false);
        } catch (const std::exception& e) {
          why = e.what();
        }
        if (!why.empty()) {
          util::stop(entry + ": " + engine_name(j) + ": " + why);
        }
      }
      return;
    }
    std::vector<std::string> failed(n);
    auto body = [&](size_t first, size_t last, size_t) -> void {
      for (size_t j = first; j < last; ++j) {
        failed[j] = one(j, true);
      }
    };
    if (!parallel::for_each_range(n, patch_threads, 1, body)) {
      util::stop(entry + ": a thread failed outside an engine");
    }
    for (size_t j = 0; j < n; ++j) {
      if (!failed[j].empty()) {
        util::stop(entry + ": " + engine_name(j) + ": " + failed[j]);
      }
    }
  }

  // Where for_each_engine() runs on threads, an engine that goes (go[j]) and
  // copies its patch at every step is refused, by name.
  static void refuse_copies_off_main_thread(const std::vector<PatchEngine*>& ptrs,
                                            const std::vector<bool>& go,
                                            int patch_threads,
                                            const std::string& entry) {
    if (!on_threads(ptrs.size(), patch_threads)) {
      return;
    }
    for (size_t j = 0; j < ptrs.size(); ++j) {
      const std::string why = go[j] ? ptrs[j]->runner().refusal_off_main_thread() : "";
      if (!why.empty()) {
        util::stop(entry + ": " + engine_name(j) + " cannot be advanced off R's thread: " + why +
                   ". Advance with patch_threads = 1");
      }
    }
  }

  // `f` run as on a thread that is not R's, through run_as_worker(). Nothing
  // it reaches may count a clamp, since no tally here is folded back into the
  // patch.
  template <class F>
  std::string off_main_thread(F&& f) {
    util::worker_context context;
    std::string why = run_as_worker(context, std::forward<F>(f));
    const auto counted = [](const std::vector<size_t>& v) {
      return std::any_of(v.begin(), v.end(), [](size_t c) { return c > 0; });
    };
    if (why.empty() &&
        (counted(context.environment_clamps) || counted(context.light_clamps))) {
      why = "a clamp was counted off R's thread, where it would go uncounted";
    }
    return why;
  }

  parameters_type base;
  environment_type environment;
  Events actions;
  Control control;
  std::vector<double> dispersed;
  std::vector<double> store_lifetime;
  std::vector<double> release_period;
  double rain_edge;
  double time_tolerance;
  RObjectHandle trade_off;
  double max_age = 0.0;
  std::vector<std::vector<double>> schedule;
  std::vector<std::string> columns_;
  std::vector<std::string> metric_names_;

  std::optional<runner_type> runner_;
  // Whether the recipes are another engine's, loaded without a runner.
  bool loaded = false;
  recipe current;
  std::vector<recipe> past;
  double t0_ = 0.0;
  double horizon_ = 0.0;
  std::vector<rain_curve> curves;
  std::vector<double> entries_;
  std::vector<double> decisions_;
  double segment_from = std::numeric_limits<double>::quiet_NaN();
  std::vector<double> segment_to;
  std::vector<std::vector<double>> segment_rate;
  // The curves and segments taken apart: the dispersed rain, and the releases.
  std::vector<rain_curve> rain_curves;
  std::vector<rain_curve> release_curves;
  std::vector<std::vector<double>> segment_rain;
  std::vector<std::vector<double>> segment_release;
  std::vector<double> offspring0;
  std::vector<double> store_;
  std::vector<double> produced_;
  std::vector<double> arrived_;
  // Row-major, census_columns() to a row.
  std::vector<double> census_;
  std::vector<fork_state> forks_;
  bool attributing = false;
  std::vector<double> lineage_t0;
  // Per row, per species, the split seed output.
  std::vector<std::vector<std::vector<double>>> attribution_;
  size_t n_rows = 0;

  // The invaders' last ride: its runner and their seed-rain curves.
  std::optional<runner_type> ridden;
  std::vector<rain_curve> ridden_curves;
  std::vector<rain_curve> ridden_releases;
};

template <typename T, typename E>
Rcpp::List PatchEngine<T, E>::advance_together(Rcpp::List engines, double time,
                                               Rcpp::List rain, Rcpp::List times,
                                               int patch_threads) {
  // Every R object is read here, on R's thread, before any other starts.
  const size_t n = static_cast<size_t>(engines.size());
  const std::vector<PatchEngine*> ptrs = engines_of(engines, "advance_together");
  if (std::isnan(time)) {
    util::stop("advance_together: the time is NaN");
  }
  const bool extending = rain.size() > 0;
  std::vector<std::vector<double>> rains, extra;
  if (extending) {
    util::check_length(static_cast<size_t>(rain.size()), n);
    util::check_length(static_cast<size_t>(times.size()), n);
    for (size_t j = 0; j < n; ++j) {
      rains.push_back(Rcpp::as<std::vector<double>>(rain[static_cast<R_xlen_t>(j)]));
      extra.push_back(Rcpp::as<std::vector<double>>(times[static_cast<R_xlen_t>(j)]));
    }
  }
  // Which run on: none with a decision time ahead up to `time`, none whose
  // trajectory ends before it.
  std::vector<bool> go(n);
  for (size_t j = 0; j < n; ++j) {
    const PatchEngine& e = *ptrs[j];
    const double now = e.r_time();
    const auto next = std::upper_bound(e.decisions_.begin(), e.decisions_.end(), now);
    const bool decided = next != e.decisions_.end() && *next <= time;
    go[j] = !decided && !(e.horizon_ < time);
  }
  // One engine's share: its extension, then, if it goes, its run and census.
  // run_to() stops at the first entry at or past the time, so an engine with
  // no entry there would stand somewhere else from the others.
  auto one = [&](size_t j, bool off_main_thread) -> std::string {
    PatchEngine& e = *ptrs[j];
    auto share = [&]() {
      if (extending) {
        e.extend(time, rains[j], extra[j]);
      }
      if (!go[j]) {
        return;
      }
      if (!e.runner().stops_at(time)) {
        util::stop("no schedule entry at t = " + util::format_double(time) +
                   " ahead of it (it stands at t = " +
                   util::format_double(e.r_time()) + "), so it would not stop "
                   "there; extend() it with that time first");
      }
      e.step_to(time, off_main_thread);
    };
    if (off_main_thread) {
      return e.off_main_thread(share);
    }
    share();
    return "";
  };
  refuse_copies_off_main_thread(ptrs, go, patch_threads, "advance_together");
  for_each_engine(n, patch_threads, "advance_together", one);
  Rcpp::List rows(static_cast<R_xlen_t>(n));
  for (size_t j = 0; j < n; ++j) {
    if (go[j]) {
      rows[static_cast<R_xlen_t>(j)] = ptrs[j]->r_row(util::index(ptrs[j]->n_rows - 1));
    }
  }
  Rcpp::LogicalVector advanced(go.begin(), go.end());
  return Rcpp::List::create(Rcpp::_["advanced"] = advanced, Rcpp::_["rows"] = rows);
}

template <typename T, typename E>
Rcpp::List PatchEngine<T, E>::seed_accounts(Rcpp::List engines) {
  const std::vector<PatchEngine*> ptrs = engines_of(engines, "seed_accounts");
  const size_t n = ptrs.size();
  const size_t m = n_species();
  std::vector<double> time(n);
  std::vector<bool> complete(n);
  Rcpp::NumericMatrix produced(static_cast<int>(n), static_cast<int>(m));
  Rcpp::NumericMatrix arrived(static_cast<int>(n), static_cast<int>(m));
  Rcpp::NumericMatrix store(static_cast<int>(n), static_cast<int>(m));
  for (size_t j = 0; j < n; ++j) {
    const PatchEngine& e = *ptrs[j];
    util::check_length(e.n_species(), m);
    time[j] = e.r_time();
    complete[j] = e.r_complete();
    const std::vector<std::vector<double>> a = e.account();
    for (size_t i = 0; i < m; ++i) {
      produced(j, i) = a[0][i];
      arrived(j, i) = a[1][i];
      store(j, i) = a[2][i];
    }
  }
  return Rcpp::List::create(Rcpp::_["time"] = time,
                            Rcpp::_["complete"] = Rcpp::LogicalVector(complete.begin(), complete.end()),
                            Rcpp::_["produced"] = produced,
                            Rcpp::_["arrived"] = arrived,
                            Rcpp::_["store"] = store);
}

template <typename T, typename E>
void PatchEngine<T, E>::start_together(Rcpp::List engines, Rcpp::List from,
                                       std::vector<int> rows,
                                       std::vector<Events> outcomes,
                                       std::vector<std::vector<double>> store,
                                       std::vector<std::vector<double>> release,
                                       std::vector<std::vector<double>> rain,
                                       std::vector<std::vector<double>> draws,
                                       std::vector<std::string> transition,
                                       std::vector<double> t0,
                                       int patch_threads) {
  const size_t n = static_cast<size_t>(engines.size());
  for (size_t size : {static_cast<size_t>(from.size()), rows.size(), outcomes.size(),
                      store.size(), release.size(), rain.size(), draws.size(),
                      transition.size(), t0.size()}) {
    util::check_length(size, n);
  }
  // Every R object is read here, on R's thread, and every start point's
  // state and history taken, before any engine is built.
  const std::vector<PatchEngine*> ptrs = engines_of(engines, "start_together");
  std::vector<recipe> recipes(n);
  for (size_t j = 0; j < n; ++j) {
    recipe& r = recipes[j];
    const SEXP source = from[static_cast<R_xlen_t>(j)];
    if (Rf_isNull(source)) {
      r.t0 = t0[j];
    } else {
      const PatchEngine& s = engine_at(source);
      if (rows[j] < 1) {
        util::stop("start_together: " + engine_name(j) + "'s row must be 1 or more");
      }
      r = s.resumed_at(util::index(static_cast<size_t>(rows[j] - 1)).check_bounds(s.n_rows));
      r.outcome = outcomes[j];
    }
    r.store = store[j];
    r.release = release[j];
    r.rain = rain[j];
    r.draws = draws[j];
    r.transition = transition[j];
  }
  for_each_engine(n, patch_threads, "start_together",
                  [&](size_t j, bool off_main_thread) -> std::string {
    if (off_main_thread) {
      return ptrs[j]->begin_off_main_thread(std::move(recipes[j]));
    }
    ptrs[j]->begin(std::move(recipes[j]));
    return "";
  });
}

template <typename T, typename E>
void PatchEngine<T, E>::advance_each(Rcpp::List engines, std::vector<double> to,
                                     int patch_threads) {
  const size_t n = static_cast<size_t>(engines.size());
  util::check_length(to.size(), n);
  const std::vector<PatchEngine*> ptrs = engines_of(engines, "advance_each");
  refuse_copies_off_main_thread(ptrs, std::vector<bool>(n, true), patch_threads,
                                "advance_each");
  for_each_engine(n, patch_threads, "advance_each",
                  [&](size_t j, bool off_main_thread) -> std::string {
    PatchEngine& e = *ptrs[j];
    auto go = [&]() {
      const std::string status = e.advance_on(to[j], true, off_main_thread);
      if (status != "arrived") {
        util::stop("it stopped at t = " + util::format_double(e.r_time()) +
                   " (" + status + ") on its way to t = " +
                   util::format_double(to[j]));
      }
    };
    if (off_main_thread) {
      return e.off_main_thread(go);
    }
    go();
    return "";
  });
}

template <typename T, typename E>
Rcpp::List PatchEngine<T, E>::ride(util::index k, double end, parameters_type p,
                                   std::vector<double> rates,
                                   std::vector<double> release,
                                   std::vector<double> store, bool resumed,
                                   std::vector<double> times,
                                   std::vector<double> dispersed,
                                   std::vector<double> lifetime,
                                   std::vector<double> release_period,
                                   std::vector<double> lineage) {
  const size_t m = p.strategies.size();
  util::check_length(rates.size(), m);
  util::check_length(release.size(), m);
  util::check_length(store.size(), m);
  util::check_length(dispersed.size(), m);
  util::check_length(lifetime.size(), m);
  util::check_length(release_period.size(), m);
  const recipe& r = recipe_at(k);
  if (resumed && !ridden) {
    util::stop("PatchEngine: the invaders resume from a ride, and none has been "
               "made");
  }
  std::vector<rain_curve> made, releases;
  for (size_t i = 0; i < m; ++i) {
    std::vector<double> knots;
    rain_curve history, released;
    if (resumed) {
      history = patch_engine::curve_history(ridden_curves[i], r.t0);
      released = patch_engine::curve_history(ridden_releases[i], r.t0);
    }
    made.push_back(seed_rain_curve(r.t0, r.t0 + max_age, rates[i], release[i],
                                   release_period[i],
                                   resumed ? &history : nullptr, knots));
    releases.push_back(seed_rain_curve(r.t0, r.t0 + max_age, 0.0, release[i],
                                       release_period[i],
                                       resumed ? &released : nullptr, knots));
  }
  std::optional<fork_state> from;
  if (resumed) {
    from = fork_of(ridden->r_patch());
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
  all = patch_engine::sorted_unique(all);
  p.node_schedule_times.assign(m, all);
  for (size_t i = 0; i < m; ++i) {
    with_seed_rain(p.strategies[i], made[i]);
  }
  runner.run_mutant(p);
  runner.reset();

  // The invaders' run read entry by entry.
  std::vector<double> entries = runner.r_events().time;
  entries.push_back(end);
  entries = patch_engine::sorted_unique(entries);
  entries.erase(std::remove_if(entries.begin(), entries.end(), [&](double t) {
    return !(t > r.t0 && t <= end);
  }), entries.end());
  entries.insert(entries.begin(), r.t0);
  std::vector<double> t0s = {r.t0};
  t0s.insert(t0s.end(), lineage.begin(), lineage.end());
  std::vector<double> at(entries.size());
  std::vector<std::vector<double>> gained(entries.size());
  Rcpp::List split(m);
  for (size_t i = 0; i < m; ++i) {
    split[i] = Rcpp::NumericMatrix(static_cast<int>(entries.size()),
                                   static_cast<int>(t0s.size() + 1));
  }
  for (size_t j = 0; j < entries.size(); ++j) {
    runner.run_to(entries[j]);
    at[j] = runner.time();
    gained[j] = offspring_now(runner.r_patch());
    const std::vector<std::vector<double>> by = split_by_arrival(
      runner.r_patch(), t0s, [&](size_t i, double) { return rates[i]; },
      [&](size_t i, double t) {
        return patch_engine::curve_value(releases[i], t);
      });
    for (size_t i = 0; i < m; ++i) {
      Rcpp::NumericMatrix s = split[i];
      for (size_t c = 0; c < by[i].size(); ++c) {
        s(static_cast<int>(j), static_cast<int>(c)) = by[i][c];
      }
    }
  }
  const std::vector<double> first = gained[0];
  for (size_t j = 0; j < entries.size(); ++j) {
    for (size_t i = 0; i < m; ++i) {
      gained[j][i] = gained[j][i] - first[i];
    }
  }
  std::vector<std::vector<double>> held(entries.size(), store);
  for (size_t i = 0; i < m; ++i) {
    std::vector<double> produced(entries.size());
    for (size_t j = 0; j < entries.size(); ++j) {
      produced[j] = gained[j][i];
    }
    const std::vector<double> along = patch_engine::store_along(
      at, produced, store[i], dispersed[i], lifetime[i]);
    for (size_t j = 0; j < entries.size(); ++j) {
      held[j][i] = along[j];
    }
  }
  Rcpp::NumericMatrix produced_at(static_cast<int>(times.size()), static_cast<int>(m));
  Rcpp::NumericMatrix arrived_at(static_cast<int>(times.size()), static_cast<int>(m));
  Rcpp::NumericMatrix held_at(static_cast<int>(times.size()), static_cast<int>(m));
  for (size_t x = 0; x < times.size(); ++x) {
    size_t found = entries.size();
    for (size_t j = 0; j < entries.size(); ++j) {
      if (std::abs(at[j] - times[x]) <= time_tolerance) found = j;
    }
    if (found == entries.size()) {
      util::stop("the invaders' run has no entry at the exchange at t = " +
                 util::format_double(times[x]));
    }
    for (size_t i = 0; i < m; ++i) {
      produced_at(x, i) = gained[found][i];
      arrived_at(x, i) = patch_engine::curve_integral(made[i], r.t0, times[x]);
      held_at(x, i) = held[found][i];
    }
  }
  Rcpp::NumericMatrix produced_at_entries(static_cast<int>(entries.size()),
                                          static_cast<int>(m));
  for (size_t j = 0; j < entries.size(); ++j) {
    for (size_t i = 0; i < m; ++i) {
      produced_at_entries(j, i) = gained[j][i];
    }
  }
  ridden.emplace(std::move(runner));
  ridden_curves = std::move(made);
  ridden_releases = std::move(releases);
  return Rcpp::List::create(Rcpp::_["produced"] = produced_at,
                            Rcpp::_["arrived"] = arrived_at,
                            Rcpp::_["store"] = held_at,
                            Rcpp::_["entries"] = at,
                            Rcpp::_["produced_at_entries"] = produced_at_entries,
                            Rcpp::_["split"] = split);
}

}  // namespace plant

#endif
