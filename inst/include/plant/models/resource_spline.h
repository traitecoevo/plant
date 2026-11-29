// -*-c++-*-

#ifndef PLANT_PLANT_RESOURCE_SPLINE_H_
#define PLANT_PLANT_RESOURCE_SPLINE_H_

#include <odelia/interpolator.hpp>
#include <odelia/ode_util.hpp>
#include <odelia/ode_interface.hpp>
#include <odelia/implicit_node.hpp>
#include <odelia/tangent.hpp>
#include <plant/models/canopy_shape.h>
#include <plant/gradients/clamp_sites.h>
#include <plant/util.h>
#include <array>
#include <algorithm> // std::max, for the resource-availability floor
#include <utility>   // std::pair, the value and slope a build supplies

using namespace Rcpp;

namespace plant {

// Templated on the scalar S the resource values carry; the knot positions stay
// double. S = double is production.
//
// The knot values and slopes live on the interpolant and are read back from it:
// the interpolant keeps what set_data was handed unchanged, so nothing needs
// mirroring here.
template <typename S = double>
class ResourceSpline {
public:
  using value_type = S;

  ResourceSpline() { setup(); }

  void setup() {
    // Uniform and fixed for the run, and they ARE the interpolant's grid: the
    // field is tabulated against u = height / height_max, so a build refreshes values
    // and slopes and never moves a knot. 1/64 is exact, so u_k is too.
    //
    // ⚠️ DO NOT LAY THE KNOTS OUT IN HEIGHT. The canopy top is the tallest
    // cohort's height, so knots at u_k * height_max would move with it, and the
    // field at a fixed height would then depend on the cohorts through the knot
    // positions, a channel no reader of this class carries: at k_I = 100 a
    // 0.1 per cent change in the top moves the field 2.4 per cent that way.
    knot_fractions_ = util::seq_len(0.0, 1.0, knot_count_);

    // A field to answer queries with until the first build.
    set_fixed_value(S(1.0), S(1.0));
  };

  // f fills the field's value and its vertical derivative at EVERY knot from one
  // call. The whole knot set rather than one knot at a time, because the reduction
  // that produces the values is linear in the nodes plus the knots and quadratic
  // only if it is asked per knot.
  template <typename Function>
  void compute_environment(Function f_all_knots, S height_max) {
    lay_out_knots();
    height_max_ = height_max;
    // The reduction is asked at the knots' HEIGHTS, and they are active: a knot
    // sits at u_k * height_max, so what it samples moves with the canopy top and
    // the value it returns carries that.
    const size_t n = knot_fractions_.size();
    std::vector<S> x(n), y(n), m(n);
    knot_heights_.resize(n);
    for (size_t k = 0; k < n; ++k) {
      x[k] = knot_fractions_[k] * height_max;
      knot_heights_[k] = odelia::util::to_passive(x[k]);
    }
    f_all_knots(x, y, m);
    // The reduction's slope is per unit height and the interpolant's abscissa is
    // u, so the chain factor is the canopy top itself.
    for (size_t k = 0; k < n; ++k) { m[k] = m[k] * height_max; }
    // Moved: the spline takes its knot data by value, and at an active scalar
    // a copy is a statement per knot.
    spline.set_data(std::move(y), std::move(m));
  };

  void set_fixed_value(S value, S height_max) {
    // In u, so the grid is the same three points whatever the canopy top is; the
    // top is kept beside it and is what a query divides by.
    height_max_ = height_max;
    const double top = odelia::util::to_passive(height_max);
    knot_heights_ = {0.0, top / 2.0, top};
    std::vector<double> x = {0.0, 0.5, 1.0};
    std::vector<S> y = {value, value, value};
    std::vector<S> m = {S(0.0), S(0.0), S(0.0)};
    spline.clear();
    spline.init(x, y, m);
  }

  // Restores the open field rather than leaving no field at all: every query
  // reads the interpolant's bounds, and an emptied interpolant has none.
  void clear() {
    set_fixed_value(S(1.0), S(1.0));
  }

  // Highest height covered by the spline; above this get_value_at_height()
  // returns the hard-coded open value (1.0). Hoist this out of hot per-point
  // loops with get_value_at_height(height, cap).
  double max_height() const { return odelia::util::to_passive(height_max_); }

  // The canopy top the field is indexed against. A reader that queries the field
  // needs it, because the abscissa is height / height_max and that division is
  // where the field's dependence on the canopy top lives.
  const S& height_max() const { return height_max_; }

  S get_value_at_height(const S& height) const {
    return get_value_at_height(height, max_height());
  }

  // Variant taking a pre-fetched cap (= max_height()) so callers integrating
  // over many points pay the spline.max() lookup once rather than per point.
  S get_value_at_height(const S& height, double cap) const {
    // TODO: change maximum - here hard-coded to 1.0
    // `cap` already guards the upper bound and the crown integral keeps
    // height >= 0 = spline.min(), so use the unchecked operator() rather than
    // eval() to avoid re-running check_active()/bound checks per quadrature
    // point. Same underlying tk_spline(height) call.
    //
    // Floor the result at 0: an interpolated resource availability must
    // not be negative. The clamp is a no-op for the usual positive case, so
    // values stay bit-identical there. This is the single chokepoint for
    // FF16/K93/TF24.
    //
    // Early returns rather than std::max inside a conditional, which return a
    // copy: at an active scalar that is a tape statement per quadrature point.
    // `!(0 < value)` is std::max's own test, so a NaN still reads as 0.
    if (!(height <= cap)) {
      return S(1.0);
    }
    S value = spline(height / height_max_);
    if (!(0.0 < odelia::util::to_passive(value))) {
      note_clamp(CLAMP_LIGHT_FIELD_FLOOR);
      return S(0.0);
    }
    return value;
  }

  // The floor above is a clamp site, and the spline is the one object every
  // model's field is read through, so it keeps its own tally of it. Mutable
  // because a read is const and a tally is not state. The differentiated half is
  // shared by an environment's rebind, for the reason the strategy's is.
  //
  // A thread rating cohorts as one worker among several counts in its own
  // context instead (util::worker_context), since every worker reads this one
  // field.
  mutable clamp_counter clamps;
  void note_clamp(int site) const {
    if constexpr (std::is_same_v<S, double>) {
      if (util::worker_context* worker = util::current_worker()) {
        ++worker->light_clamps[site];
      } else {
        ++clamps.forward[site];
      }
    } else {
      ++(*clamps.differentiated)[site];
    }
  }

  // The integral over a crown of height `height` of phi(E, p...), where E is the
  // field at each depth: the sum over j of
  // crown.weight[j] * phi(E(height * crown.fraction[j]), p...), each E read as
  // get_value_at_height reads it. phi is written once, over its scalar.
  //
  // At an active scalar the sum is taken in double, so it equals the passive sum
  // bit for bit, and is recorded as one statement. Its partials on the knot data
  // are each read's weights times phi's slope in E; on the height and the canopy
  // top they come through each read's position; on p, from one forward-mode
  // evaluation of phi per read.
  template <class Phi, class... P>
  S crown_integral(const S& height, const crown_rule& crown, Phi phi,
                   const P&... p) const {
    const double cap = max_height();
    if constexpr (!odelia::CarriesAdjoint<S>) {
      S total = 0.0;
      for (std::size_t j = 0; j < crown.fraction.size(); ++j) {
        total += crown.weight[j] *
                 phi(get_value_at_height(height * crown.fraction[j], cap), p...);
      }
      return total;
    } else {
      static_assert((std::is_same_v<P, S> && ...),
                    "crown_integral: phi's parameters carry the field's scalar");
      using odelia::util::to_passive;
      const double h = to_passive(height), top = to_passive(height_max_);
      // Four partials a read, then the height, the canopy top and p: bounded by
      // the largest rule, so they are held here and nothing is allocated per crown.
      constexpr std::size_t max_partials =
          4 * quadrature::QK::max_points + 2 + sizeof...(P);
      std::array<const S*, max_partials> inputs;
      std::array<double, max_partials> derivatives;
      std::size_t n = 0;
      double total = 0.0, d_height = 0.0, d_top = 0.0;
      std::array<double, sizeof...(P)> d_p{};
      for (std::size_t j = 0; j < crown.fraction.size(); ++j) {
        const double s = crown.fraction[j];
        // 1 above the canopy top and 0 where the read is not positive, as the
        // passive read is. Neither depends on the knots or the read's position.
        double E = 1.0;
        bool reads_knots = false;
        typename decltype(spline)::linear_read read{};
        if (h * s <= cap) {
          read = spline.read_linear(h * s / top);
          reads_knots = 0.0 < read.value;
          E = reads_knots ? read.value : 0.0;
          if (!reads_knots) {
            note_clamp(CLAMP_LIGHT_FIELD_FLOOR);
          }
        }
        const auto f = odelia::ode::value_and_partials(phi, E, to_passive(p)...);
        total += crown.weight[j] * f.value;
        for (std::size_t i = 0; i < sizeof...(P); ++i) {
          d_p[i] += crown.weight[j] * f.partial[i + 1];
        }
        if (reads_knots) {
          const double g = crown.weight[j] * f.partial[0];
          for (std::size_t i = 0; i < read.input.size(); ++i) {
            inputs[n] = read.input[i];
            derivatives[n++] = g * read.weight[i];
          }
          d_height += g * read.slope * (s / top);
          d_top -= g * read.slope * (h * s / top / top);
        }
      }
      inputs[n] = &height;
      derivatives[n++] = d_height;
      inputs[n] = &height_max_;
      derivatives[n++] = d_top;
      const std::array<const S*, sizeof...(P)> parameters{&p...};
      for (std::size_t i = 0; i < sizeof...(P); ++i) {
        inputs[n] = parameters[i];
        derivatives[n++] = d_p[i];
      }
      S out;
      const odelia::supply_report report = odelia::supply_derivatives<S>(
          total, std::span<const S* const>(inputs.data(), n),
          std::span<const double>(derivatives.data(), n), out);
      if (!report.whole) {
        util::stop("crown_integral: " + report.why);
      }
      return out;
    }
  }

  // The heights, then the values, then the slopes: the columns of r_get_state()
  // laid end to end.
  virtual void r_init_interpolators(const std::vector<double>& state) {
    if (state.size() % 3 != 0) {
      util::stop("Expected a height, a value and a slope for every knot");
    }
    const size_t state_n = state.size() / 3;
    auto it = state.begin();
    std::vector<double> state_x(it, it + state_n);
    std::vector<S> state_y(it + state_n, it + 2 * state_n);
    std::vector<S> state_m(it + 2 * state_n, state.end());
    // Heights in, u fixed: the caller's grid names the canopy top as its last
    // knot, and the slopes it carries are per unit height.
    const double top = state_x.empty() ? 1.0 : state_x.back();
    height_max_ = S(top);
    knot_heights_ = state_x;
    for (double& xk : state_x) { xk /= top; }
    for (S& mk : state_m) { mk = mk * top; }
    spline.init(state_x, state_y, state_m);
  }

  // The inverse of r_init_interpolators(): heights, then values, then slopes, end
  // to end. Passive, because this is what a REPLAY evaluates -- a recording is
  // taken at double and handed to whatever scalar a later pass runs at, so a
  // recorded number that carried a scalar could not be handed over at all.
  //
  // ⚠️ THE FIELD AND NOT THE BUILDER. What an interpolant costs is dominated by
  // the adaptive builder and band-solve workspace it drags, which no replay
  // reads, and copying those whole exhausts memory on a long mutant run.
  std::vector<double> interpolators_state() const {
    const std::vector<double>& x = spline.knots();
    const std::vector<S>& y = spline.values();
    const std::vector<S>& m = spline.slopes();
    const double top = odelia::util::to_passive(height_max_);
    std::vector<double> ret;
    ret.reserve(3 * x.size());
    // Heights out, per-height slopes out: what r_init_interpolators() reads and
    // what every consumer of this record has always been handed. The heights are
    // the ones the field was BUILT at rather than u_k * height_max recomputed,
    // so the round trip through this is bit-identical -- test-environment.R asks
    // for exactly that.
    for (const double h : knot_heights_) { ret.push_back(h); }
    for (const S& v : y) { ret.push_back(odelia::util::to_passive(v)); }
    for (const S& v : m) { ret.push_back(odelia::util::to_passive(v) / top); }
    return ret;
  }

  // Knots the run places, fixed by the fractions and not by any build.
  size_t knot_count() const { return knot_fractions_.size(); }

  // The data the field was last built from, as the interpolant was handed it.
  const std::vector<S>& knot_values() const { return spline.values(); }
  const std::vector<S>& knot_slopes() const { return spline.slopes(); }

  // Rebuild the spans from supplied data, leaving the knot positions alone.
  // set_data length-checks, so injecting into an unbuilt field throws.
  void set_knot_data(const std::vector<S>& y, const std::vector<S>& m) {
    spline.set_data(y, m);
  }

  // The canopy top, written back with the knot data it belongs to. Injected
  // rather than derived, for the reason set_cohort_reads() gives about the soil
  // potentials: a read that recomputed it would replace what was injected.
  void set_height_max(S height_max) { height_max_ = height_max; }

  // Resource availability as a function of size, carrying a value and a slope at
  // every knot: what a caller reads as the slope is the derivative of what it
  // reads as the value.
  odelia::interpolator::hermite_interpolator<S> spline;

  // The canopy top the knots are fractions of. Active, and walked with the
  // spline: a query divides by it, so it carries the field's dependence on the
  // tallest cohort and a walk that skipped it would drop that channel again.
  S height_max_ = S(1.0);

  // The heights the field was built at, kept for reporting and for the replay
  // record so that a round trip returns what it was handed. Passive and read by
  // nothing on the rate path: u_k * height_max is what the model uses.
  std::vector<double> knot_heights_ = {0.0, 0.5, 1.0};

  template <class F>
  void for_each_active(F&& f) {
    odelia::ode::visit_active(f, spline, height_max_);
  }

  // The interpolant's abscissae, u_k = height / height_max, uniform and fixed for
  // the run. Nothing may reassign them: they are the grid itself, which is what
  // keeps a knot from carrying a derivative nobody reads.
  std::vector<double> knot_fractions_;

  // Knot heights, values and slopes, read back out of the spline that holds them.
  Rcpp::NumericMatrix r_get_state() const
  {
    const int n = spline.is_initialised()
                    ? static_cast<int>(spline.size()) : 0;
    Rcpp::NumericMatrix ret(n, 3);
    const double top = odelia::util::to_passive(height_max_);
    for (int i = 0; i < n; ++i) {
      const double u = spline.knots()[static_cast<size_t>(i)];
      S value, slope;
      spline.value_and_slope(u, value, slope);
      ret(i, 0) = knot_heights_[static_cast<size_t>(i)];
      ret(i, 1) = odelia::util::to_passive(value);
      ret(i, 2) = odelia::util::to_passive(slope) / top;
    }
    ret.attr("dimnames") = Rcpp::List::create(
      R_NilValue,
      Rcpp::CharacterVector::create("height", "light_availability", "slope"));
    return ret;
  }

private:

  // Place the knots at the fixed fractions, once. The first and last are exactly
  // 0 and 1, so the domain is exactly [0, 1] in u and [0, height_max] in height.
  // Nothing moves them afterwards; every build refreshes the values and slopes.
  void lay_out_knots() {
    if (spline.size() == knot_fractions_.size()) {
      return;
    }
    spline.set_nodes(knot_fractions_);
  }

  // Chosen from the re-blessing tolerance: the crown-mean light shift against an
  // adaptive fit is 1.7e-03 at worst here, and halving the spacing divides it by
  // about five.
  static constexpr size_t knot_count_ = 65;

  };


// Beer's law on a cumulative extinction profile: a resource left at a height is
// E = exp(-A) where A is the amount intercepted above it, so dE/dz = -A' exp(-A).
// One place, because the arithmetic is the same whatever else an environment holds.
//
// The lambda declares its return type: an active E returned through a deduced one
// hands the field an expression template referencing operands that die here.
template <typename Field, typename Function, typename S>
void build_extinction_field(Field& field, Function f_competition_all_knots,
                            S height_max) {
  using value_type = typename Field::value_type;
  field.compute_environment(
    [&](const std::vector<value_type>& x, std::vector<value_type>& y,
        std::vector<value_type>& m) -> void {
      f_competition_all_knots(x, y, m);
      for (std::size_t k = 0; k < x.size(); ++k) {
        value_type E = exp(-y[k]);
        m[k] = -(m[k] * E);
        y[k] = std::move(E);
      }
    },
    height_max);
}

} // plant namespace

#endif
