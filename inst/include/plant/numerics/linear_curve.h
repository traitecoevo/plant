// -*-c++-*-
#ifndef PLANT_PLANT_NUMERICS_LINEAR_CURVE_H_
#define PLANT_PLANT_NUMERICS_LINEAR_CURVE_H_

#include <cstddef>
#include <vector>
#include <plant/util.h>

namespace plant {
namespace util {

// A piecewise-linear function, as its knots in increasing `x`. It reads as
// R's approx(rule = 2, ties = "ordered") does: linearly between knots and
// constant beyond the ends. Not odelia's Interpolator, whose splines agree
// with it only at the knots: a caller that hands the knots to a spline as
// well, as a strategy's birth rate does, places them so that the two
// integrate alike.
struct linear_curve {
  std::vector<double> x;
  std::vector<double> y;

  double value(double v) const {
    if (x.size() < 2) {
      util::stop("A linear curve needs at least two knots");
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

  // The integral from `from` to `to` by the trapezium on the knots between
  // them, which is exact; summed in long double, as R's sum() is.
  double integral(double from, double to) const {
    if (!(to > from)) {
      return 0.0;
    }
    std::vector<double> at = {from};
    for (double k : x) {
      if (k > from && k < to) at.push_back(k);
    }
    at.push_back(to);
    long double total = 0.0;
    double before = value(at[0]);
    for (size_t k = 1; k < at.size(); ++k) {
      const double after = value(at[k]);
      total += (at[k] - at[k - 1]) * (before + after) / 2;
      before = after;
    }
    return static_cast<double>(total);
  }

  // The curve up to `end`: its knots before `end`, and a knot at `end`.
  linear_curve up_to(double end) const {
    linear_curve ret;
    for (size_t k = 0; k < x.size(); ++k) {
      if (x[k] < end) {
        ret.x.push_back(x[k]);
        ret.y.push_back(y[k]);
      }
    }
    ret.x.push_back(end);
    ret.y.push_back(value(end));
    return ret;
  }
};

}  // namespace util
}  // namespace plant

#endif
