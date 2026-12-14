#include <plant.h>
#include <string>

// The exports the landscape solvers call: the hazard of a Weibull regime, the
// distance between start points, and the decay of a seed store.

// A Weibull regime's hazard (`what` "rate"), cumulative hazard
// ("cumulative") or the age its cumulative hazard reaches ("inverse"), at
// each of `x`: what a landscape's Weibull transition reads.
// [[Rcpp::export]]
Rcpp::NumericVector weibull_hazard_cpp(double mean_interval, double shape,
                                       std::string what,
                                       Rcpp::NumericVector x) {
  using Regime = plant::Weibull_Disturbance_Regime;
  const Regime regime = Regime::with_mean_interval(mean_interval, shape);
  double (Regime::*f)(double) const = nullptr;
  if (what == "rate") {
    f = &Regime::hazard;
  } else if (what == "cumulative") {
    f = &Regime::cumulative_hazard;
  } else if (what == "inverse") {
    f = &Regime::cumulative_hazard_inverse;
  } else {
    Rcpp::stop("weibull_hazard_cpp: `what` is \"rate\", \"cumulative\" or "
               "\"inverse\", not \"" + what + "\"");
  }
  Rcpp::NumericVector out(x.size());
  for (R_xlen_t i = 0; i < x.size(); ++i) {
    out[i] = (regime.*f)(x[i]);
  }
  return out;
}

// The mean interval and shape of the regime a "patch_age" weighting builds
// for a patch lifetime.
// [[Rcpp::export]]
Rcpp::NumericVector weibull_patch_age_cpp(double max_patch_lifetime) {
  const plant::Weibull_Disturbance_Regime regime(max_patch_lifetime);
  return Rcpp::NumericVector::create(
    Rcpp::_["mean_interval"] = regime.r_mean_interval(),
    Rcpp::_["shape"] = regime.get_shape());
}

// How far start points lie apart, for each row of descriptors `a` against the
// descriptor `b`: the largest of their gaps per merging column (the first
// scale.size() columns), each difference on its scale, and per species'
// release (the rest), each difference relative to the larger of the two plus
// release_floor, the seed the rain brings over the release period, and zero
// where the two are equal. A release's effect on a stand depends on its size
// relative to the seed arriving beside it, not to the largest store, so
// releases of different sizes stay apart.
// [[Rcpp::export]]
std::vector<double> graph_distances(Rcpp::NumericMatrix a, std::vector<double> b,
                                    std::vector<double> scale,
                                    std::vector<double> release_floor) {
  const size_t n_state = scale.size();
  const size_t n_columns = n_state + release_floor.size();
  plant::util::check_length(static_cast<size_t>(a.ncol()), n_columns);
  plant::util::check_length(b.size(), n_columns);
  const int rows = a.nrow();
  std::vector<double> ret(static_cast<size_t>(rows));
  for (int r = 0; r < rows; ++r) {
    double largest = 0.0;
    for (size_t c = 0; c < n_columns; ++c) {
      const double x = a(r, static_cast<int>(c));
      double gap;
      if (c < n_state) {
        gap = std::abs(x - b[c]) / scale[c];
      } else if (x == b[c]) {
        gap = 0.0;
      } else {
        gap = std::abs(x - b[c]) / (std::max(x, b[c]) + release_floor[c - n_state]);
      }
      // As R's max(), a gap that is not a number is the distance.
      if (c == 0 || std::isnan(gap) || (!std::isnan(largest) && gap > largest)) {
        largest = gap;
      }
    }
    ret[static_cast<size_t>(r)] = largest;
  }
  return ret;
}

// What offspring held in a store at the first of `time` keep at each, one
// column per store lifetime.
// [[Rcpp::export]]
Rcpp::NumericMatrix store_decay(std::vector<double> time,
                                std::vector<double> lifetime) {
  Rcpp::NumericMatrix kept(time.size(), lifetime.size());
  for (size_t c = 0; c < lifetime.size(); ++c) {
    for (size_t r = 0; r < time.size(); ++r) {
      kept(r, c) = plant::landscape_patch_runner::store_kept(
          time[r] - time[0], lifetime[c]);
    }
  }
  return kept;
}
