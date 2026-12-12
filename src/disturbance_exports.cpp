#include <plant.h>
#include <string>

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
