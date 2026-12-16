// -*-c++-*-
#ifndef PLANT_PLANT_WEIBULL_DISTURBANCE_REGIME_H_
#define PLANT_PLANT_WEIBULL_DISTURBANCE_REGIME_H_

#include <vector>
#include <plant/disturbances/disturbance_regime.h>
#include <plant/util.h>
#include <Rcpp.h>

using namespace Rcpp;

namespace plant {

// Disturbance at a rate that is a power of patch age, the hazard
// shape * scale * age^(shape - 1). The landscape's transitions take a
// Weibull hazard's numbers from here, so that it is the regime the
// "patch_age" weighting uses.
class Weibull_Disturbance_Regime: public Disturbance_Regime {
public:

  // The "patch_age" regime: shape 2, its mean interval set so that a patch
  // survives to max_patch_lifetime with probability icdf_limit, chosen to
  // match Falster 2011.
  Weibull_Disturbance_Regime(double max_patch_lifetime)
    : icdf_limit(6.25302620663814e-05),
      shape(2.0) {
    mean_interval = (max_patch_lifetime * R::gammafn(1.0 / shape)) /
                      (shape * sqrt(-log(icdf_limit)));
    set_scale();
  }

  // A regime of any shape, given its mean interval between disturbances.
  // Named, because a second constructor taking a number would read as a
  // lifetime.
  static Weibull_Disturbance_Regime with_mean_interval(double mean_interval,
                                                       double shape) {
    if (!(util::is_finite(mean_interval) && mean_interval > 0.0)) {
      util::stop("A Weibull regime's mean interval must be positive and "
                 "finite, and is " + util::to_string(mean_interval));
    }
    if (!(util::is_finite(shape) && shape > 0.0)) {
      util::stop("A Weibull regime's shape must be positive and finite, and "
                 "is " + util::to_string(shape));
    }
    Weibull_Disturbance_Regime regime;
    regime.mean_interval = mean_interval;
    regime.shape = shape;
    regime.set_scale();
    return regime;
  }

  // The rate of disturbance at a patch age, per year.
  double hazard(double time) const {
    return shape * scale * pow(time, shape - 1);
  }

  // The hazard integrated from age 0 to `time`.
  double cumulative_hazard(double time) const {
    return scale * pow(time, shape);
  }

  // The age at which the cumulative hazard reaches `h`.
  double cumulative_hazard_inverse(double h) const {
    return pow(h / scale, 1 / shape);
  }

  // probability that a patch survives from time 0 to time
  virtual double pr_survival(double time) const {
    return exp(-cumulative_hazard(time));
  }

  // unnormalised patch density
  virtual double density(double time) const {
    return p0 * pr_survival(time);
  }

  // cumulative density function
  double cdf(double time) const {
    return 1 - pr_survival(time);
  }

  // The age a patch survives to with probability p.
  double icdf(double p) const {
    return cumulative_hazard_inverse(-log(p));
  }

  // R accessor for distribution mean
  double r_mean_interval() const {
    return mean_interval;
  }

  double get_shape() const {
    return shape;
  }

private:
  // Unset; with_mean_interval() fills it.
  Weibull_Disturbance_Regime()
    : icdf_limit(NA_REAL), mean_interval(NA_REAL), shape(NA_REAL),
      scale(NA_REAL), p0(NA_REAL) {}

  void set_scale() {
    scale = pow(R::gammafn(1 + 1.0 / shape) / mean_interval, shape);
    p0 = shape * pow(scale, 1.0 / shape) / R::gammafn(1.0 / shape);
  }

  double icdf_limit;
  double mean_interval;
  double shape;
  double scale;
  double p0;
};

}

#endif
