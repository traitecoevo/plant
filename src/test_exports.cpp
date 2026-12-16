#include <plant/numerics/fp_contract.h>
#include <plant/models/stem_hydraulics.h>
#include <plant/numerics/gradient.h>
#include <odelia/root_find.hpp>
#include <plant/util.h>
#include <plant/util_post_rcpp.h> // RFunctionWrapper
#include <Rcpp.h>
#include <plant/models/resource_spline.h>
#include <plant/models/tf24_model.h>
#include <plant/parallel.h>
#include <array>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <mutex>
#include <set>
#include <thread>

// Test-only entry points, reachable as plant:::test_*() and not
// roxygen-exported, so the unit tests can exercise these functions directly.

// a * b + c as this build compiles it, for the test that the compiler has not
// fused the two operations into one (plant/numerics/fp_contract.h).
// [[Rcpp::export]]
double test_multiply_add(double a, double b, double c) {
  return a * b + c;
}

// [[Rcpp::export]]
double test_gradient_fd1(Rcpp::Function f, double x, double dx,
                         int direction, double fx=NA_REAL) {
  using namespace plant::util;
  if (is_finite(fx)) {
    return gradient_fd(RFunctionWrapper(f), x, dx, fx, direction);
  } else {
    return gradient_fd(RFunctionWrapper(f), x, dx, direction);
  }
}

// [[Rcpp::export]]
double test_gradient_richardson(Rcpp::Function f, double x, double d,
                                size_t r) {
  using namespace plant::util;
  return gradient_richardson(RFunctionWrapper(f), x, d, r);
}

// Exposes the closed-form stem path integral, so that
// tests/testthat/test-tf24-stem-hydraulics.R can exercise the function directly
// without constructing a strategy -- which is what makes the bit-identity
// assertion cheap enough to run over a grid of heights.

// [[Rcpp::export]]
double test_stem_effective_path_length(double L_top, double L_tip, double beta) {
  return plant::stem_hydraulics::effective_path_length(L_top, L_tip, beta);
}

// [[Rcpp::export]]
double test_uniroot(Rcpp::Function f, double min, double max) {
  const double tol = 1e-6;
  return odelia::root::toms748(plant::util::RFunctionWrapper(f), min, max,
                               {tol, tol});
}

// The light field's floor, read through the spline every model's field is read
// through: its values at `heights`, at double and at a tangent scalar, and how
// often the floor fired on each path. The tangent field shares the double one's
// differentiated tally, as a rebound environment's field does.
// [[Rcpp::export]]
Rcpp::List test_light_field_floor(std::vector<double> state,
                                  std::vector<double> heights) {
  using tangent = odelia::ode::tangent_scalar<double>;
  plant::ResourceSpline<double> field;
  field.r_init_interpolators(state);
  plant::ResourceSpline<tangent> active;
  active.r_init_interpolators(state);
  active.clamps.differentiated = field.clamps.differentiated;
  std::vector<double> value, value_active;
  for (const double h : heights) {
    value.push_back(field.get_value_at_height(h));
    value_active.push_back(
        odelia::util::to_passive(active.get_value_at_height(tangent(h))));
  }
  const int site = plant::CLAMP_LIGHT_FIELD_FLOOR;
  return Rcpp::List::create(
      Rcpp::_["value"] = value, Rcpp::_["value_active"] = value_active,
      Rcpp::_["forward"] = static_cast<double>(field.clamps.forward[site]),
      Rcpp::_["differentiated"] =
          static_cast<double>((*field.clamps.differentiated)[site]),
      Rcpp::_["forward_at_tangent"] =
          static_cast<double>(active.clamps.forward[site]));
}

// Which exception stop() and check_length() raise on a thread that is rating
// cohorts as a worker, and on one that is not.
// [[Rcpp::export]]
Rcpp::CharacterVector test_stop_as_worker() {
  auto raised = [](auto&& raise) -> std::string {
    try {
      raise();
    } catch (const Rcpp::exception&) {
      return "Rcpp::exception";
    } catch (const std::runtime_error&) {
      return "std::runtime_error";
    } catch (...) {
      return "another exception";
    }
    return "nothing";
  };
  auto stop = []() { plant::util::stop("a stop"); };
  plant::util::worker_context context;
  const std::string plain = raised(stop);
  plant::util::set_current_worker(&context);
  const std::string as_worker = raised(stop);
  const std::string length_as_worker =
    raised([]() { plant::util::check_length(1, 2); });
  plant::util::set_current_worker(nullptr);
  return Rcpp::CharacterVector::create(
    Rcpp::Named("stop") = plain,
    Rcpp::Named("stop_as_worker") = as_worker,
    Rcpp::Named("check_length_as_worker") = length_as_worker,
    Rcpp::Named("stop_afterwards") = raised(stop));
}

// Four numbers that a thread's floating-point settings decide: a quotient in
// double, the digits a long double quotient keeps beyond a double's, and two
// C library functions. Computed on the calling thread as it is, on a thread
// started plainly, and then, with the caller rounding upwards, on the caller
// and on threads the cohort loop's seam hands work to. `off_caller` counts the
// ranges that ran on another thread than the caller's, `off_caller_same` those
// of them that got the caller's numbers, and `worker` is the first's numbers.
//
// The sums are in a function of their own that is never inlined: a compiler
// takes the rounding mode for the default one, and is free to do an inlined
// sum before the call that changes the mode.
namespace {
using numbers = std::array<double, 4>;
[[gnu::noinline]] numbers float_settings_probe() {
  volatile double one = 1.0, three = 3.0, x = 1.7, y = 2.3;
  volatile long double wide_one = 1.0L, wide_three = 3.0L;
  const long double wide = wide_one / wide_three;
  const double narrowed = static_cast<double>(wide);
  return {one / three,
          static_cast<double>((wide - static_cast<long double>(narrowed)) *
                              1e20L),
          std::pow(x, y), std::exp(y)};
}
}  // namespace
// [[Rcpp::export]]
Rcpp::List test_worker_arithmetic() {
  auto probe = []() { return float_settings_probe(); };
  auto as_r = [](const numbers& v) {
    return Rcpp::NumericVector(v.begin(), v.end());
  };

  const numbers plain = probe();
  numbers fresh{};
  std::thread([&]() { fresh = probe(); }).join();

  const int rounding = std::fegetround();
  std::fesetround(FE_UPWARD);
  const numbers caller = probe();
  const std::thread::id here = std::this_thread::get_id();
  std::mutex guard;
  std::condition_variable another;
  std::set<std::thread::id> seen;
  std::vector<numbers> off_caller;
  if (plant::parallel::threads_available()) {
    // Each range waits a moment for a second thread to turn up, so that the
    // caller does not finish the lot before one has taken any.
    plant::parallel::run_on_threads(
        16, 2, 1, [&](std::size_t, std::size_t, std::size_t) {
          const numbers got = probe();
          std::unique_lock<std::mutex> lock(guard);
          seen.insert(std::this_thread::get_id());
          if (std::this_thread::get_id() != here) {
            off_caller.push_back(got);
          }
          another.notify_all();
          another.wait_for(lock, std::chrono::milliseconds(250),
                           [&]() { return seen.size() > 1; });
        });
  }
  std::fesetround(rounding);

  int same = 0;
  for (const numbers& got : off_caller) {
    same += got == caller;
  }
  return Rcpp::List::create(
      Rcpp::_["plain"] = as_r(plain), Rcpp::_["fresh"] = as_r(fresh),
      Rcpp::_["caller"] = as_r(caller),
      Rcpp::_["worker"] = as_r(off_caller.empty() ? numbers{} : off_caller[0]),
      Rcpp::_["off_caller"] = static_cast<int>(off_caller.size()),
      Rcpp::_["off_caller_same"] = same);
}
