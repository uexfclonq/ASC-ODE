#ifndef ADAPTIVE_HPP
#define ADAPTIVE_HPP

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <stdexcept>

#include "timestepper.hpp"

namespace ASC_ode {
using namespace nanoblas;

// Norm of the difference of two solutions, used as error estimate.
//  - Euclidean norm (default): ||diff||_2
//  - scaled norm, for components of very different magnitude:
//      ( 1/d sum_k ( diff_k / (atol + rtol * max(|yold_k|, |ynew_k|)) )^2 )^(1/2)
//    this norm should be compared with tol = 1.
struct ErrorNorm {
  bool scaled = false;
  double atol = 1e-8, rtol = 1e-8;

  double operator()(VectorView<double> diff, VectorView<double> yold,
                    VectorView<double> ynew) const {
    size_t d = diff.size();
    double sum = 0;
    for (size_t i = 0; i < d; i++) {
      double e = diff(i);
      if (scaled)
        e /= atol + rtol * std::max(std::abs(yold(i)), std::abs(ynew(i)));
      sum += e * e;
    }
    return scaled ? std::sqrt(sum / d) : std::sqrt(sum);
  }
};

// A time-stepper which also provides an estimate of the local error.
class EmbeddedTimeStepper : public TimeStepper {
protected:
  ErrorNorm m_norm;
  bool m_extrapolate = true;

public:
  using TimeStepper::TimeStepper;

  // advances y by tau (with the more accurate method), returns the estimated
  // local error, i.e. the norm of the difference of the two solutions
  virtual double doStepWithError(double tau, VectorView<double> y) = 0;
  // order p of the method used for the error estimate (the less accurate one).
  // Its local error behaves like C tau^(p+1).
  virtual int order() const = 0;

  void doStep(double tau, VectorView<double> y) override {
    doStepWithError(tau, y);
  }

  // true (default): continue with the more accurate solution (local
  // extrapolation). false: continue with the less accurate solution, the
  // one whose error is estimated. Then the global error is proportional to tol.
  void setLocalExtrapolation(bool on) { m_extrapolate = on; }
  bool localExtrapolation() const { return m_extrapolate; }

  void setEuclideanNorm() { m_norm.scaled = false; }
  void setScaledNorm(double atol, double rtol) {
    m_norm = ErrorNorm{true, atol, rtol};
  }
};

// Error estimate from two independent time-steppers, e.g. implicit Euler
// (p = 1) and Radau IIA (order 3).
// The solution of `low` (order p) is only used for the error estimate, the
// computation goes on with the more accurate solution of `high`.
// If one of the steppers throws (Newton did not converge), y is not changed.
class PairedTimeStepper : public EmbeddedTimeStepper {
  std::shared_ptr<TimeStepper> m_low, m_high;
  int m_p;
  Vector<> m_y1, m_y2, m_diff;

public:
  PairedTimeStepper(std::shared_ptr<NonlinearFunction> rhs,
                    std::shared_ptr<TimeStepper> low,
                    std::shared_ptr<TimeStepper> high, int order_low)
      : EmbeddedTimeStepper(rhs), m_low(low), m_high(high), m_p(order_low),
        m_y1(rhs->dimX()), m_y2(rhs->dimX()), m_diff(rhs->dimX()) {}

  int order() const override { return m_p; }

  double doStepWithError(double tau, VectorView<double> y) override {
    m_y1 = y;
    m_y2 = y;
    m_low->doStep(tau, m_y1);
    m_high->doStep(tau, m_y2);
    for (size_t i = 0; i < m_diff.size(); i++)
      m_diff(i) = m_y2(i) - m_y1(i);
    double errest = m_norm(m_diff, y, m_y2);
    if (m_extrapolate)
      y = m_y2;
    else
      y = m_y1;
    return errest;
  }
};

struct AdaptiveOptions {
  double t0 = 0.0;          // start time
  bool perUnitStep = true;  // accept if errest <= tau*tol (default of the
                            // lecture), otherwise errest <= tol per step
  double safety = 0.9;      // aim at safety*limit in the next step
  double minFactor = 0.2;   // limits for tau_new / tau
  double maxFactor = 5.0;
  double tauMin = 1e-14;    // smaller steps -> exception (relative to tend-t0)
  size_t maxSteps = 100000000;
};

struct AdaptiveStats {
  size_t accepted = 0;
  size_t rejected = 0;        // includes the steps with Newton failure
  size_t newtonFailures = 0;
  size_t total() const { return accepted + rejected; }
};

// Solves y' = f(y) on [t0, tend] with automatic step-size control, starting
// from the step-size tau. On input y is y(t0), on output y(tend).
// callback(t, y) is called for t0 and after every accepted step.
inline AdaptiveStats SolveODE_Adaptive(
    EmbeddedTimeStepper &stepper, double tend, double tau, double tol,
    VectorView<double> y,
    std::function<void(double, VectorView<double>)> callback = nullptr,
    AdaptiveOptions opt = AdaptiveOptions()) {
  AdaptiveStats stats;
  double t = opt.t0;
  Vector<> yold(y.size());
  // errest ~ C tau^(p+1), limit ~ L tau^q  =>  exponent 1/(p+1-q)
  double expo = 1.0 / (stepper.order() + 1 - (opt.perUnitStep ? 1 : 0));
  double taumin = opt.tauMin * (tend - opt.t0);

  if (callback)
    callback(t, y);

  while (t < tend) {
    if (stats.total() >= opt.maxSteps)
      throw std::runtime_error("SolveODE_Adaptive: too many steps");

    double tautry = tau;
    bool last = false;
    if (tautry >= tend - t) { // never step beyond tend
      tautry = tend - t;
      last = true;
    }

    yold = y;
    double errest = 0;
    try {
      errest = stepper.doStepWithError(tautry, y);
    } catch (const std::domain_error &) { // Newton did not converge
      y = yold;
      stats.rejected++;
      stats.newtonFailures++;
      tau = 0.5 * tautry;
      if (tau < taumin)
        throw std::runtime_error(
            "SolveODE_Adaptive: step size too small (Newton)");
      continue;
    }

    double limit = opt.perUnitStep ? tautry * tol : tol;
    double factor = opt.minFactor; // also for errest = inf or nan
    if (std::isfinite(errest))
      factor = errest > 0 ? opt.safety * std::pow(limit / errest, expo)
                          : opt.maxFactor;
    factor = std::clamp(factor, opt.minFactor, opt.maxFactor);

    if (errest <= limit) { // accept, y is already the new solution
      t = last ? tend : t + tautry;
      stats.accepted++;
      tau = tautry * factor;
      if (callback)
        callback(t, y);
    } else { // reject, go back
      y = yold;
      stats.rejected++;
      tau = tautry * std::min(factor, opt.safety);
      if (tau < taumin)
        throw std::runtime_error("SolveODE_Adaptive: step size too small");
    }
  }
  return stats;
}

} // namespace ASC_ode

#endif // ADAPTIVE_HPP
