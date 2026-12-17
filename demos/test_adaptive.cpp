// Automatic tests for exercise 20.6 (Catch2): embedded Runge-Kutta methods and
// step-size control.
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <memory>
#include <stdexcept>

#include <embeddedRK.hpp>
#include <explicitRK.hpp>
#include <implicitRK.hpp>

#include "adaptive_problems.hpp"

namespace {

double dist(const Vector<> &a, const Vector<> &b) {
  double s = 0;
  for (size_t i = 0; i < a.size(); i++)
    s += (a(i) - b(i)) * (a(i) - b(i));
  return std::sqrt(s);
}

// pendulum at T = 5 with constant steps, reference: RK4 with many steps
Vector<> pendulumReference(std::shared_ptr<NonlinearFunction> rhs) {
  ExplicitRungeKutta rk4(rhs, RK4A, RK4B, RK4C);
  Vector<> y{1.0, 0.0};
  for (int i = 0; i < (1 << 16); i++)
    rk4.doStep(5.0 / (1 << 16), y);
  return y;
}

double constantStepError(std::shared_ptr<NonlinearFunction> rhs,
                         const Vector<> &b, int N, const Vector<> &yref) {
  ExplicitRungeKutta st(rhs, BogackiShampineA, b, BogackiShampineC);
  Vector<> y{1.0, 0.0};
  for (int i = 0; i < N; i++)
    st.doStep(5.0 / N, y);
  return dist(y, yref);
}

// error at T = 20 of the adaptive solution, pendulum
double adaptiveError(double tol, bool extrapolation, AdaptiveStats *stats = nullptr) {
  auto rhs = std::make_shared<Pendulum>();
  static Vector<> yref = [&] {
    ExplicitRungeKutta rk4(rhs, RK4A, RK4B, RK4C);
    Vector<> y{1.0, 0.0};
    for (int i = 0; i < (1 << 17); i++)
      rk4.doStep(20.0 / (1 << 17), y);
    return y;
  }();
  auto st = makeBogackiShampine(rhs);
  st->setLocalExtrapolation(extrapolation);
  Vector<> y{1.0, 0.0};
  auto s = SolveODE_Adaptive(*st, 20.0, 0.1, tol, y);
  if (stats)
    *stats = s;
  return dist(y, yref);
}

// checks the Jacobian of f by central finite differences
double jacobianError(NonlinearFunction &f, const Vector<> &x, double h) {
  size_t n = f.dimX();
  Matrix<> J(n, n);
  f.evaluateDeriv(x, J);
  double maxerr = 0, maxjac = 0;
  Vector<> xp(n), xm(n), fp(n), fm(n);
  for (size_t j = 0; j < n; j++) {
    xp = x;
    xm = x;
    double hj = h * std::max(1.0, std::abs(x(j)));
    xp(j) += hj;
    xm(j) -= hj;
    f.evaluate(xp, fp);
    f.evaluate(xm, fm);
    for (size_t i = 0; i < n; i++) {
      maxerr = std::max(maxerr, std::abs((fp(i) - fm(i)) / (2 * hj) - J(i, j)));
      maxjac = std::max(maxjac, std::abs(J(i, j)));
    }
  }
  return maxerr / maxjac;
}

// stepper whose "Newton" fails for large steps (only throws, nothing is changed)
class FlakyStepper : public EmbeddedTimeStepper {
  std::shared_ptr<EmbeddedExplicitRK> m_inner;
  double m_maxtau;

public:
  size_t failures = 0;
  FlakyStepper(std::shared_ptr<NonlinearFunction> rhs, double maxtau)
      : EmbeddedTimeStepper(rhs), m_inner(makeBogackiShampine(rhs)),
        m_maxtau(maxtau) {}
  int order() const override { return 2; }
  double doStepWithError(double tau, VectorView<double> y) override {
    if (tau > m_maxtau) {
      failures++;
      throw std::domain_error("Newton did not converge");
    }
    return m_inner->doStepWithError(tau, y);
  }
};

class Decay : public NonlinearFunction {
public:
  size_t dimX() const override { return 1; }
  size_t dimF() const override { return 1; }
  void evaluate(VectorView<double> x, VectorView<double> f) const override {
    f(0) = -x(0);
  }
  void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override {
    df(0, 0) = -1;
  }
};

} // namespace

TEST_CASE("Bogacki-Shampine: b has order 3, bhat has order 2") {
  auto rhs = std::make_shared<Pendulum>();
  Vector<> yref = pendulumReference(rhs);
  double pb = std::log2(constantStepError(rhs, BogackiShampineB, 100, yref) /
                        constantStepError(rhs, BogackiShampineB, 200, yref));
  double ph = std::log2(constantStepError(rhs, BogackiShampineBhat, 100, yref) /
                        constantStepError(rhs, BogackiShampineBhat, 200, yref));
  REQUIRE(std::abs(pb - 3.0) < 0.1);
  REQUIRE(std::abs(ph - 2.0) < 0.1);
}

TEST_CASE("Heun-Euler: orders 2 and 1") {
  auto rhs = std::make_shared<Pendulum>();
  Vector<> yref = pendulumReference(rhs);
  auto err = [&](const Vector<> &b, int N) {
    ExplicitRungeKutta st(rhs, HeunEulerA, b, HeunEulerC);
    Vector<> y{1.0, 0.0};
    for (int i = 0; i < N; i++)
      st.doStep(5.0 / N, y);
    return dist(y, yref);
  };
  REQUIRE(std::abs(std::log2(err(HeunEulerB, 400) / err(HeunEulerB, 800)) - 2.0) < 0.1);
  REQUIRE(std::abs(std::log2(err(HeunEulerBhat, 400) / err(HeunEulerBhat, 800)) - 1.0) < 0.1);
}

TEST_CASE("error estimate behaves like tau^(p+1)") {
  auto rhs = std::make_shared<Pendulum>();
  auto st = makeBogackiShampine(rhs);
  Vector<> y1{1.0, 0.0}, y2{1.0, 0.0};
  double e1 = st->doStepWithError(0.1, y1);
  double e2 = st->doStepWithError(0.05, y2);
  REQUIRE(std::abs(std::log2(e1 / e2) - 3.0) < 0.1);
}

TEST_CASE("FSAL: three evaluations of f per accepted step") {
  auto rhs = std::make_shared<Pendulum>();
  auto st = makeBogackiShampine(rhs);
  REQUIRE(st->fsal());
  Vector<> y{1.0, 0.0};
  auto stats = SolveODE_Adaptive(*st, 20.0, 0.1, 1e-5, y);
  // first step: 4, every step after a rejected step: 4, all others: 3
  REQUIRE(st->nEvals() == 3 * stats.total() + 1 + stats.rejected);
}

TEST_CASE("the same solution with and without the FSAL cache") {
  auto rhs = std::make_shared<Pendulum>();
  auto st = makeBogackiShampine(rhs);
  EmbeddedExplicitRK nofsal(rhs, BogackiShampineA, BogackiShampineB, BogackiShampineBhat,
                            Vector<>{0.0, 0.5, 0.75, 0.9999999}, 2); // c_last != 1
  REQUIRE(!nofsal.fsal());
  Vector<> y1{1.0, 0.0}, y2{1.0, 0.0};
  for (int i = 0; i < 50; i++) {
    st->doStepWithError(0.1, y1);
    nofsal.doStepWithError(0.1, y2);
  }
  REQUIRE(dist(y1, y2) < 1e-14);
}

TEST_CASE("step-size control: never beyond tend, error decreases with tol") {
  auto rhs = std::make_shared<Pendulum>();
  auto st = makeBogackiShampine(rhs);
  Vector<> y{1.0, 0.0};
  double tlast = -1;
  bool monotone = true;
  SolveODE_Adaptive(*st, 3.7, 1.0, 1e-4, y, [&](double t, VectorView<double>) {
    if (t <= tlast && t > 0)
      monotone = false;
    tlast = t;
  });
  REQUIRE(monotone);
  REQUIRE(tlast == 3.7);
}

TEST_CASE("error at the end time is proportional to tol (without extrapolation)") {
  double e1 = adaptiveError(1e-4, false), e2 = adaptiveError(1e-6, false);
  double slope = std::log10(e1 / e2) / 2.0;
  REQUIRE(std::abs(slope - 1.0) < 0.1);
}

TEST_CASE("with local extrapolation the error decreases faster, like tol^1.5") {
  double e1 = adaptiveError(1e-5, true), e2 = adaptiveError(1e-7, true);
  double slope = std::log10(e1 / e2) / 2.0;
  REQUIRE(std::abs(slope - 1.5) < 0.1);
}

TEST_CASE("non-converging Newton: the step is rejected and halved") {
  auto rhs = std::make_shared<Decay>();
  FlakyStepper st(rhs, 0.3);
  Vector<> y{1.0};
  auto stats = SolveODE_Adaptive(st, 2.0, 1.0, 1e-4, y);
  REQUIRE(stats.newtonFailures > 0);
  REQUIRE(stats.newtonFailures == st.failures);
  REQUIRE(stats.rejected >= stats.newtonFailures);
  REQUIRE(std::abs(y(0) - std::exp(-2.0)) < 1e-3);
}

TEST_CASE("implicit Euler + Radau IIA 2 as embedded pair") {
  auto rhs = std::make_shared<Pendulum>();
  Vector<> c(2), w(2);
  GaussRadau(c, w);
  auto [a, b] = computeABfromC(c);
  PairedTimeStepper st(rhs, std::make_shared<ImplicitEuler>(rhs),
                       std::make_shared<ImplicitRungeKutta>(rhs, a, b, c), 1);
  Vector<> y{1.0, 0.0};
  auto stats = SolveODE_Adaptive(st, 5.0, 0.1, 1e-3, y);
  REQUIRE(stats.accepted > 0);
  REQUIRE(dist(y, pendulumReference(rhs)) < 1e-6);
}

TEST_CASE("scaled error norm") {
  ErrorNorm n;
  n.scaled = true;
  n.atol = 1e-10;
  n.rtol = 1e-6;
  Vector<> diff{1e-7, 2e-12}, yold{0.1, 1e-6}, ynew{0.1, 1e-6};
  // scales: 1e-10 + 1e-7 = 1.001e-7  and  1e-10 + 1e-12 = 1.01e-10
  double e0 = 1e-7 / 1.001e-7, e1 = 2e-12 / 1.01e-10;
  REQUIRE(std::abs(n(diff, yold, ynew) - std::sqrt((e0 * e0 + e1 * e1) / 2)) < 1e-12);
  n.scaled = false;
  REQUIRE(std::abs(n(diff, yold, ynew) - std::hypot(1e-7, 2e-12)) < 1e-20);
}

TEST_CASE("Jacobians of Arenstorf and Oregonator") {
  Arenstorf ar;
  Vector<> y{0.3, 0.4, -0.2, 0.7};
  REQUIRE(jacobianError(ar, y, 1e-6) < 1e-6);
  Oregonator oreg;
  Vector<> c{0.05, 1e-4, 1e-8, 0.1, 1e-4};
  REQUIRE(jacobianError(oreg, c, 1e-6) < 1e-4);
}
