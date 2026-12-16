// Exercise 19.5 (2) and (4): order of convergence of Gauss-Legendre and Radau IIA
// with s stages, and of explicit Runge-Kutta methods.
// Mass-spring system x'' = -x, x(0) = 1, x'(0) = 0, end time T = 2 pi,
// exact solution (cos t, -sin t). Output: rk_convergence.txt with columns
//   method  steps  tau  error
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <numbers>

#include <explicitRK.hpp>
#include <implicitRK.hpp>

using namespace ASC_ode;

class MassSpring : public NonlinearFunction {
public:
  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }
  void evaluate(VectorView<double> x, VectorView<double> f) const override {
    f(0) = x(1);
    f(1) = -x(0);
  }
  void evaluateDeriv(VectorView<double> x,
                     MatrixView<double> df) const override {
    df = 0.0;
    df(0, 1) = 1;
    df(1, 0) = -1;
  }
};

const double T = 2 * std::numbers::pi;

double error(TimeStepper &stepper, int steps) {
  Vector<> y{1.0, 0.0};
  double tau = T / steps;
  for (int i = 0; i < steps; i++)
    stepper.doStep(tau, y);
  return std::hypot(y(0) - std::cos(T), y(1) + std::sin(T));
}

int main() {
  auto rhs = std::make_shared<MassSpring>();
  std::ofstream out("rk_convergence.txt");

  // name, expected order, factory
  std::vector<std::tuple<std::string, int,
                         std::function<std::shared_ptr<TimeStepper>()>>>
      methods;

  for (int s = 1; s <= 4; s++) {
    methods.push_back({"Gauss" + std::to_string(s), 2 * s, [=]() {
                         Vector<> c(s), w(s);
                         GaussLegendre(c, w);
                         auto [a, b] = computeABfromC(c);
                         return std::make_shared<ImplicitRungeKutta>(rhs, a, b, c);
                       }});
    methods.push_back({"Radau" + std::to_string(s), 2 * s - 1, [=]() {
                         Vector<> c(s), w(s);
                         if (s == 1)
                           c(0) = 1.0; // Radau IIA 1 = implicit Euler
                         else
                           GaussRadau(c, w);
                         auto [a, b] = computeABfromC(c);
                         return std::make_shared<ImplicitRungeKutta>(rhs, a, b, c);
                       }});
  }
  methods.push_back({"ExplEuler", 1, [=]() {
                       return std::make_shared<ExplicitRungeKutta>(rhs, EulerA, EulerB, EulerC);
                     }});
  methods.push_back({"Midpoint", 2, [=]() {
                       return std::make_shared<ExplicitRungeKutta>(rhs, MidpointA, MidpointB, MidpointC);
                     }});
  methods.push_back({"Heun", 2, [=]() {
                       return std::make_shared<ExplicitRungeKutta>(rhs, HeunA, HeunB, HeunC);
                     }});
  methods.push_back({"RK4", 4, [=]() {
                       return std::make_shared<ExplicitRungeKutta>(rhs, RK4A, RK4B, RK4C);
                     }});

  // observed order log2(e(tau)/e(tau/2)) for the smallest tau, where the error is
  // still clearly above the rounding errors (1e-11)
  std::cout << "method      expected  observed\n";
  for (auto &[name, order, make] : methods) {
    double observed = 0, eprev = 0;
    for (int steps = 8; steps <= (1 << 17); steps *= 2) {
      auto stepper = make();
      double e = error(*stepper, steps);
      out << name << " " << steps << " " << T / steps << " " << e << "\n";
      if (eprev > 0 && e > 1e-11)
        observed = std::log2(eprev / e);
      eprev = e;
    }
    std::printf("%-10s  %5d     %6.2f\n", name.c_str(), order, observed);
  }
}
