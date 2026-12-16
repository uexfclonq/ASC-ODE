// Exercise 19.5: compare Runge-Kutta methods over a long time.
// Mass-spring x'' = -x over 50 periods with a large time-step tau = 0.5:
// energy E = (x^2 + v^2)/2, exact value 0.5.  Output: rk_compare.txt
//   columns: t  E(RK4)  E(Gauss2)  E(Radau2)  E(Gauss3)  E(Radau3)
#include <fstream>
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

std::shared_ptr<TimeStepper> implicitRK(std::shared_ptr<NonlinearFunction> rhs,
                                        int s, bool radau) {
  Vector<> c(s), w(s);
  if (radau) GaussRadau(c, w);
  else GaussLegendre(c, w);
  auto [a, b] = computeABfromC(c);
  return std::make_shared<ImplicitRungeKutta>(rhs, a, b, c);
}

int main() {
  auto rhs = std::make_shared<MassSpring>();
  std::vector<std::shared_ptr<TimeStepper>> steppers = {
      std::make_shared<ExplicitRungeKutta>(rhs, RK4A, RK4B, RK4C),
      implicitRK(rhs, 2, false), implicitRK(rhs, 2, true),
      implicitRK(rhs, 3, false), implicitRK(rhs, 3, true)};
  std::vector<Vector<>> y(steppers.size(), Vector<>{1.0, 0.0});

  double tau = 0.5, tend = 50 * 2 * std::numbers::pi;
  int steps = int(tend / tau);
  std::ofstream out("rk_compare.txt");
  for (int i = 0; i <= steps; i++) {
    out << i * tau;
    for (size_t m = 0; m < steppers.size(); m++) {
      out << " " << 0.5 * (y[m](0) * y[m](0) + y[m](1) * y[m](1));
      steppers[m]->doStep(tau, y[m]);
    }
    out << "\n";
  }
  std::cout << "energy after " << steps << " steps (exact 0.5):"
            << "\n  RK4    " << 0.5 * (y[0](0) * y[0](0) + y[0](1) * y[0](1))
            << "\n  Gauss2 " << 0.5 * (y[1](0) * y[1](0) + y[1](1) * y[1](1))
            << "\n  Radau2 " << 0.5 * (y[2](0) * y[2](0) + y[2](1) * y[2](1))
            << "\n  Gauss3 " << 0.5 * (y[3](0) * y[3](0) + y[3](1) * y[3](1))
            << "\n  Radau3 " << 0.5 * (y[4](0) * y[4](0) + y[4](1) * y[4](1))
            << std::endl;
}
