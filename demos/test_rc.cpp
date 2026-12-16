#define _USE_MATH_DEFINES
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>

// using namespace ASC_ode;
// using namespace nanoblas;

class RCCircuit : public NonlinearFunction
{
  double m_R;
  double m_C;
public:
  RCCircuit(double R, double C) : m_R(R), m_C(C) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  // Autonomous form: y(0) = U_C, y(1) = t
  void evaluate(VectorView<double> x, VectorView<double> f) const override
  {
    f(0) = (std::cos(100.0 * M_PI * x(1)) - x(0)) / (m_R * m_C);
    f(1) = 1.0;
  }

  void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0, 0) = -1.0 / (m_R * m_C);
    df(0, 1) = (-100.0 * M_PI * std::sin(100.0 * M_PI * x(1))) / (m_R * m_C);
  }
};

template <typename Stepper>
void runRC(const std::string& filename, double R, double C, double tend, int steps)
{
  double tau = tend / steps;
  Vector<> y = { 0.0, 0.0 }; // U_C(0) = 0, t(0) = 0
  auto rhs = std::make_shared<RCCircuit>(R, C);
  Stepper stepper(rhs);

  std::ofstream out(filename);
  out << std::setprecision(12);
  out << y(1) << " " << y(0) << "\n";

  for (int i = 0; i < steps; i++)
  {
    stepper.doStep(tau, y);
    out << y(1) << " " << y(0) << "\n";
  }
}

int main()
{
  // Non-stiff case: R = 1, C = 1
  runRC<ExplicitEuler>("rc_nonstiff_ee.txt", 1.0, 1.0, 0.1, 200);
  runRC<ImplicitEuler>("rc_nonstiff_impe.txt", 1.0, 1.0, 0.1, 200);
  runRC<CrankNicolson>("rc_nonstiff_cn.txt", 1.0, 1.0, 0.1, 200);

  // Stiff case: R = 100, C = 1e-6 (RC = 1e-4, eigenvalue lambda = -1e4)
  runRC<ExplicitEuler>("rc_stiff_ee.txt", 100.0, 1e-6, 0.05, 100);
  runRC<ImplicitEuler>("rc_stiff_impe.txt", 100.0, 1e-6, 0.05, 100);
  runRC<CrankNicolson>("rc_stiff_cn.txt", 100.0, 1e-6, 0.05, 100);

  std::cout << "RC circuit simulations finished.\n";
  return 0;
}