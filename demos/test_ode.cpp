#define _USE_MATH_DEFINES
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>

// Uncomment if your repository uses these namespaces:
// using namespace ASC_ode;
// using namespace nanoblas;

class MassSpring : public NonlinearFunction
{
  double m_mass;
  double m_stiffness;
public:
  MassSpring(double m, double k)
    : m_mass(m), m_stiffness(k) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate(VectorView<double> x, VectorView<double> f) const override
  {
    f(0) = x(1);
    f(1) = -m_stiffness / m_mass * x(0);
  }

  void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0, 1) = 1.0;
    df(1, 0) = -m_stiffness / m_mass;
  }
};

template <typename Stepper>
void runTimeEvolution(const std::string& filename, double tend = 4.0 * M_PI, int steps = 100)
{
  double tau = tend / steps;
  Vector<> y = { 1.0, 0.0 };
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  Stepper stepper(rhs);

  std::ofstream out(filename);
  out << std::setprecision(12);
  out << 0.0 << " " << y(0) << " " << y(1) << "\n";

  for (int i = 0; i < steps; i++)
  {
    stepper.doStep(tau, y);
    out << (i + 1) * tau << " " << y(0) << " " << y(1) << "\n";
  }
}

template <typename Stepper>
double computeError(int N)
{
  double tend = 2.0 * M_PI;
  double tau = tend / N;
  Vector<> y = { 1.0, 0.0 };
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  Stepper stepper(rhs);

  for (int i = 0; i < N; i++)
    stepper.doStep(tau, y);

  return std::hypot(y(0) - 1.0, y(1) - 0.0);
}

int main()
{
  // 1. Time evolution for all four methods
  runTimeEvolution<ExplicitEuler>("output_ee.txt");
  runTimeEvolution<ImprovedEuler>("output_ie.txt");
  runTimeEvolution<ImplicitEuler>("output_impe.txt");
  runTimeEvolution<CrankNicolson>("output_cn.txt");

  // 2. Convergence study for N = 2^4 ... 2^12 at T = 2*pi
  std::ofstream errfile("errors.txt");
  errfile << std::scientific << std::setprecision(10);

  double prev_ee = 0, prev_ie = 0, prev_impe = 0, prev_cn = 0;

  std::cout << "N\t\tp_EE\t\tp_IE\t\tp_ImpE\t\tp_CN\n";
  for (int k = 4; k <= 12; k++)
  {
    int N = 1 << k;
    double tau = (2.0 * M_PI) / N;

    double e_ee   = computeError<ExplicitEuler>(N);
    double e_ie   = computeError<ImprovedEuler>(N);
    double e_impe = computeError<ImplicitEuler>(N);
    double e_cn   = computeError<CrankNicolson>(N);

    errfile << tau << " " << e_ee << " " << e_ie << " " << e_impe << " " << e_cn << "\n";

    if (k > 4)
    {
      std::cout << N << "\t\t"
                << std::fixed << std::setprecision(3)
                << std::log2(prev_ee / e_ee) << "\t\t"
                << std::log2(prev_ie / e_ie) << "\t\t"
                << std::log2(prev_impe / e_impe) << "\t\t"
                << std::log2(prev_cn / e_cn) << "\n";
    }

    prev_ee = e_ee;
    prev_ie = e_ie;
    prev_impe = e_impe;
    prev_cn = e_cn;
  }

  return 0;
}