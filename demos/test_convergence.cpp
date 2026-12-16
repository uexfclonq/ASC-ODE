#define _USE_MATH_DEFINES
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <memory>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>

// using namespace ASC_ode;
// using namespace nanoblas;

class MassSpring : public NonlinearFunction
{
  double m_mass, m_stiffness;
public:
  MassSpring(double m, double k) : m_mass(m), m_stiffness(k) {}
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
double runMassSpringError(int N)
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

template <typename Stepper>
void checkOrder(double expected_order)
{
  double e_coarse = runMassSpringError<Stepper>(1 << 10);
  double e_fine   = runMassSpringError<Stepper>(1 << 11);
  double p = std::log2(e_coarse / e_fine);
  REQUIRE(std::abs(p - expected_order) < 0.1);
}

TEST_CASE("Convergence orders for mass-spring system")
{
  checkOrder<ExplicitEuler>(1.0);
  checkOrder<ImplicitEuler>(1.0);
  checkOrder<ImprovedEuler>(2.0);
  checkOrder<CrankNicolson>(2.0);
}