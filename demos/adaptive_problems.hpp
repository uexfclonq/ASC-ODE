// Test problems for the exercises of section 20 (automatic step-size control)
#ifndef ADAPTIVE_PROBLEMS_HPP
#define ADAPTIVE_PROBLEMS_HPP

#include <cmath>

#include <nonlinfunc.hpp>

using namespace ASC_ode;

// pendulum  theta'' = -sin(theta),  y = (theta, omega)
class Pendulum : public NonlinearFunction {
public:
  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }
  void evaluate(VectorView<double> x, VectorView<double> f) const override {
    f(0) = x(1);
    f(1) = -std::sin(x(0));
  }
  void evaluateDeriv(VectorView<double> x,
                     MatrixView<double> df) const override {
    df = 0.0;
    df(0, 1) = 1;
    df(1, 0) = -std::cos(x(0));
  }
};

// Arenstorf orbit (section 20.5.1), y = (x1, x2, x1', x2')
class Arenstorf : public NonlinearFunction {
public:
  static constexpr double mu = 0.012277471;
  static constexpr double muh = 1 - mu;
  static constexpr double T = 17.0652165601579625588917206249; // exact period
  static constexpr double kmPerUnit = 384000.0; // mean earth-moon distance

  static void initial(VectorView<double> y) {
    y(0) = 0.994;
    y(1) = 0.0;
    y(2) = 0.0;
    y(3) = -2.0015851063790825;
  }

  size_t dimX() const override { return 4; }
  size_t dimF() const override { return 4; }
  void evaluate(VectorView<double> y, VectorView<double> f) const override {
    double x1 = y(0), x2 = y(1);
    double r1 = (x1 + mu) * (x1 + mu) + x2 * x2;
    double r2 = (x1 - muh) * (x1 - muh) + x2 * x2;
    double N1 = r1 * std::sqrt(r1), N2 = r2 * std::sqrt(r2);
    f(0) = y(2);
    f(1) = y(3);
    f(2) = x1 + 2 * y(3) - muh * (x1 + mu) / N1 - mu * (x1 - muh) / N2;
    f(3) = x2 - 2 * y(2) - muh * x2 / N1 - mu * x2 / N2;
  }
  void evaluateDeriv(VectorView<double> y,
                     MatrixView<double> df) const override {
    double x1 = y(0), x2 = y(1);
    double r1 = (x1 + mu) * (x1 + mu) + x2 * x2;
    double r2 = (x1 - muh) * (x1 - muh) + x2 * x2;
    double N1 = r1 * std::sqrt(r1), N2 = r2 * std::sqrt(r2);
    double M1 = r1 * N1, M2 = r2 * N2; // r^(5/2)
    double a1 = x1 + mu, a2 = x1 - muh;
    df = 0.0;
    df(0, 2) = 1;
    df(1, 3) = 1;
    df(2, 0) = 1 - muh * (1 / N1 - 3 * a1 * a1 / M1) -
               mu * (1 / N2 - 3 * a2 * a2 / M2);
    df(2, 1) = muh * 3 * a1 * x2 / M1 + mu * 3 * a2 * x2 / M2;
    df(2, 3) = 2;
    df(3, 0) = muh * 3 * x2 * a1 / M1 + mu * 3 * x2 * a2 / M2;
    df(3, 1) = 1 - muh * (1 / N1 - 3 * x2 * x2 / M1) -
               mu * (1 / N2 - 3 * x2 * x2 / M2);
    df(3, 2) = -2;
  }
};

// Oregonator (section 20.5.2), Belousov-Zhabotinsky reaction, stiff
class Oregonator : public NonlinearFunction {
public:
  static constexpr double k1 = 1.34, k2 = 1.6e9, k3 = 8.0e3, k4 = 4.0e7,
                          k5 = 1.0;

  static void initial(VectorView<double> c) {
    c(0) = 0.05;
    c(1) = 1e-4;
    c(2) = 1e-10;
    c(3) = 0.1;
    c(4) = 1e-4;
  }

  size_t dimX() const override { return 5; }
  size_t dimF() const override { return 5; }
  void evaluate(VectorView<double> c, VectorView<double> f) const override {
    double c1 = c(0), c2 = c(1), c3 = c(2), c5 = c(4);
    f(0) = -k1 * c1 * c2 - k3 * c1 * c3 + k4 * c3 * c3;
    f(1) = -k1 * c1 * c2 - k2 * c2 * c3 + k5 * c5;
    f(2) = k1 * c1 * c2 - k2 * c2 * c3 + k3 * c1 * c3 - 2 * k4 * c3 * c3;
    f(3) = k1 * c1 * c2 + 2 * k2 * c2 * c3 + k4 * c3 * c3;
    f(4) = k3 * c1 * c3 - k5 * c5;
  }
  void evaluateDeriv(VectorView<double> c,
                     MatrixView<double> df) const override {
    double c1 = c(0), c2 = c(1), c3 = c(2);
    df = 0.0;
    df(0, 0) = -k1 * c2 - k3 * c3;
    df(0, 1) = -k1 * c1;
    df(0, 2) = -k3 * c1 + 2 * k4 * c3;
    df(1, 0) = -k1 * c2;
    df(1, 1) = -k1 * c1 - k2 * c3;
    df(1, 2) = -k2 * c2;
    df(1, 4) = k5;
    df(2, 0) = k1 * c2 + k3 * c3;
    df(2, 1) = k1 * c1 - k2 * c3;
    df(2, 2) = -k2 * c2 + k3 * c1 - 4 * k4 * c3;
    df(3, 0) = k1 * c2;
    df(3, 1) = k1 * c1 + 2 * k2 * c3;
    df(3, 2) = 2 * k2 * c2 + 2 * k4 * c3;
    df(4, 0) = k3 * c3;
    df(4, 2) = k3 * c1;
    df(4, 4) = -k5;
  }
};

#endif
