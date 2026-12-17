// Exercise 20.6 (4): Arenstorf orbit with automatic step-size control.
// The orbit is periodic, so the exact solution at the period T is the initial
// value. Accuracy wanted: |x(T) - x(0)| <= 1 km (unit of length: 384000 km).
//  1. Bogacki-Shampine with step-size control for several tolerances
//  2. the orbit and tau(t) for the largest tolerance reaching 1 km
//  3. classical RK4 with constant steps: how many steps for 1 km?
// Output: adaptive_arenstorf_table.txt (tol, steps, evals, error in km),
//         adaptive_arenstorf.txt (t x1 x2 tau of the step starting at t),
//         adaptive_arenstorf_rk4.txt (N, evals, error in km)
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>

#include <embeddedRK.hpp>
#include <explicitRK.hpp>

#include "adaptive_problems.hpp"

double errorKm(const Vector<> &y) {
  Vector<> y0(4);
  Arenstorf::initial(y0);
  return std::hypot(y(0) - y0(0), y(1) - y0(1)) * Arenstorf::kmPerUnit;
}

double rk4Error(std::shared_ptr<NonlinearFunction> rhs, long N) {
  ExplicitRungeKutta rk4(rhs, RK4A, RK4B, RK4C);
  Vector<> y(4);
  Arenstorf::initial(y);
  for (long i = 0; i < N; i++)
    rk4.doStep(Arenstorf::T / N, y);
  return errorKm(y);
}

int main() {
  auto rhs = std::make_shared<Arenstorf>();
  double T = Arenstorf::T;

  // 1. adaptive Bogacki-Shampine
  std::ofstream tab("adaptive_arenstorf_table.txt");
  tab << std::setprecision(10);
  std::cout << std::scientific << std::setprecision(3);
  std::cout << "Bogacki-Shampine with step-size control, T = " << T << "\n"
            << "   tol       accepted rejected  f-evals   error [km]\n";
  double besttol = 0;
  size_t bestsum = 0;
  for (double tol = 1e-1; tol > 0.9e-8; tol /= std::sqrt(10.0)) {
    auto st = makeBogackiShampine(rhs);
    Vector<> y(4);
    Arenstorf::initial(y);
    auto stats = SolveODE_Adaptive(*st, T, 0.01, tol, y);
    double err = errorKm(y);
    tab << tol << " " << stats.accepted << " " << stats.rejected << " "
        << st->nEvals() << " " << err << "\n";
    std::cout << "  " << tol << "  " << std::setw(8) << stats.accepted << " "
              << std::setw(8) << stats.rejected << " " << std::setw(8)
              << st->nEvals() << "   " << err << "\n";
    if (err <= 1.0 && besttol == 0) {
      besttol = tol;
      bestsum = st->nEvals();
    }
  }
  std::cout << "largest tol of this list with error <= 1 km: " << besttol
            << " (" << bestsum << " evaluations of f)\n";

  // 2. orbit and step-size for this tolerance
  {
    auto st = makeBogackiShampine(rhs);
    Vector<> y(4);
    Arenstorf::initial(y);
    std::ofstream out("adaptive_arenstorf.txt");
    out << std::setprecision(10);
    double tprev = 0;
    Vector<> yprev(4);
    Arenstorf::initial(yprev);
    SolveODE_Adaptive(*st, T, 0.01, besttol, y,
                      [&](double t, VectorView<double> yy) {
                        if (t > 0)
                          out << tprev << " " << yprev(0) << " " << yprev(1)
                              << " " << t - tprev << "\n";
                        tprev = t;
                        yprev = yy;
                      });
    out << T << " " << y(0) << " " << y(1) << " 0\n";
  }

  // 3. RK4 with constant steps
  std::ofstream tab4("adaptive_arenstorf_rk4.txt");
  tab4 << std::setprecision(10);
  std::cout << "\nclassical RK4 with constant step\n"
            << "       N    f-evals   error [km]\n";
  long N = 100;
  while (rk4Error(rhs, N) > 1.0) {
    tab4 << N << " " << 4 * N << " " << rk4Error(rhs, N) << "\n";
    std::cout << std::setw(8) << N << " " << std::setw(10) << 4 * N << "   "
              << rk4Error(rhs, N) << "\n";
    N *= 2;
  }
  // bisection between N/2 (error > 1 km) and N (error <= 1 km)
  long lo = N / 2, hi = N;
  while (hi - lo > 1) {
    long mid = (lo + hi) / 2;
    if (rk4Error(rhs, mid) > 1.0)
      lo = mid;
    else
      hi = mid;
  }
  // the error of RK4 is not monotone for small N: check the neighbours
  std::cout << "smallest N found by bisection with error <= 1 km: " << hi
            << " (error " << rk4Error(rhs, hi) << " km, " << 4 * hi
            << " f-evals)\n";
  bool ok = true;
  for (long n = hi; n < hi + 200; n++)
    if (rk4Error(rhs, n) > 1.0)
      ok = false;
  std::cout << "all N in [" << hi << ", " << hi + 199
            << "] have error <= 1 km: " << std::boolalpha << ok << "\n";
  tab4 << hi << " " << 4 * hi << " " << rk4Error(rhs, hi) << "\n";
}
