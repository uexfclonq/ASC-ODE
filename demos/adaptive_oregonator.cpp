// Exercise 20.6 (5): Oregonator (stiff) on [0, 300], scaled error norm
//   ( 1/d sum ( (y2-y1)_k / (atol + rtol |y_k|) )^2 )^(1/2) <= 1.
// Compare the number of steps of
//   - the explicit Bogacki-Shampine pair, and
//   - the implicit pair implicit Euler (p=1) / Radau IIA with 2 stages.
// Output: adaptive_oregonator_<name>.txt  columns: t c1..c5 tau
// (accepted steps, thinned to at most one point per 0.05 time units)
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

#include <embeddedRK.hpp>
#include <implicitRK.hpp>

#include "adaptive_problems.hpp"

std::shared_ptr<TimeStepper> radauIIA(std::shared_ptr<NonlinearFunction> rhs,
                                      int s) {
  Vector<> c(s), w(s);
  GaussRadau(c, w);
  auto [a, b] = computeABfromC(c);
  return std::make_shared<ImplicitRungeKutta>(rhs, a, b, c);
}

AdaptiveStats run(EmbeddedTimeStepper &st, double atol, double rtol,
                  double tend, const std::string &file, Vector<> &yend) {
  st.setScaledNorm(atol, rtol);
  Oregonator::initial(yend);
  std::ofstream out;
  if (!file.empty()) {
    out.open(file);
    out << std::setprecision(10);
  }
  double tprev = 0, nextout = 0;
  Vector<> yprev(5);
  Oregonator::initial(yprev);
  AdaptiveOptions opt;
  opt.perUnitStep = false; // tol = 1 for the scaled norm, per step
  auto stats = SolveODE_Adaptive(
      st, tend, 1e-6, 1.0, yend,
      [&](double t, VectorView<double> y) {
        if (out.is_open() && t > 0 && (t >= nextout || t >= tend)) {
          out << t;
          for (int i = 0; i < 5; i++)
            out << " " << y(i);
          out << " " << t - tprev << "\n";
          nextout = t + 0.05;
        }
        tprev = t;
      },
      opt);
  return stats;
}

int main(int argc, char **argv) {
  auto rhs = std::make_shared<Oregonator>();
  double tend = 300.0;
  double atol = 1e-12, rtol = 1e-6;
  if (argc > 2) {
    atol = std::atof(argv[1]);
    rtol = std::atof(argv[2]);
  }
  std::cout << std::scientific << std::setprecision(4);
  std::cout << "Oregonator on [0," << tend << "], atol = " << atol
            << ", rtol = " << rtol << "\n";

  using clock = std::chrono::steady_clock;
  auto seconds = [](clock::time_point a) {
    return std::chrono::duration<double>(clock::now() - a).count();
  };
  Vector<> y1(5), y2(5);
  {
    auto st = makeBogackiShampine(rhs);
    auto t0 = clock::now();
    auto stats = run(*st, atol, rtol, tend, "adaptive_oregonator_explicit.txt",
                     y1);
    std::cout << "Bogacki-Shampine (explicit):  accepted " << stats.accepted
              << ", rejected " << stats.rejected << ", f-evals "
              << st->nEvals() << ", time " << std::fixed
              << std::setprecision(2) << seconds(t0) << " s" << std::scientific
              << std::setprecision(4) << "\n  c(300) =";
    for (int i = 0; i < 5; i++)
      std::cout << " " << y1(i);
    std::cout << "\n";
  }
  {
    PairedTimeStepper st(rhs, std::make_shared<ImplicitEuler>(rhs),
                         radauIIA(rhs, 2), 1);
    auto t0 = clock::now();
    auto stats = run(st, atol, rtol, tend, "adaptive_oregonator_implicit.txt",
                     y2);
    std::cout << "Implicit Euler + Radau IIA:   accepted " << stats.accepted
              << ", rejected " << stats.rejected << " (Newton failures "
              << stats.newtonFailures << "), time " << std::fixed
              << std::setprecision(2) << seconds(t0) << " s" << std::scientific
              << std::setprecision(4) << "\n  c(300) =";
    for (int i = 0; i < 5; i++)
      std::cout << " " << y2(i);
    std::cout << "\n";
  }
}
