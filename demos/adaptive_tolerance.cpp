// Exercise 20.6 (3): test of the step-size control.
// Pendulum, T = 20. Error at the end time against the tolerance, for the
// Bogacki-Shampine pair (explicit) and for the pair implicit Euler / Radau IIA
// (implicit), each with local extrapolation (continue with the more accurate
// solution) and without (continue with the solution whose error is
// estimated). Reference: RK4 with 2^18 steps.
// Output: adaptive_tolerance.txt
//   columns: method extrapolation tol accepted rejected error
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>

#include <embeddedRK.hpp>
#include <explicitRK.hpp>
#include <implicitRK.hpp>

#include "adaptive_problems.hpp"

std::shared_ptr<TimeStepper> radauIIA(std::shared_ptr<NonlinearFunction> rhs,
                                      int s) {
  Vector<> c(s), w(s);
  GaussRadau(c, w);
  auto [a, b] = computeABfromC(c);
  return std::make_shared<ImplicitRungeKutta>(rhs, a, b, c);
}

int main() {
  auto rhs = std::make_shared<Pendulum>();
  double T = 20.0;

  Vector<> yref{1.0, 0.0};
  {
    ExplicitRungeKutta ref(rhs, RK4A, RK4B, RK4C);
    for (int i = 0; i < (1 << 18); i++)
      ref.doStep(T / (1 << 18), yref);
  }

  std::ofstream out("adaptive_tolerance.txt");
  out << std::setprecision(10);
  std::cout << std::scientific << std::setprecision(3);

  for (std::string name : {"BogackiShampine", "ImplicitEuler+Radau2"})
    for (bool extra : {true, false}) {
      std::cout << "\n" << name << ", local extrapolation "
                << (extra ? "on" : "off")
                << "\n   tol       accepted rejected   error     error/tol  "
                   "slope\n";
      double eold = 0, tolold = 0;
      // the implicit pair has p = 1, tau ~ tol: it needs many steps
      double tolmin = name == "BogackiShampine" ? 0.9e-9 : 0.9e-5;
      for (double tol = 1e-2; tol > tolmin; tol /= 10) {
        std::shared_ptr<EmbeddedTimeStepper> st;
        if (name == "BogackiShampine")
          st = makeBogackiShampine(rhs);
        else
          st = std::make_shared<PairedTimeStepper>(
              rhs, std::make_shared<ImplicitEuler>(rhs), radauIIA(rhs, 2), 1);
        st->setLocalExtrapolation(extra);
        Vector<> y{1.0, 0.0};
        auto stats = SolveODE_Adaptive(*st, T, 0.1, tol, y);
        double err = std::hypot(y(0) - yref(0), y(1) - yref(1));
        out << name << " " << extra << " " << tol << " " << stats.accepted
            << " " << stats.rejected << " " << err << "\n";
        std::cout << "  " << tol << "  " << std::setw(8) << stats.accepted
                  << " " << std::setw(8) << stats.rejected << "   " << err
                  << "  " << err / tol;
        if (eold > 0)
          std::cout << "  " << std::fixed << std::setprecision(2)
                    << std::log10(eold / err) / std::log10(tolold / tol)
                    << std::scientific << std::setprecision(3);
        std::cout << "\n";
        eold = err;
        tolold = tol;
      }
    }
}
