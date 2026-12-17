// Exercise 20.6 (2): orders of the Bogacki-Shampine pair with constant steps.
// Pendulum theta'' = -sin(theta), theta(0) = 1, omega(0) = 0, T = 5.
// The solution with the weights b should converge with order 3, the one with
// bhat with order 2. The reference solution is classical RK4 with 2^17 steps.
// Also: the error estimate of one step behaves like tau^(p+1) = tau^3.
// Output: adaptive_orders.txt  columns: N tau err_b err_bhat errest_total
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>

#include <embeddedRK.hpp>
#include <explicitRK.hpp>

#include "adaptive_problems.hpp"

double dist(const Vector<> &a, const Vector<> &b) {
  double s = 0;
  for (size_t i = 0; i < a.size(); i++)
    s += (a(i) - b(i)) * (a(i) - b(i));
  return std::sqrt(s);
}

int main() {
  auto rhs = std::make_shared<Pendulum>();
  double T = 5.0;
  auto solve = [&](TimeStepper &st, int N) {
    Vector<> y{1.0, 0.0};
    for (int i = 0; i < N; i++)
      st.doStep(T / N, y);
    return y;
  };

  ExplicitRungeKutta ref(rhs, RK4A, RK4B, RK4C);
  Vector<> yref = solve(ref, 1 << 17);

  std::ofstream out("adaptive_orders.txt");
  out << std::setprecision(10);
  std::cout << std::setprecision(4) << std::scientific;
  std::cout << "     N        err(b)  order     err(bhat)  order   "
               "sum of errest  order\n";
  double eb0 = 0, eh0 = 0, es0 = 0;
  for (int N = 10; N <= 10240; N *= 2) {
    ExplicitRungeKutta sb(rhs, BogackiShampineA, BogackiShampineB,
                          BogackiShampineC);
    ExplicitRungeKutta sh(rhs, BogackiShampineA, BogackiShampineBhat,
                          BogackiShampineC);
    auto emb = makeBogackiShampine(rhs);
    double eb = dist(solve(sb, N), yref);
    double eh = dist(solve(sh, N), yref);
    // sum of the estimated local errors of all steps
    Vector<> y{1.0, 0.0};
    double es = 0;
    for (int i = 0; i < N; i++)
      es += emb->doStepWithError(T / N, y);
    out << N << " " << T / N << " " << eb << " " << eh << " " << es << "\n";
    std::cout << std::setw(6) << N << "  " << eb;
    if (eb0 > 0)
      std::cout << "  " << std::fixed << std::setprecision(2)
                << std::log2(eb0 / eb) << std::scientific
                << std::setprecision(4);
    else
      std::cout << "      -";
    std::cout << "  " << eh;
    if (eh0 > 0)
      std::cout << "  " << std::fixed << std::setprecision(2)
                << std::log2(eh0 / eh) << std::scientific
                << std::setprecision(4);
    else
      std::cout << "      -";
    std::cout << "  " << es;
    if (es0 > 0)
      std::cout << "  " << std::fixed << std::setprecision(2)
                << std::log2(es0 / es) << std::scientific
                << std::setprecision(4);
    std::cout << "\n";
    eb0 = eb;
    eh0 = eh;
    es0 = es;
  }
  auto emb = makeBogackiShampine(rhs);
  std::cout << "FSAL detected: " << std::boolalpha << emb->fsal() << "\n";
}
