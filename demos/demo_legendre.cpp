// task: Implement Legendre polynomials and their derivatives using autodiff,
// evaluate results between -1 and 1, and write to a file.

#include <autodiff.hpp>
#include <fstream>
#include <iostream>
#include <vector>

using namespace ASC_ode;

template <typename T> void LegendrePolynomials(int n, T x, std::vector<T> &P) {
  if (n < 0) {
    P.clear();
    return;
  }
  P.resize(n + 1);
  P[0] = T(1);
  if (n == 0)
    return;
  P[1] = x;
  for (int k = 2; k <= n; ++k) {
    P[k] = ((T(2 * k - 1) * x * P[k - 1]) - T(k - 1) * P[k - 2]) / T(k);
  }
}

int main() {

  std::ofstream outfile("demos/output_legendre.txt");

  for (double x = -1.0; x <= 1.0; x += 0.01) {
    AutoDiff<1> adx = Variable<0>(x);
    std::vector<AutoDiff<1>> P; // vector to hold Legendre polynomials and their derivatives
    int order = 5;

    // populate the vector with Legendre polynomials and their derivatives
    LegendrePolynomials(order, adx, P);

    outfile << x;
    for (int k = 0; k <= order; ++k) {
      outfile << " " << P[k].value() << " " << P[k].deriv()[0];
    }
    outfile << "\n";
  }
  outfile.close();
}