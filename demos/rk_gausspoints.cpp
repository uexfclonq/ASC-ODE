// Exercise 19.5 (3): compute the Gauss points ourselves. They are the roots of the
// Legendre polynomial P_s on [-1,1], mapped to [0,1]. P_s and its derivative are
// evaluated with the AutoDiff class, the roots are found by Newton's method.
#include <cmath>
#include <numbers>
#include <iostream>
#include <vector>

// implicitRK.hpp first: its unqualified exp() must not see the AutoDiff overloads
#include <implicitRK.hpp>
#include <autodiff.hpp>

using namespace ASC_ode;

// Legendre polynomials by the three-term recurrence (same as in section 18)
//   P_k = ((2k-1) x P_{k-1} - (k-1) P_{k-2}) / k
template <typename T> T Legendre(int n, T x) {
  if (n == 0) return T(1.0);
  T pkm2 = T(1.0), pkm1 = x;
  for (int k = 2; k <= n; k++) {
    T pk = ((2.0 * k - 1) * x * pkm1 - (k - 1.0) * pkm2) / double(k);
    pkm2 = pkm1;
    pkm1 = pk;
  }
  return pkm1;
}

// roots of P_s, mapped to [0,1], in ascending order
std::vector<double> GaussPointsAD(int s) {
  std::vector<double> c(s);
  for (int i = 0; i < s; i++) {
    // initial guess: the roots lie close to cos(pi (i+0.75)/(s+0.5)) (Chebyshev-like)
    double z = std::cos(std::numbers::pi * (i + 0.75) / (s + 0.5));
    for (int it = 0; it < 50; it++) {
      AutoDiff<1> p = Legendre(s, AutoDiff<1>(Variable<0>(z)));
      double dz = p.value() / p.deriv()[0];   // Newton step
      z -= dz;
      if (std::abs(dz) < 1e-15) break;
    }
    c[s - 1 - i] = 0.5 * (1 + z);             // [-1,1] -> [0,1], ascending
  }
  return c;
}

int main() {
  std::cout << " s   max |c_AD - c_GaussLegendre|   nodes\n";
  for (int s = 1; s <= 8; s++) {
    auto cad = GaussPointsAD(s);
    Vector<> c(s), w(s);
    GaussLegendre(c, w);
    double diff = 0;
    for (int i = 0; i < s; i++)
      diff = std::max(diff, std::abs(cad[i] - c(i)));
    std::printf("%2d   %.2e                      ", s, diff);
    for (double ci : cad) std::printf("%.6f ", ci);
    std::printf("\n");
  }
}
