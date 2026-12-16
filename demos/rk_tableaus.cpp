// Exercise 19.5 (1): computeABfromC with the nodes c of Gauss-Legendre and Radau IIA
// must give the tabulated Butcher tableaus (a, b).
#include <cmath>
#include <iostream>

#include <implicitRK.hpp>

using namespace ASC_ode;

double maxdiff(const Matrix<> &a, const Matrix<> &b) {
  double d = 0;
  for (size_t i = 0; i < a.rows(); i++)
    for (size_t j = 0; j < a.cols(); j++)
      d = std::max(d, std::abs(a(i, j) - b(i, j)));
  return d;
}

double maxdiff(const Vector<> &a, const Vector<> &b) {
  double d = 0;
  for (size_t i = 0; i < a.size(); i++)
    d = std::max(d, std::abs(a(i) - b(i)));
  return d;
}

void check(std::string name, const Vector<> &c, const Matrix<> &atab,
           const Vector<> &btab) {
  auto [a, b] = computeABfromC(c);
  std::cout << name << ":\n  computed a =\n" << a << "  computed b = " << b
            << "\n  max |a - a_tab| = " << maxdiff(a, atab)
            << ",  max |b - b_tab| = " << maxdiff(b, btab) << "\n\n";
}

int main() {
  double s3 = std::sqrt(3), s6 = std::sqrt(6), s15 = std::sqrt(15);

  // Gauss-Legendre 2 (tabulated in implicitRK.hpp)
  check("Gauss-Legendre 2", Gauss2c, Gauss2a, Gauss2b);

  // Radau IIA 2
  Matrix<> radau2a{{5.0 / 12, -1.0 / 12}, {3.0 / 4, 1.0 / 4}};
  Vector<> radau2b{3.0 / 4, 1.0 / 4};
  Vector<> radau2c{1.0 / 3, 1.0};
  check("Radau IIA 2", radau2c, radau2a, radau2b);

  // Gauss-Legendre 3
  Matrix<> gauss3a{{5.0 / 36, 2.0 / 9 - s15 / 15, 5.0 / 36 - s15 / 30},
                   {5.0 / 36 + s15 / 24, 2.0 / 9, 5.0 / 36 - s15 / 24},
                   {5.0 / 36 + s15 / 30, 2.0 / 9 + s15 / 15, 5.0 / 36}};
  Vector<> gauss3b{5.0 / 18, 4.0 / 9, 5.0 / 18};
  check("Gauss-Legendre 3", Gauss3c, gauss3a, gauss3b);

  // Radau IIA 3
  Matrix<> radau3a{
      {(88 - 7 * s6) / 360, (296 - 169 * s6) / 1800, (-2 + 3 * s6) / 225},
      {(296 + 169 * s6) / 1800, (88 + 7 * s6) / 360, (-2 - 3 * s6) / 225},
      {(16 - s6) / 36, (16 + s6) / 36, 1.0 / 9}};
  Vector<> radau3b{(16 - s6) / 36, (16 + s6) / 36, 1.0 / 9};
  Vector<> radau3c{(4 - s6) / 10, (4 + s6) / 10, 1.0};
  check("Radau IIA 3", radau3c, radau3a, radau3b);

  // the nodes from GaussLegendre and GaussRadau agree with the tabulated ones
  Vector<> c2(2), w2(2), c3(3), w3(3);
  GaussLegendre(c3, w3);
  GaussRadau(c2, w2);
  std::cout << "GaussLegendre(3) nodes " << c3 << "  difference to tabulated "
            << maxdiff(c3, Gauss3c) << "\n";
  GaussRadau(c3, w3);
  std::cout << "GaussRadau(2) nodes " << c2 << "  difference "
            << maxdiff(c2, radau2c) << "\n";
  std::cout << "GaussRadau(3) nodes " << c3 << "  difference "
            << maxdiff(c3, radau3c) << "\n";
  (void)s3;
}
