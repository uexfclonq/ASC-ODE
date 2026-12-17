#include <algorithm>
#include <cmath>
#include <iostream>

#include "mass_spring.hpp"

int main() {
  MassSpringSystem<2> system;
  auto anchor = system.addFix({{0.0, 0.0}});
  auto massA = system.addMass({1.0, {1.2, 0.3}});
  auto massB = system.addMass({2.0, {2.1, 0.8}});
  system.addSpring({1.0, 4.0, {massA, massB}});
  system.addConstraint({1.0, {anchor, massA}});

  MSS_Function<2> function(system);
  Vector<> x = {1.2, 0.3, 2.1, 0.8, 0.4};
  Matrix<> exact(function.dimF(), function.dimX());
  Matrix<> numerical(function.dimF(), function.dimX());
  Vector<> xPlus(x);
  Vector<> xMinus(x);
  Vector<> fPlus(function.dimF());
  Vector<> fMinus(function.dimF());
  const double step = 1e-6;

  function.evaluateDeriv(x, exact);
  for (size_t j = 0; j < function.dimX(); j++) {
    xPlus = x;
    xMinus = x;
    xPlus(j) += step;
    xMinus(j) -= step;
    function.evaluate(xPlus, fPlus);
    function.evaluate(xMinus, fMinus);
    for (size_t i = 0; i < function.dimF(); i++)
      numerical(i, j) = (fPlus(i) - fMinus(i)) / (2.0 * step);
  }

  double maxError = 0.0;
  for (size_t i = 0; i < function.dimF(); i++)
    for (size_t j = 0; j < function.dimX(); j++)
      maxError = std::max(maxError, std::abs(exact(i, j) - numerical(i, j)));

  std::cout << "Maximum Jacobian error: " << maxError << std::endl;
  return maxError < 1e-6 ? 0 : 1;
}
