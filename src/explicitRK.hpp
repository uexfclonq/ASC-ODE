#ifndef EXPLICITRK_HPP
#define EXPLICITRK_HPP

#include <stdexcept>

#include "timestepper.hpp"

namespace ASC_ode {
using namespace nanoblas;

// Explicit Runge-Kutta method for an arbitrary Butcher tableau (a, b, c),
// a must be strictly lower triangular. Same constructor as ImplicitRungeKutta,
// so both can be exchanged. The stages are computed one after the other:
//   k_j = f( y_n + tau * sum_{l<j} a_jl k_l ),   y_{n+1} = y_n + tau * sum_j b_j k_j
// (the right-hand side is autonomous, the nodes c are stored for completeness)
class ExplicitRungeKutta : public TimeStepper {
  Matrix<> m_a;
  Vector<> m_b, m_c;
  int m_stages;
  int m_n;
  Vector<> m_k;    // all stage slopes, stage j in range [j*n, (j+1)*n)
  Vector<> m_ytmp; // argument of the right-hand side

public:
  ExplicitRungeKutta(std::shared_ptr<NonlinearFunction> rhs, const Matrix<> &a,
                     const Vector<> &b, const Vector<> &c)
      : TimeStepper(rhs), m_a(a), m_b(b), m_c(c), m_stages(c.size()),
        m_n(rhs->dimX()), m_k(m_stages * m_n), m_ytmp(m_n) {
    for (int j = 0; j < m_stages; j++)
      for (int l = j; l < m_stages; l++)
        if (a(j, l) != 0.0)
          throw std::invalid_argument(
              "ExplicitRungeKutta: a must be strictly lower triangular");
  }

  void doStep(double tau, VectorView<double> y) override {
    for (int j = 0; j < m_stages; j++) {
      m_ytmp = y;
      for (int l = 0; l < j; l++)
        m_ytmp += tau * m_a(j, l) * m_k.range(l * m_n, (l + 1) * m_n);
      m_rhs->evaluate(m_ytmp, m_k.range(j * m_n, (j + 1) * m_n));
    }
    for (int j = 0; j < m_stages; j++)
      y += tau * m_b(j) * m_k.range(j * m_n, (j + 1) * m_n);
  }
};

// some explicit Butcher tableaus

// explicit Euler, order 1
inline Matrix<double> EulerA{{0.0}};
inline Vector<> EulerB{1.0};
inline Vector<> EulerC{0.0};

// explicit mid-point rule, order 2
inline Matrix<double> MidpointA{{0.0, 0.0}, {0.5, 0.0}};
inline Vector<> MidpointB{0.0, 1.0};
inline Vector<> MidpointC{0.0, 0.5};

// Heun's method (explicit trapezoidal rule), order 2
inline Matrix<double> HeunA{{0.0, 0.0}, {1.0, 0.0}};
inline Vector<> HeunB{0.5, 0.5};
inline Vector<> HeunC{0.0, 1.0};

// classical Runge-Kutta method, order 4
inline Matrix<double> RK4A{{0.0, 0.0, 0.0, 0.0},
                           {0.5, 0.0, 0.0, 0.0},
                           {0.0, 0.5, 0.0, 0.0},
                           {0.0, 0.0, 1.0, 0.0}};
inline Vector<> RK4B{1.0 / 6, 1.0 / 3, 1.0 / 3, 1.0 / 6};
inline Vector<> RK4C{0.0, 0.5, 0.5, 1.0};

} // namespace ASC_ode

#endif // EXPLICITRK_HPP
