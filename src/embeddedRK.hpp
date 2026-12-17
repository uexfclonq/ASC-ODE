#ifndef EMBEDDEDRK_HPP
#define EMBEDDEDRK_HPP

#include <cmath>
#include <stdexcept>

#include "adaptive.hpp"

namespace ASC_ode {
using namespace nanoblas;

// Embedded explicit Runge-Kutta method: the stages k_j (tableau a, c) are
// shared by two methods with weights b (order p+1) and bhat (order p):
//   y_{n+1}    = y_n + tau sum_j b_j k_j      (used to continue)
//   yhat_{n+1} = y_n + tau sum_j bhat_j k_j
//   errest     = || y_{n+1} - yhat_{n+1} || = tau || sum_j (b_j - bhat_j) k_j ||
// order_low is the order p of bhat.
//
// FSAL (first same as last): if the last row of a equals b and c_last = 1, the
// last stage is f(y_{n+1}), the first stage of the next step. It is reused if
// the next step starts exactly at the last accepted solution, i.e. not after a
// rejected step. nEvals() counts the evaluations of f.
class EmbeddedExplicitRK : public EmbeddedTimeStepper {
  Matrix<> m_a;
  Vector<> m_b, m_bhat, m_c;
  int m_p, m_stages, m_n;
  bool m_fsal;
  Vector<> m_k, m_ytmp, m_ynew, m_yhat, m_diff, m_yend;
  bool m_havecache = false;
  size_t m_nevals = 0;

public:
  EmbeddedExplicitRK(std::shared_ptr<NonlinearFunction> rhs,
                     const Matrix<> &a, const Vector<> &b,
                     const Vector<> &bhat, const Vector<> &c, int order_low)
      : EmbeddedTimeStepper(rhs), m_a(a), m_b(b), m_bhat(bhat), m_c(c),
        m_p(order_low), m_stages(c.size()), m_n(rhs->dimX()), m_fsal(false),
        m_k(m_stages * m_n), m_ytmp(m_n), m_ynew(m_n), m_yhat(m_n),
        m_diff(m_n), m_yend(m_n) {
    for (int j = 0; j < m_stages; j++)
      for (int l = j; l < m_stages; l++)
        if (a(j, l) != 0.0)
          throw std::invalid_argument(
              "EmbeddedExplicitRK: a must be strictly lower triangular");
    int s = m_stages;
    m_fsal = (c(s - 1) == 1.0);
    for (int l = 0; l < s; l++)
      if (std::abs(a(s - 1, l) - b(l)) > 1e-15)
        m_fsal = false;
    if (m_fsal && b(s - 1) != 0.0) // y_{n+1} would depend on the last stage
      m_fsal = false;
  }

  int order() const override { return m_p; }
  bool fsal() const { return m_fsal; }
  size_t nEvals() const { return m_nevals; }

  double doStepWithError(double tau, VectorView<double> y) override {
    int s = m_stages, n = m_n;
    int first = 0;
    if (m_fsal && m_havecache) {
      bool same = true;
      for (int i = 0; i < n; i++)
        if (y(i) != m_yend(i))
          same = false;
      if (same) { // first stage = last stage of the previous step
        m_k.range(0, n) = m_k.range((s - 1) * n, s * n);
        first = 1;
      }
    }
    for (int j = first; j < s; j++) {
      m_ytmp = y;
      for (int l = 0; l < j; l++)
        m_ytmp += tau * m_a(j, l) * m_k.range(l * n, (l + 1) * n);
      m_rhs->evaluate(m_ytmp, m_k.range(j * n, (j + 1) * n));
      m_nevals++;
    }

    m_ynew = y;
    m_yhat = y;
    m_diff = 0.0;
    for (int j = 0; j < s; j++) {
      m_ynew += tau * m_b(j) * m_k.range(j * n, (j + 1) * n);
      m_yhat += tau * m_bhat(j) * m_k.range(j * n, (j + 1) * n);
      m_diff += tau * (m_b(j) - m_bhat(j)) * m_k.range(j * n, (j + 1) * n);
    }
    double errest = m_norm(m_diff, y, m_ynew);
    if (m_extrapolate) {
      y = m_ynew;
      if (m_fsal) { // the last stage is f(y_{n+1}), valid for the next step
        m_yend = y;
        m_havecache = true;
      }
    } else { // continue with yhat, the cached stage is not valid
      y = m_yhat;
      m_havecache = false;
    }
    return errest;
  }
};

// Heun-Euler pair, orders 2 (b) and 1 (bhat)
inline Matrix<double> HeunEulerA{{0.0, 0.0}, {1.0, 0.0}};
inline Vector<> HeunEulerB{0.5, 0.5};
inline Vector<> HeunEulerBhat{1.0, 0.0};
inline Vector<> HeunEulerC{0.0, 1.0};

// Bogacki-Shampine pair, orders 3 (b) and 2 (bhat), FSAL
inline Matrix<double> BogackiShampineA{{0.0, 0.0, 0.0, 0.0},
                                       {0.5, 0.0, 0.0, 0.0},
                                       {0.0, 0.75, 0.0, 0.0},
                                       {2.0 / 9, 1.0 / 3, 4.0 / 9, 0.0}};
inline Vector<> BogackiShampineB{2.0 / 9, 1.0 / 3, 4.0 / 9, 0.0};
inline Vector<> BogackiShampineBhat{7.0 / 24, 1.0 / 4, 1.0 / 3, 1.0 / 8};
inline Vector<> BogackiShampineC{0.0, 0.5, 0.75, 1.0};

// ready-made embedded steppers
inline auto makeBogackiShampine(std::shared_ptr<NonlinearFunction> rhs) {
  return std::make_shared<EmbeddedExplicitRK>(
      rhs, BogackiShampineA, BogackiShampineB, BogackiShampineBhat,
      BogackiShampineC, 2);
}

inline auto makeHeunEuler(std::shared_ptr<NonlinearFunction> rhs) {
  return std::make_shared<EmbeddedExplicitRK>(
      rhs, HeunEulerA, HeunEulerB, HeunEulerBhat, HeunEulerC, 1);
}

} // namespace ASC_ode

#endif // EMBEDDEDRK_HPP
