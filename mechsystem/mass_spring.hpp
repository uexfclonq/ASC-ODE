#ifndef MASS_SPRING_HPP
#define MASS_SPRING_HPP

#include <nonlinfunc.hpp>
#include <timestepper.hpp>

using namespace ASC_ode;

#include <vector.hpp>
using namespace nanoblas;

template <int D> class Mass {
public:
  double mass;
  Vec<D> pos;
  Vec<D> vel = 0.0;
  Vec<D> acc = 0.0;
};

template <int D> class Fix {
public:
  Vec<D> pos;
};

// refers to a fix or a mass, by its type and index
class Connector {
public:
  enum CONTYPE { FIX = 1, MASS = 2 };
  CONTYPE type;
  size_t nr;
};

inline std::ostream &operator<<(std::ostream &ost, const Connector &con) {
  ost << "type = " << int(con.type) << ", nr = " << con.nr;
  return ost;
}

class Spring {
public:
  double length;
  double stiffness;
  std::array<Connector, 2> connectors;
};

class DistanceConstraint {
public:
  double length;
  std::array<Connector, 2> connectors;
  double lagrangeParameter = 0.0;
};

template <int D> class MassSpringSystem {
  std::vector<Fix<D>> m_fixes;
  std::vector<Mass<D>> m_masses;
  std::vector<Spring> m_springs;
  std::vector<DistanceConstraint> m_constraints;
  Vec<D> m_gravity = 0.0;

public:
  void setGravity(Vec<D> gravity) { m_gravity = gravity; }
  Vec<D> getGravity() const { return m_gravity; }

  Connector addFix(Fix<D> p) {
    m_fixes.push_back(p);
    return {Connector::FIX, m_fixes.size() - 1};
  }

  Connector addMass(Mass<D> m) {
    m_masses.push_back(m);
    return {Connector::MASS, m_masses.size() - 1};
  }

  size_t addSpring(Spring s) {
    m_springs.push_back(s);
    return m_springs.size() - 1;
  }

  Connector addConstraint(DistanceConstraint c) {
    m_constraints.push_back(c);
    return {Connector::MASS, m_constraints.size() - 1};
  }
  auto &fixes() { return m_fixes; }
  auto &masses() { return m_masses; }
  auto &springs() { return m_springs; }
  auto &constraints() { return m_constraints; }
  size_t massStateSize() const { return D * m_masses.size(); }
  size_t augmentedStateSize() const {
    return massStateSize() + m_constraints.size();
  }

  void getState(VectorView<> values, VectorView<> dvalues,
                VectorView<> ddvalues) {
    auto valmat = values.asMatrix(m_masses.size(), D);
    auto dvalmat = dvalues.asMatrix(m_masses.size(), D);
    auto ddvalmat = ddvalues.asMatrix(m_masses.size(), D);
    for (size_t i = 0; i < m_masses.size(); i++) {
      valmat.row(i) = m_masses[i].pos;
      dvalmat.row(i) = m_masses[i].vel;
      ddvalmat.row(i) = m_masses[i].acc;
    }
  }

  void getState(VectorView<> values, VectorView<> dvalues,
                VectorView<> ddvalues, VectorView<> lagrangeParameters) {
    getState(values, dvalues, ddvalues);
    for (size_t i = 0; i < m_constraints.size(); i++)
      lagrangeParameters(i) = m_constraints[i].lagrangeParameter;
  }

  void setState(VectorView<> values, VectorView<> dvalues,
                VectorView<> ddvalues) {
    auto valmat = values.asMatrix(m_masses.size(), D);
    auto dvalmat = dvalues.asMatrix(m_masses.size(), D);
    auto ddvalmat = ddvalues.asMatrix(m_masses.size(), D);
    for (size_t i = 0; i < m_masses.size(); i++) {
      m_masses[i].pos = valmat.row(i);
      m_masses[i].vel = dvalmat.row(i);
      m_masses[i].acc = ddvalmat.row(i);
    }
  }

  void setState(VectorView<> values, VectorView<> dvalues,
                VectorView<> ddvalues, VectorView<> lagrangeParameters) {
    setState(values, dvalues, ddvalues);
    for (size_t i = 0; i < m_constraints.size(); i++)
      m_constraints[i].lagrangeParameter = lagrangeParameters(i);
  }

  void getAugmentedState(VectorView<> values, VectorView<> dvalues,
                         VectorView<> ddvalues) {
    size_t massDim = massStateSize();
    getState(values.range(0, massDim), dvalues.range(0, massDim),
             ddvalues.range(0, massDim));
    for (size_t i = 0; i < m_constraints.size(); i++) {
      values(massDim + i) = m_constraints[i].lagrangeParameter;
      dvalues(massDim + i) = 0.0;
      ddvalues(massDim + i) = 0.0;
    }
  }

  void setAugmentedState(VectorView<> values, VectorView<> dvalues,
                         VectorView<> ddvalues) {
    size_t massDim = massStateSize();
    setState(values.range(0, massDim), dvalues.range(0, massDim),
             ddvalues.range(0, massDim), values.range(massDim, augmentedStateSize()));
  }
};

template <int D>
std::ostream &operator<<(std::ostream &ost, MassSpringSystem<D> &mss) {
  ost << "fixes:" << std::endl;
  for (auto f : mss.fixes())
    ost << f.pos << std::endl;

  ost << "masses: " << std::endl;
  for (auto m : mss.masses())
    ost << "m = " << m.mass << ", pos = " << m.pos << std::endl;

  ost << "springs: " << std::endl;
  for (auto sp : mss.springs())
    ost << "length = " << sp.length << ", stiffness = " << sp.stiffness
        << ", C1 = " << sp.connectors[0] << ", C2 = " << sp.connectors[1]
        << std::endl;
  return ost;
}

// Right-hand side for the mechanical system, including constraint equations.
template <int D> class MSS_Function : public NonlinearFunction {
  MassSpringSystem<D> &mss;

public:
  MSS_Function(MassSpringSystem<D> &_mss) : mss(_mss) {}

  virtual size_t dimX() const override {
    return D * mss.masses().size() + mss.constraints().size();
  }
  virtual size_t dimF() const override { return dimX(); }

  virtual void evaluate(VectorView<double> x,
                        VectorView<double> f) const override {
    f = 0.0;

    size_t massDim = D * mss.masses().size();
    auto xmat = x.range(0, massDim).asMatrix(mss.masses().size(), D);
    auto fmat = f.range(0, massDim).asMatrix(mss.masses().size(), D);

    for (size_t i = 0; i < mss.masses().size(); i++)
      fmat.row(i) = mss.masses()[i].mass * mss.getGravity();

    for (auto spring : mss.springs()) {
      auto [c1, c2] = spring.connectors;
      Vec<D> p1, p2;
      if (c1.type == Connector::FIX)
        p1 = mss.fixes()[c1.nr].pos;
      else
        p1 = xmat.row(c1.nr);
      if (c2.type == Connector::FIX)
        p2 = mss.fixes()[c2.nr].pos;
      else
        p2 = xmat.row(c2.nr);

      double force = spring.stiffness * (norm(p1 - p2) - spring.length);
      Vec<D> dir12 = 1.0 / norm(p1 - p2) * (p2 - p1);
      if (c1.type == Connector::MASS)
        fmat.row(c1.nr) += force * dir12;
      if (c2.type == Connector::MASS)
        fmat.row(c2.nr) -= force * dir12;
    }

    for (size_t i = 0; i < mss.constraints().size(); i++) {
      const auto &constraint = mss.constraints()[i];
      auto [c1, c2] = constraint.connectors;
      Vec<D> p1, p2;
      if (c1.type == Connector::FIX)
        p1 = mss.fixes()[c1.nr].pos;
      else
        p1 = xmat.row(c1.nr);
      if (c2.type == Connector::FIX)
        p2 = mss.fixes()[c2.nr].pos;
      else
        p2 = xmat.row(c2.nr);

      Vec<D> d = p2 - p1;
      double lagrangeParameter = x(massDim + i);
      if (c1.type == Connector::MASS)
        fmat.row(c1.nr) -= 2.0 * lagrangeParameter * d;
      if (c2.type == Connector::MASS)
        fmat.row(c2.nr) += 2.0 * lagrangeParameter * d;

      double distance = norm(d);
      f(massDim + i) =
          distance * distance - constraint.length * constraint.length;
    }

    for (size_t i = 0; i < mss.masses().size(); i++)
      fmat.row(i) *= 1.0 / mss.masses()[i].mass;
  }

  virtual void evaluateDeriv(VectorView<double> x,
                             MatrixView<double> df) const override {
    df = 0.0;

    size_t massDim = D * mss.masses().size();
    auto xmat = x.range(0, massDim).asMatrix(mss.masses().size(), D);

    for (auto spring : mss.springs()) {
      auto [c1, c2] = spring.connectors;
      Vec<D> p1, p2;
      if (c1.type == Connector::FIX)
        p1 = mss.fixes()[c1.nr].pos;
      else
        p1 = xmat.row(c1.nr);
      if (c2.type == Connector::FIX)
        p2 = mss.fixes()[c2.nr].pos;
      else
        p2 = xmat.row(c2.nr);

      Vec<D> d = p2 - p1;
      double r = norm(d);
      Vec<D> n;
      for (size_t a = 0; a < D; a++)
        n(a) = d(a) / r;

      for (size_t a = 0; a < D; a++)
        for (size_t b = 0; b < D; b++) {
          double hessian = spring.stiffness *
              (n(a) * n(b) +
               (r - spring.length) / r *
                   ((a == b ? 1.0 : 0.0) - n(a) * n(b)));

          if (c1.type == Connector::MASS)
            df(c1.nr * D + a, c1.nr * D + b) -=
                hessian / mss.masses()[c1.nr].mass;
          if (c2.type == Connector::MASS)
            df(c2.nr * D + a, c2.nr * D + b) -=
                hessian / mss.masses()[c2.nr].mass;

          if (c1.type == Connector::MASS && c2.type == Connector::MASS) {
            df(c1.nr * D + a, c2.nr * D + b) +=
                hessian / mss.masses()[c1.nr].mass;
            df(c2.nr * D + a, c1.nr * D + b) +=
                hessian / mss.masses()[c2.nr].mass;
          }
        }
    }

    for (size_t i = 0; i < mss.constraints().size(); i++) {
      const auto &constraint = mss.constraints()[i];
      auto [c1, c2] = constraint.connectors;
      Vec<D> p1, p2;
      if (c1.type == Connector::FIX)
        p1 = mss.fixes()[c1.nr].pos;
      else
        p1 = xmat.row(c1.nr);
      if (c2.type == Connector::FIX)
        p2 = mss.fixes()[c2.nr].pos;
      else
        p2 = xmat.row(c2.nr);

      Vec<D> d = p2 - p1;
      double lagrangeParameter = x(massDim + i);

      for (size_t a = 0; a < D; a++) {
        if (c1.type == Connector::MASS) {
          df(c1.nr * D + a, massDim + i) -=
              2.0 * d(a) / mss.masses()[c1.nr].mass;
          df(massDim + i, c1.nr * D + a) -= 2.0 * d(a);
          df(c1.nr * D + a, c1.nr * D + a) +=
              2.0 * lagrangeParameter / mss.masses()[c1.nr].mass;
        }
        if (c2.type == Connector::MASS) {
          df(c2.nr * D + a, massDim + i) +=
              2.0 * d(a) / mss.masses()[c2.nr].mass;
          df(massDim + i, c2.nr * D + a) += 2.0 * d(a);
          df(c2.nr * D + a, c2.nr * D + a) +=
              2.0 * lagrangeParameter / mss.masses()[c2.nr].mass;
        }
        if (c1.type == Connector::MASS && c2.type == Connector::MASS) {
          df(c1.nr * D + a, c2.nr * D + a) -=
              2.0 * lagrangeParameter / mss.masses()[c1.nr].mass;
          df(c2.nr * D + a, c1.nr * D + a) -=
              2.0 * lagrangeParameter / mss.masses()[c2.nr].mass;
        }
      }
    }
  }
};

#endif
