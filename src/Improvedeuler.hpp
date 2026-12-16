class ImprovedEuler : public TimeStepper
{
  Vector<> m_vecf;
  Vector<> m_ytilde;
public:
  ImprovedEuler(std::shared_ptr<NonlinearFunction> rhs)
    : TimeStepper(rhs), m_vecf(rhs->dimF()), m_ytilde(rhs->dimX()) {}

  void doStep(double tau, VectorView<double> y) override
  {
    this->m_rhs->evaluate(y, m_vecf);
    m_ytilde = y + 0.5 * tau * m_vecf;
    this->m_rhs->evaluate(m_ytilde, m_vecf);
    y += tau * m_vecf;
  }
};
