class CrankNicolson : public TimeStepper
{
  std::shared_ptr<NonlinearFunction> m_equ;
  std::shared_ptr<Parameter> m_half_tau;
  std::shared_ptr<ConstantFunction> m_yold;
  std::shared_ptr<ConstantFunction> m_fold;
  Vector<> m_vecf;
public:
  CrankNicolson(std::shared_ptr<NonlinearFunction> rhs)
    : TimeStepper(rhs),
      m_half_tau(std::make_shared<Parameter>(0.0)),
      m_vecf(rhs->dimF())
  {
    m_yold = std::make_shared<ConstantFunction>(rhs->dimX());
    m_fold = std::make_shared<ConstantFunction>(rhs->dimF());
    auto ynew = std::make_shared<IdentityFunction>(rhs->dimX());
    m_equ = ynew - m_yold - m_half_tau * (m_fold + m_rhs);
  }

  void doStep(double tau, VectorView<double> y) override
  {
    m_yold->set(y);
    m_rhs->evaluate(y, m_vecf);
    m_fold->set(m_vecf);
    m_half_tau->set(0.5 * tau);
    NewtonSolver(m_equ, y);
  }
};
