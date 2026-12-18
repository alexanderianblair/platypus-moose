//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMObjectUnitTest.h"
#include "MFEMIntegratedBC.h"
#include "MFEMMixedGradGradKernel.h"
#include "MFEMScalarDirichletBC.h"
#include "TimeDependentEquationSystem.h"

namespace
{
/**
 * Test-only kernel (Base = MFEMKernel) or integrated BC (Base = MFEMIntegratedBC) adding a term
 * (u^2 p, w) to the LHS and a source (u v, w) to the RHS of the weak form of its variable, where p
 * is its trial variable. u and v are the variables with those names.
 */
template <class Base>
class TestSolutionDependentTerms : public Base
{
public:
  static InputParameters validParams()
  {
    auto params = Base::validParams();
    params.addClassDescription("Test-only object with solution-dependent coefficients.");
    params.template addRequiredParam<VariableName>("trial_variable", "The trial variable p.");
    return params;
  }

  TestSolutionDependentTerms(const InputParameters & parameters)
    : Base(parameters),
      _trial_var_name(this->template getParam<VariableName>("trial_variable")),
      _u(this->getMFEMProblem().getGridFunction("u").get()),
      _v(this->getMFEMProblem().getGridFunction("v").get()),
      _p(this->getMFEMProblem().getGridFunction(_trial_var_name).get()),
      _u_sq(&_u, &_u, [](mfem::real_t a, mfem::real_t b) { return a * b; }),
      _uv(&_u, &_v, [](mfem::real_t a, mfem::real_t b) { return a * b; }),
      _du_coef(&_u, &_p, [](mfem::real_t u, mfem::real_t p) { return 2.0 * u * p; }),
      _du_total_coef(_du_coef, _v, 1.0, -1.0),
      _dv_coef(-1.0, _u)
  {
  }

  decltype(std::declval<Base>().getTrialVariableName()) getTrialVariableName() const override
  {
    return _trial_var_name;
  }

  mfem::LinearFormIntegrator * createLFIntegrator() override
  {
    mfem::LinearFormIntegrator * integ;
    if constexpr (std::is_same_v<Base, MFEMKernel>)
      integ = new mfem::DomainLFIntegrator(_uv);
    else
      integ = new mfem::BoundaryLFIntegrator(_uv);
    integ->SetIntRule(&rule());
    return integ;
  }

  mfem::BilinearFormIntegrator * createBFIntegrator() override { return createMass(_u_sq); }

  bool hasSolutionDependentCoefficients() const override { return true; }

  mfem::BilinearFormIntegrator * createJacobianIntegrator() override
  {
    return createDerivativeIntegrator(this->getTestVariableName());
  }

  mfem::BilinearFormIntegrator *
  createOffDiagJacobianIntegrator(const std::string & jvar_name) override
  {
    return createDerivativeIntegrator(jvar_name);
  }

private:
  /// Derivative of the residual with respect to the variable var_name
  mfem::BilinearFormIntegrator * createDerivativeIntegrator(const std::string & var_name)
  {
    auto * const integ = var_name == "u"   ? createMass(_du_total_coef)
                         : var_name == "v" ? createMass(_dv_coef)
                                           : nullptr;
    if (!integ || var_name != _trial_var_name)
      return integ;
    // The derivative with respect to p also includes (u^2 dp, w)
    auto * const sum = new mfem::SumIntegrator;
    sum->AddIntegrator(createBFIntegrator());
    sum->AddIntegrator(integ);
    return sum;
  }

  /// Shared by every term, so that the derivatives are exact
  static const mfem::IntegrationRule & rule()
  {
    return mfem::IntRules.Get(std::is_same_v<Base, MFEMKernel> ? mfem::Geometry::TETRAHEDRON
                                                               : mfem::Geometry::TRIANGLE,
                              6);
  }

  static mfem::BilinearFormIntegrator * createMass(mfem::Coefficient & coef)
  {
    auto * const integ = new mfem::MixedScalarMassIntegrator(coef);
    integ->SetIntRule(&rule());
    return integ;
  }

  const VariableName _trial_var_name;
  mfem::GridFunctionCoefficient _u, _v, _p;
  mfem::TransformedCoefficient _u_sq, _uv, _du_coef;
  /// Derivatives of u^2 p - u v with respect to u, and to v with the trial variable held fixed
  mfem::SumCoefficient _du_total_coef;
  mfem::ProductCoefficient _dv_coef;
};

using TestSolutionDependentKernel = TestSolutionDependentTerms<MFEMKernel>;
using TestSolutionDependentBC = TestSolutionDependentTerms<MFEMIntegratedBC>;

/// Test-only DG kernel with solution-dependent coefficients, which are not supported
class TestSolutionDependentDGKernel : public TestSolutionDependentKernel
{
public:
  using TestSolutionDependentKernel::TestSolutionDependentKernel;
  bool isDGKernel() const override { return true; }
};

/**
 * Test-only kernel (Base = MFEMKernel) or integrated BC (Base = MFEMIntegratedBC) adding a term
 * (2 u, w) to the weak form of its variable u through a nonlinear form integrator.
 */
template <class Base>
class TestNonlinearFormTerm : public Base
{
public:
  static InputParameters validParams()
  {
    auto params = Base::validParams();
    params.addClassDescription("Test-only object adding a term through a nonlinear integrator.");
    return params;
  }

  using Base::Base;

  mfem::NonlinearFormIntegrator * createNLIntegrator() override
  {
    if constexpr (std::is_same_v<Base, MFEMKernel>)
      return new mfem::MassIntegrator(_coef);
    else
      return new mfem::BoundaryMassIntegrator(_coef);
  }

private:
  mfem::ConstantCoefficient _coef{2.0};
};

using TestNonlinearFormKernel = TestNonlinearFormTerm<MFEMKernel>;
using TestNonlinearFormBC = TestNonlinearFormTerm<MFEMIntegratedBC>;
}

registerMooseObject("MooseUnitApp", TestSolutionDependentKernel);
registerMooseObject("MooseUnitApp", TestSolutionDependentBC);
registerMooseObject("MooseUnitApp", TestSolutionDependentDGKernel);
registerMooseObject("MooseUnitApp", TestNonlinearFormKernel);
registerMooseObject("MooseUnitApp", TestNonlinearFormBC);

/**
 * Tests of the terms equation systems re-assemble at each state, on a tetrahedral mesh with a
 * second order scalar variable u, a first order scalar variable v, and a second order H(curl)
 * variable h.
 */
class MFEMSolutionDependentFormsTest : public MFEMObjectUnitTest
{
public:
  MFEMSolutionDependentFormsTest() : MFEMObjectUnitTest("MooseUnitApp")
  {
    auto * const pmesh = _mfem_mesh_ptr->getMFEMParMeshPtr().get();
    const int dim = pmesh->Dimension();
    addVariable("u", std::make_unique<mfem::H1_FECollection>(2, dim));
    addVariable("v", std::make_unique<mfem::H1_FECollection>(1, dim));
    addVariable("h", std::make_unique<mfem::ND_FECollection>(2, dim));

    auto & coefficients = _mfem_problem->getCoefficients();
    auto & gridfunctions = _mfem_problem->getProblemData().gridfunctions;
    for (const std::string name : {"u", "v"})
      coefficients.declareScalar<mfem::GridFunctionCoefficient>(name, gridfunctions.Get(name));
    auto & curl_h = coefficients.declareVector<mfem::CurlGridFunctionCoefficient>(
        "h_curl", gridfunctions.Get("h"));
    auto & u = coefficients.getScalarCoefficient("u");
    auto & v = coefficients.getScalarCoefficient("v");
    // k = 1 + u^2 + v + |curl h|^2 and its derivatives
    _curl_h_sq = std::make_unique<mfem::InnerProductCoefficient>(curl_h, curl_h);
    _k_scalar = std::make_unique<mfem::TransformedCoefficient>(
        &u, &v, [](mfem::real_t u, mfem::real_t v) { return 1.0 + u * u + v; });
    coefficients.declareScalar<mfem::SumCoefficient>("k", *_k_scalar, *_curl_h_sq);
    coefficients.declareScalar<mfem::ProductCoefficient>("dk_du", 2.0, u);
    coefficients.declareScalar<mfem::ProductCoefficient>("curlh_dk_dcurlh", 2.0, *_curl_h_sq);
  }

protected:
  void addVariable(const std::string & name, std::unique_ptr<mfem::FiniteElementCollection> fec)
  {
    auto * const pmesh = _mfem_mesh_ptr->getMFEMParMeshPtr().get();
    _fespaces.push_back(std::make_unique<mfem::ParFiniteElementSpace>(pmesh, fec.get()));
    _fecs.push_back(std::move(fec));
    auto gf = std::make_shared<mfem::ParGridFunction>(_fespaces.back().get());
    *gf = 0.0;
    _mfem_problem->getProblemData().gridfunctions.Register(name, gf);
  }

  template <typename T>
  std::shared_ptr<T> addSharedObject(const std::string & type, InputParameters & params)
  {
    return _mfem_problem->addObject<T>(type, type + std::to_string(_num_objects++), params).front();
  }

  std::shared_ptr<MFEMKernel> diffusion(const std::string & var_name)
  {
    auto params = _factory.getValidParams("MFEMDiffusionKernel");
    params.set<VariableName>("variable") = var_name;
    return addSharedObject<MFEMKernel>("MFEMDiffusionKernel", params);
  }

  template <class T>
  std::shared_ptr<T> solutionDependentTerms(const std::string & type,
                                            const std::string & test_var_name,
                                            const std::string & trial_var_name)
  {
    auto params = _factory.getValidParams(type);
    params.set<VariableName>("variable") = test_var_name;
    params.set<VariableName>("trial_variable") = trial_var_name;
    return addSharedObject<T>(type, params);
  }

  /// Kernel parameters setting k to depend on u and v
  InputParameters coupledParams(const std::string & type, const std::string & var_name)
  {
    auto params = _factory.getValidParams(type);
    params.set<VariableName>("variable") = var_name;
    params.set<MFEMScalarCoefficientName>("k_coefficient") = "k";
    params.set<std::vector<VariableName>>("coupled_variables") = {"u", "v"};
    params.set<std::vector<MFEMScalarCoefficientName>>("dk_dcoupled_coefficients") = {"dk_du",
                                                                                      "1."};
    return params;
  }

  /// Add terms coupling u and v in both the domain and on the boundary, and terms added through
  /// nonlinear form integrators, with u fixed on boundary 1
  void addCoupledSystem(Moose::MFEM::EquationSystem & system)
  {
    for (const std::string test_var_name : {"u", "v"})
    {
      system.AddKernel(diffusion(test_var_name));
      auto params = _factory.getValidParams("TestNonlinearFormKernel");
      params.set<VariableName>("variable") = test_var_name;
      system.AddKernel(addSharedObject<MFEMKernel>("TestNonlinearFormKernel", params));
      params = _factory.getValidParams("TestNonlinearFormBC");
      params.set<VariableName>("variable") = test_var_name;
      system.AddIntegratedBC(addSharedObject<MFEMIntegratedBC>("TestNonlinearFormBC", params));
      // With trial variable v, the term linear in it is off the diagonal in the equation for u, and
      // on it in the equation for v
      system.AddKernel(
          solutionDependentTerms<MFEMKernel>("TestSolutionDependentKernel", test_var_name, "v"));
      system.AddIntegratedBC(
          solutionDependentTerms<MFEMIntegratedBC>("TestSolutionDependentBC", test_var_name, "v"));
    }
    auto params = _factory.getValidParams("MFEMScalarDirichletBC");
    params.set<VariableName>("variable") = "u";
    params.set<std::vector<BoundaryName>>("boundary") = {"1"};
    system.AddEssentialBC(addSharedObject<MFEMEssentialBC>("MFEMScalarDirichletBC", params));
  }

  /// Initialise and form the system
  void form(Moose::MFEM::EquationSystem & system)
  {
    auto & data = _mfem_problem->getProblemData();
    system.Init(data.gridfunctions, data.cmplx_gridfunctions, mfem::AssemblyLevel::LEGACY);

    _offsets.SetSize(system.GetTrialVarNames().size() + 1);
    _offsets[0] = 0;
    for (const auto i : index_range(system.GetTrialVarNames()))
      _offsets[i + 1] =
          data.gridfunctions.Get(system.GetTrialVarNames()[i])->ParFESpace()->GetTrueVSize();
    _offsets.PartialSum();
    mfem::BlockVector x(_offsets), rhs(_offsets);
    system.FormSystem(x, rhs);
  }

  /// State and direction to linearize the system about and along. Constrained DoFs do not change.
  void randomStateAndDirection(Moose::MFEM::EquationSystem & system,
                               mfem::BlockVector & x,
                               mfem::BlockVector & dx)
  {
    x.Update(_offsets);
    dx.Update(_offsets);
    x.Randomize(1);
    dx.Randomize(2);
    for (const auto i : index_range(system.GetTrialVarNames()))
      dx.GetBlock(i).SetSubVector(system.GetEssentialTrueDofs(system.GetTrialVarNames()[i]), 0.0);
  }

  /// Check the Jacobian of the system against a central difference of its residual
  void checkJacobian(Moose::MFEM::EquationSystem & system)
  {
    mfem::BlockVector x, dx;
    randomStateAndDirection(system, x, dx);

    // Truncation and round-off errors relative to the derivative are then about 1e-8 and 1e-12
    const mfem::real_t eps = 1e-4;
    mfem::Vector x_eps(x), difference(x.Size()), residual(x.Size());
    x_eps.Add(eps, dx);
    system.Mult(x_eps, difference);
    x_eps.Add(-2.0 * eps, dx);
    system.Mult(x_eps, residual);
    difference -= residual;
    difference /= 2.0 * eps;

    // The last state evaluated was not x, so this also checks that the coefficients are updated
    mfem::Vector derivative(x.Size());
    system.GetGradient(x).Mult(dx, derivative);

    ASSERT_GT(derivative.Norml2(), 0.0);
    difference -= derivative;
    EXPECT_LT(difference.Norml2(), 1e-6 * derivative.Norml2());
  }

  std::vector<std::unique_ptr<mfem::FiniteElementCollection>> _fecs;
  std::vector<std::unique_ptr<mfem::ParFiniteElementSpace>> _fespaces;
  std::unique_ptr<mfem::Coefficient> _curl_h_sq, _k_scalar;
  mfem::Array<int> _offsets;
  unsigned int _num_objects = 0;
};

/**
 * Every block of the Jacobian must be the derivative of the residual, for sources and terms linear
 * in a trial variable, in the domain and on the boundary.
 */
TEST_F(MFEMSolutionDependentFormsTest, Jacobian)
{
  Moose::MFEM::EquationSystem system;
  addCoupledSystem(system);
  form(system);
  EXPECT_TRUE(system.IsNonlinear());
  checkJacobian(system);
}

/**
 * The same must hold for the couplings formed by each kernel with a solution-dependent coefficient,
 * when the spaces of the variables differ in order.
 */
TEST_F(MFEMSolutionDependentFormsTest, KernelJacobians)
{
  auto curl_curl_params = coupledParams("MFEMNLCurlCurlKernel", "h");
  curl_curl_params.set<MFEMScalarCoefficientName>("curlu_dk_dcurlu_coefficient") =
      "curlh_dk_dcurlh";
  auto joule_heating_params = coupledParams("MFEMNLJouleHeatingKernel", "u");
  joule_heating_params.set<VariableName>("curl_variable") = "h";
  joule_heating_params.set<MFEMScalarCoefficientName>("curlu_dk_dcurlu_coefficient") =
      "curlh_dk_dcurlh";
  // k depends on h here too, but not in the Jacobian of this kernel, so replace it by 1 + u^2 + v
  _mfem_problem->getCoefficients().declareScalar<mfem::SumCoefficient>("k_scalar", 0.0, *_k_scalar);
  auto diffusion_params = coupledParams("MFEMNLDiffusionKernel", "v");
  diffusion_params.set<MFEMScalarCoefficientName>("k_coefficient") = "k_scalar";
  diffusion_params.set<std::vector<VariableName>>("coupled_variables") = {"u"};
  diffusion_params.set<std::vector<MFEMScalarCoefficientName>>("dk_dcoupled_coefficients") = {
      "dk_du"};
  diffusion_params.set<MFEMScalarCoefficientName>("dk_du_coefficient") = "1.";

  Moose::MFEM::EquationSystem system;
  system.AddKernel(addSharedObject<MFEMKernel>("MFEMNLCurlCurlKernel", curl_curl_params));
  system.AddKernel(addSharedObject<MFEMKernel>("MFEMNLJouleHeatingKernel", joule_heating_params));
  system.AddKernel(addSharedObject<MFEMKernel>("MFEMNLDiffusionKernel", diffusion_params));
  form(system);
  checkJacobian(system);
}

/**
 * The same must hold for the convective heat flux boundary condition, with a heat transfer
 * coefficient and far-field temperature that both depend on the temperature.
 */
TEST_F(MFEMSolutionDependentFormsTest, ConvectiveHeatFluxBCJacobian)
{
  // h = 1 + u^2, with dh/du = 2u given by "dk_du", and T_inf = u^2 / 2, with dT_inf/du = u
  auto & coefficients = _mfem_problem->getCoefficients();
  auto & u = coefficients.getScalarCoefficient("u");
  coefficients.declareScalar<mfem::TransformedCoefficient>(
      "h", &u, [](mfem::real_t u) { return 1.0 + u * u; });
  coefficients.declareScalar<mfem::TransformedCoefficient>(
      "T_inf", &u, [](mfem::real_t u) { return 0.5 * u * u; });
  auto params = _factory.getValidParams("MFEMNLConvectiveHeatFluxBC");
  params.set<VariableName>("variable") = "u";
  params.set<MFEMScalarCoefficientName>("heat_transfer_coefficient") = "h";
  params.set<MFEMScalarCoefficientName>("d_heat_transfer_dT_coefficient") = "dk_du";
  params.set<MFEMScalarCoefficientName>("T_infinity") = "T_inf";
  params.set<MFEMScalarCoefficientName>("d_T_infinity_dT_coefficient") = "u";

  Moose::MFEM::EquationSystem system;
  system.AddKernel(diffusion("u"));
  system.AddIntegratedBC(addSharedObject<MFEMIntegratedBC>("MFEMNLConvectiveHeatFluxBC", params));
  form(system);
  checkJacobian(system);
}

/**
 * Time-dependent equation systems multiply all terms other than time derivatives by the timestep.
 */
TEST_F(MFEMSolutionDependentFormsTest, TimeStepScaling)
{
  Moose::MFEM::EquationSystem steady;
  addCoupledSystem(steady);
  form(steady);

  mfem::real_t dt = 0.125;
  Moose::MFEM::TimeDependentEquationSystem transient(
      _mfem_problem->getProblemData().time_derivative_map);
  addCoupledSystem(transient);
  transient.SetTimeStep(dt);
  form(transient);
  checkJacobian(transient);

  mfem::BlockVector x, dx;
  randomStateAndDirection(steady, x, dx);
  mfem::BlockVector steady_residual(_offsets), transient_residual(_offsets);
  steady.Mult(x, steady_residual);
  transient.Mult(x, transient_residual);
  // Constrained DoFs are not scaled
  for (auto * const residual : {&steady_residual, &transient_residual})
    residual->GetBlock(0).SetSubVector(steady.GetEssentialTrueDofs("u"), 0.0);
  transient_residual.Add(-dt, steady_residual);
  EXPECT_LT(transient_residual.Norml2(), 1e-12 * steady_residual.Norml2());
}

/**
 * The linear operator and Jacobian must not depend on the format they are supplied in, and must
 * have a unit diagonal on constrained DoFs.
 */
TEST_F(MFEMSolutionDependentFormsTest, BlockOperator)
{
  Moose::MFEM::EquationSystem merged, blocked;
  blocked.SetBlockOperatorRequired(true);
  for (auto * const system : {&merged, &blocked})
  {
    addCoupledSystem(*system);
    form(*system);
  }
  checkJacobian(blocked);

  mfem::BlockVector x, dx;
  randomStateAndDirection(merged, x, dx);
  const auto & merged_jacobian = merged.GetGradient(x);
  const auto & blocked_jacobian = blocked.GetGradient(x);
  ASSERT_NE(dynamic_cast<const mfem::HypreParMatrix *>(&merged_jacobian), nullptr);
  const auto * const block_op = dynamic_cast<const mfem::BlockOperator *>(&blocked_jacobian);
  ASSERT_NE(block_op, nullptr);

  for (const auto & [merged_op, blocked_op] :
       {std::make_pair(&merged_jacobian, &blocked_jacobian),
        std::make_pair(static_cast<const mfem::Operator *>(merged.GetLinearOperator().Ptr()),
                       static_cast<const mfem::Operator *>(blocked.GetLinearOperator().Ptr()))})
  {
    mfem::Vector merged_action(x.Size()), blocked_action(x.Size());
    merged_op->Mult(x, merged_action);
    blocked_op->Mult(x, blocked_action);
    blocked_action -= merged_action;
    EXPECT_LT(blocked_action.Norml2(), 1e-12 * merged_action.Norml2());
  }

  const auto & ess_tdofs = blocked.GetEssentialTrueDofs("u");
  ASSERT_GT(ess_tdofs.Size(), 0);
  mfem::Vector diagonal;
  dynamic_cast<const mfem::HypreParMatrix &>(block_op->GetBlock(0, 0)).GetDiag(diagonal);
  for (const auto tdof : ess_tdofs)
    EXPECT_DOUBLE_EQ(diagonal(tdof), 1.0);
}

/**
 * Mixed bilinear form kernels with coupled variables must have the same action as with constant
 * coefficients of the same value, but be re-evaluated when the solution changes.
 */
TEST_F(MFEMSolutionDependentFormsTest, MixedBilinearFormKernel)
{
  const auto mixed_kernel = [this](const std::string & coefficient, const bool solution_dependent)
  {
    auto params = _factory.getValidParams("MFEMMixedGradGradKernel");
    params.set<VariableName>("variable") = "u";
    params.set<VariableName>("trial_variable") = "v";
    params.set<MFEMScalarCoefficientName>("coefficient") = coefficient;
    if (solution_dependent)
      params.set<std::vector<VariableName>>("coupled_variables") = {"u"};
    return addSharedObject<MFEMKernel>("MFEMMixedGradGradKernel", params);
  };

  Moose::MFEM::EquationSystem expected, system;
  expected.AddKernel(mixed_kernel("3.", false));
  system.AddKernel(mixed_kernel("u", true));
  for (auto * const es : {&expected, &system})
  {
    for (const std::string var_name : {"u", "v"})
      es->AddKernel(diffusion(var_name));
    form(*es);
  }
  EXPECT_FALSE(expected.IsNonlinear());
  EXPECT_TRUE(system.IsNonlinear());

  // The systems were formed with u = 0
  mfem::BlockVector x, dx;
  randomStateAndDirection(system, x, dx);
  x.GetBlock(0) = 3.0;
  mfem::Vector expected_action(x.Size()), action(x.Size());
  expected.Mult(x, expected_action);
  system.Mult(x, action);
  action -= expected_action;
  EXPECT_LT(action.Norml2(), 1e-12 * expected_action.Norml2());

  // Likewise for the derivative with respect to the trial variable
  dx.GetBlock(0) = 0.0;
  expected.GetGradient(x).Mult(dx, expected_action);
  system.GetGradient(x).Mult(dx, action);
  action -= expected_action;
  EXPECT_LT(action.Norml2(), 1e-12 * expected_action.Norml2());
}

TEST_F(MFEMSolutionDependentFormsTest, Errors)
{
  const auto expect_error = [](const auto & function, const std::string & message)
  {
    try
    {
      function();
      FAIL() << "Expected error: " << message;
    }
    catch (const std::runtime_error & error)
    {
      EXPECT_NE(std::string(error.what()).find(message), std::string::npos) << error.what();
    }
  };

  {
    Moose::MFEM::EquationSystem system;
    system.AddKernel(diffusion("u"));
    system.AddKernel(solutionDependentTerms<MFEMKernel>("TestSolutionDependentDGKernel", "u", "u"));
    expect_error([&] { form(system); }, "not currently supported for MFEM DG kernels");
  }
  {
    auto & time_derivative_map = _mfem_problem->getProblemData().time_derivative_map;
    time_derivative_map.addTimeDerivativeAssociation("v", "dv_dt");
    _mfem_problem->getProblemData().gridfunctions.Register(
        "dv_dt", std::make_shared<mfem::ParGridFunction>(_fespaces[1].get()));
    Moose::MFEM::TimeDependentEquationSystem system(time_derivative_map);
    system.AddKernel(diffusion("v"));
    system.AddKernel(
        solutionDependentTerms<MFEMKernel>("TestSolutionDependentKernel", "v", "dv_dt"));
    expect_error([&] { form(system); },
                 "not currently supported for terms acting on time derivatives");
  }
}

#endif
