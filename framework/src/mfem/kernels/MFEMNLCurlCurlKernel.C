//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMNLCurlCurlKernel.h"
#include "MFEMProblem.h"
#include "CustomRuleIntegrator.h"
#include "MixedScalarVectorCurlIntegrator.h"

registerMooseObject("MooseApp", MFEMNLCurlCurlKernel);

namespace
{
/// Default rule of mfem::CurlCurlIntegrator
const mfem::IntegrationRule &
curlCurlRule(const mfem::FiniteElement & fe)
{
  const auto order = 2 * fe.GetOrder() - (fe.Space() == mfem::FunctionSpace::Pk ? 2 : 0);
  return mfem::IntRules.Get(fe.GetGeomType(), order);
}
}

InputParameters
MFEMNLCurlCurlKernel::validParams()
{
  InputParameters params = MFEMNLCoupledCoefficientKernel::validParams();
  params.addClassDescription(
      "Adds the domain integrator to an MFEM problem for the nonlinear form "
      "$(k(|\\vec \\nabla \\times \\vec u|) \\vec \\nabla \\times \\vec u, \\vec \\nabla \\times "
      "\\vec v)_\\Omega$ "
      "arising from the weak form of the non-linear operator "
      "$\\vec \\nabla \\times (k(|\\vec \\nabla \\times \\vec u|) \\vec \\nabla \\times \\vec "
      "u)$.");
  params.addParam<MFEMScalarCoefficientName>(
      "k_coefficient",
      "1.",
      "Name of the nonlinear coefficient $k(|\\vec\\nabla \\times \\vec u|)$.");
  params.addParam<MFEMScalarCoefficientName>(
      "curlu_dk_dcurlu_coefficient",
      "0.",
      "Name of the coefficient representing "
      "$|\\vec \\nabla \\times \\vec u| \\partial k(|\\nabla "
      "\\times \\vec u|)/\\partial |\\nabla \\times \\vec u|$");
  params.addParam<mfem::real_t>(
      "curlu_zero_tol",
      1e-32,
      "Tolerance used for normalizing the curl vector when forming the Jacobian.");
  return params;
}

MFEMNLCurlCurlKernel::MFEMNLCurlCurlKernel(const InputParameters & parameters)
  : MFEMNLCoupledCoefficientKernel(parameters),
    _k_coef(getScalarCoefficient("k_coefficient")),
    _curlu_vec_coef(getVectorCoefficientByName(getTrialVariableName() + "_curl")),
    _curlu_hat_coef(_curlu_vec_coef, getParam<mfem::real_t>("curlu_zero_tol")),
    _curlu_hat_outer_coef(_curlu_hat_coef, _curlu_hat_coef),
    _dk_dcurlu_curlu_coef(getScalarCoefficient("curlu_dk_dcurlu_coefficient"),
                          _curlu_hat_outer_coef),
    _identity_coef(_curlu_vec_coef.GetVDim()),
    _k_identity_coef(_k_coef, _identity_coef),
    _dflux_dcurlu_coef(_k_identity_coef, _dk_dcurlu_curlu_coef)
{
  for (const auto & [coupled_var_name, dk_dcoupled_coef] : _dk_dcoupled_coefs)
    _dk_dcoupled_curlu_coefs.try_emplace(coupled_var_name, *dk_dcoupled_coef, _curlu_vec_coef);
}

mfem::BilinearFormIntegrator *
MFEMNLCurlCurlKernel::createBFIntegrator()
{
  return new mfem::CurlCurlIntegrator(_k_coef);
}

mfem::BilinearFormIntegrator *
MFEMNLCurlCurlKernel::createJacobianIntegrator()
{
  // (k curl du + |curl u| dk/d|curl u| (hat(curl u) . curl du) hat(curl u), curl v), which includes
  // the term of createBFIntegrator(). With the derivative left at its default of zero, only that
  // term remains, which the equation system then adds itself.
  return isParamSetByUser("curlu_dk_dcurlu_coefficient")
             ? new mfem::CurlCurlIntegrator(_dflux_dcurlu_coef)
             : nullptr;
}

mfem::BilinearFormIntegrator *
MFEMNLCurlCurlKernel::createOffDiagJacobianIntegrator(const std::string & jvar_name)
{
  const auto it = _dk_dcoupled_curlu_coefs.find(jvar_name);
  if (it == _dk_dcoupled_curlu_coefs.end())
    return nullptr;
  // ((dk/dc) curl u dc, curl v)
  return new Moose::MFEM::CustomRuleIntegrator<Moose::MFEM::MixedScalarVectorCurlIntegrator>(
      curlCurlRule, it->second, /*transpose=*/false);
}

#endif
