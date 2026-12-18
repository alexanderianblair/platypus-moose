//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMNLJouleHeatingKernel.h"
#include "MFEMProblem.h"
#include "CustomRuleIntegrator.h"
#include "MixedScalarVectorCurlIntegrator.h"
#include "ScaleIntegrator.h"

registerMooseObject("MooseApp", MFEMNLJouleHeatingKernel);

namespace
{
/// Default rule of mfem::DomainLFIntegrator
const mfem::IntegrationRule &
sourceRule(const mfem::FiniteElement & fe)
{
  return mfem::IntRules.Get(fe.GetGeomType(), 2 * fe.GetOrder());
}
}

InputParameters
MFEMNLJouleHeatingKernel::validParams()
{
  InputParameters params = MFEMNLCoupledCoefficientKernel::validParams();
  params.addClassDescription(
      "Adds the domain integrator to an MFEM problem for the nonlinear source "
      "$(k |\\vec \\nabla \\times \\vec u|^2, v)_\\Omega$, the Joule heating rate of the current "
      "density $\\vec \\nabla \\times \\vec u$ in a conductor of resistivity $k$.");
  params.addRequiredParam<VariableName>(
      "curl_variable",
      "Name of the H(curl) variable $\\vec u$ whose curl is the current density, such as the "
      "magnetic field in the H formulation.");
  params.addParam<MFEMScalarCoefficientName>(
      "k_coefficient",
      "1.",
      "Name of the resistivity coefficient $k(|\\vec\\nabla \\times \\vec u|)$.");
  params.addParam<MFEMScalarCoefficientName>(
      "curlu_dk_dcurlu_coefficient",
      "0.",
      "Name of the coefficient representing "
      "$|\\vec \\nabla \\times \\vec u| \\partial k(|\\nabla "
      "\\times \\vec u|)/\\partial |\\nabla \\times \\vec u|$");
  return params;
}

MFEMNLJouleHeatingKernel::MFEMNLJouleHeatingKernel(const InputParameters & parameters)
  : MFEMNLCoupledCoefficientKernel(parameters),
    _curl_var_name(getParam<VariableName>("curl_variable")),
    _k_coef(getScalarCoefficient("k_coefficient")),
    _curlu_dk_dcurlu_coef(getScalarCoefficient("curlu_dk_dcurlu_coefficient")),
    _curlu_vec_coef(getVectorCoefficientByName(_curl_var_name + "_curl")),
    _curlu_sq_coef(_curlu_vec_coef, _curlu_vec_coef),
    _heating_coef(_k_coef, _curlu_sq_coef),
    _dheating_dcurlu_scale_coef(_k_coef, _curlu_dk_dcurlu_coef, 2.0, 1.0),
    _dheating_dcurlu_coef(_dheating_dcurlu_scale_coef, _curlu_vec_coef)
{
  for (const auto & [coupled_var_name, dk_dcoupled_coef] : _dk_dcoupled_coefs)
    _dheating_dcoupled_coefs.try_emplace(coupled_var_name, *dk_dcoupled_coef, _curlu_sq_coef);
}

mfem::LinearFormIntegrator *
MFEMNLJouleHeatingKernel::createLFIntegrator()
{
  return new mfem::DomainLFIntegrator(_heating_coef);
}

mfem::BilinearFormIntegrator *
MFEMNLJouleHeatingKernel::createJacobianIntegrator()
{
  return createDerivativeIntegrator(getTestVariableName());
}

mfem::BilinearFormIntegrator *
MFEMNLJouleHeatingKernel::createOffDiagJacobianIntegrator(const std::string & jvar_name)
{
  return createDerivativeIntegrator(jvar_name);
}

mfem::BilinearFormIntegrator *
MFEMNLJouleHeatingKernel::createDerivativeIntegrator(const std::string & var_name)
{
  using namespace Moose::MFEM;

  mfem::BilinearFormIntegrator * integ = nullptr;
  if (var_name == _curl_var_name)
    // ((2 k + |curl u| dk/d|curl u|) curl u . curl du, v)
    integ = new CustomRuleIntegrator<MixedScalarVectorCurlIntegrator>(
        sourceRule, _dheating_dcurlu_coef, /*transpose=*/true);
  else if (const auto it = _dheating_dcoupled_coefs.find(var_name);
           it != _dheating_dcoupled_coefs.end())
    // ((dk/dc) |curl u|^2 dc, v)
    integ = new CustomRuleIntegrator<mfem::MixedScalarMassIntegrator>(sourceRule, it->second);

  // Sources enter the residual with a negative sign
  return integ ? new ScaleIntegrator(integ, -1.0, true) : nullptr;
}

#endif
