//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMNLDiffusionKernel.h"
#include "MFEMProblem.h"
#include "CustomRuleIntegrator.h"
#include "ScaleIntegrator.h"

registerMooseObject("MooseApp", MFEMNLDiffusionKernel);

namespace
{
/// Default rule of mfem::DiffusionIntegrator
const mfem::IntegrationRule &
diffusionRule(const mfem::FiniteElement & fe)
{
  return mfem::DiffusionIntegrator::GetRule(fe, fe);
}

/// Integrator of ((dk/dc) grad u dc, grad v), the derivative of (k grad u, grad v) with respect to
/// a scalar c that k depends on, given the coefficient (dk/dc) grad u
mfem::BilinearFormIntegrator *
diffusivityDerivativeIntegrator(mfem::VectorCoefficient & dk_dc_grad_trial_coef)
{
  // mfem::MixedScalarWeakDivergenceIntegrator includes a negative sign
  return new Moose::MFEM::ScaleIntegrator(
      new Moose::MFEM::CustomRuleIntegrator<mfem::MixedScalarWeakDivergenceIntegrator>(
          diffusionRule, dk_dc_grad_trial_coef),
      -1.0,
      true);
}
}

InputParameters
MFEMNLDiffusionKernel::validParams()
{
  InputParameters params = MFEMNLCoupledCoefficientKernel::validParams();
  params.addClassDescription("Adds the domain integrator to an MFEM problem for the nonlinear form "
                             "$(k(u) \\vec\\nabla u, \\vec\\nabla v)_\\Omega$ "
                             "arising from the weak form of the non-linear operator "
                             "$- \\vec\\nabla \\cdot (k(u) \\vec\\nabla u)$.");
  params.addParam<MFEMScalarCoefficientName>(
      "k_coefficient", "1.", "Name of property for nonlinear diffusivity coefficient k(u).");
  params.addParam<MFEMScalarCoefficientName>(
      "dk_du_coefficient",
      "0.",
      "Name of property partial derivative of diffusivity coefficient k(u) with respect to the "
      "trial variable u.");
  return params;
}

MFEMNLDiffusionKernel::MFEMNLDiffusionKernel(const InputParameters & parameters)
  : MFEMNLCoupledCoefficientKernel(parameters),
    _k_coef(getScalarCoefficient("k_coefficient")),
    _grad_trial_coef(getMFEMProblem().getGridFunction(getTrialVariableName()).get()),
    _dk_du_grad_trial_coef(getScalarCoefficient("dk_du_coefficient"), _grad_trial_coef)
{
  if (_dk_dcoupled_coefs.count(getTrialVariableName()))
    paramError(
        "coupled_variables",
        "The dependence of the diffusivity on the variable this kernel acts on must be given "
        "by 'dk_du_coefficient' instead.");
  for (const auto & [coupled_var_name, dk_dcoupled_coef] : _dk_dcoupled_coefs)
    _dk_dcoupled_grad_trial_coefs.try_emplace(
        coupled_var_name, *dk_dcoupled_coef, _grad_trial_coef);
}

mfem::BilinearFormIntegrator *
MFEMNLDiffusionKernel::createBFIntegrator()
{
  return new mfem::DiffusionIntegrator(_k_coef);
}

mfem::BilinearFormIntegrator *
MFEMNLDiffusionKernel::createJacobianIntegrator()
{
  // With the derivative left at its default of zero, only the term of createBFIntegrator()
  // remains, which the equation system then adds itself
  if (!isParamSetByUser("dk_du_coefficient"))
    return nullptr;

  // (k grad du + (dk/du) grad u du, grad v)
  auto * const sum = new mfem::SumIntegrator;
  sum->AddIntegrator(createBFIntegrator());
  sum->AddIntegrator(diffusivityDerivativeIntegrator(_dk_du_grad_trial_coef));
  return sum;
}

mfem::BilinearFormIntegrator *
MFEMNLDiffusionKernel::createOffDiagJacobianIntegrator(const std::string & jvar_name)
{
  const auto it = _dk_dcoupled_grad_trial_coefs.find(jvar_name);
  return it == _dk_dcoupled_grad_trial_coefs.end() ? nullptr
                                                   : diffusivityDerivativeIntegrator(it->second);
}

#endif
