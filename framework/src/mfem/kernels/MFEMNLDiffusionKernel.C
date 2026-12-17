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
#include "JacobianIntegrator.h"
#include "NLDiffusionIntegrator.h"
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
    _dk_du_coef(getScalarCoefficient("dk_du_coefficient")),
    _trial_var(*getMFEMProblem().getGridFunction(getTrialVariableName())),
    _grad_trial_coef(&_trial_var)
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

mfem::NonlinearFormIntegrator *
MFEMNLDiffusionKernel::createNLIntegrator()
{
  return new Moose::MFEM::NLDiffusionIntegrator(_k_coef, _dk_du_coef, &_trial_var);
}

mfem::BilinearFormIntegrator *
MFEMNLDiffusionKernel::createNLJacobianIntegrator(const std::string & jacobian_var_name)
{
  const auto it = _dk_dcoupled_grad_trial_coefs.find(jacobian_var_name);
  if (it == _dk_dcoupled_grad_trial_coefs.end())
    return nullptr;
  // ((dk/dc) grad u dc, grad v). mfem::MixedScalarWeakDivergenceIntegrator includes a negative
  // sign.
  return new Moose::MFEM::ScaleIntegrator(
      new Moose::MFEM::JacobianIntegrator<mfem::MixedScalarWeakDivergenceIntegrator>(diffusionRule,
                                                                                     it->second),
      -1.0,
      true);
}

#endif
