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
    _grad_trial_coef(getMFEMProblem().getGridFunction(getTrialVariableName()).get())
{
  if (_dk_dcoupled_coefs.count(getTrialVariableName()))
    paramError(
        "coupled_variables",
        "The dependence of the diffusivity on the variable this kernel acts on must be given "
        "by 'dk_du_coefficient' instead.");
  for (const auto & [coupled_var_name, dk_dcoupled_coef] : _dk_dcoupled_coefs)
    _dk_dcoupled_grad_trial_coefs.try_emplace(
        coupled_var_name, *dk_dcoupled_coef, _grad_trial_coef);
  // A derivative left at its default of zero adds nothing to the Jacobian
  if (isParamSetByUser("dk_du_coefficient"))
    _dk_dcoupled_grad_trial_coefs.try_emplace(
        getTrialVariableName(), getScalarCoefficient("dk_du_coefficient"), _grad_trial_coef);
}

mfem::BilinearFormIntegrator *
MFEMNLDiffusionKernel::createNLBFIntegrator()
{
  return new mfem::DiffusionIntegrator(_k_coef);
}

mfem::BilinearFormIntegrator *
MFEMNLDiffusionKernel::createNLJacobianIntegrator(const std::string & jacobian_var_name)
{
  const auto it = _dk_dcoupled_grad_trial_coefs.find(jacobian_var_name);
  if (it == _dk_dcoupled_grad_trial_coefs.end())
    return nullptr;
  // ((dk/dc) grad u dc, grad v), where c is u or a coupled variable.
  // mfem::MixedScalarWeakDivergenceIntegrator includes a negative sign.
  auto * const dk_dc_integ = new Moose::MFEM::ScaleIntegrator(
      new Moose::MFEM::JacobianIntegrator<mfem::MixedScalarWeakDivergenceIntegrator>(diffusionRule,
                                                                                     it->second),
      -1.0,
      true);
  if (jacobian_var_name != getTrialVariableName())
    return dk_dc_integ;

  // The derivative with respect to u also includes (k grad du, grad v)
  auto * const sum = new mfem::SumIntegrator;
  sum->AddIntegrator(createNLBFIntegrator());
  sum->AddIntegrator(dk_dc_integ);
  return sum;
}

#endif
