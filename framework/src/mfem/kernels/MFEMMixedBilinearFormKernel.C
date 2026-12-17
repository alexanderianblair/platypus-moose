//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMMixedBilinearFormKernel.h"
#include "MFEMProblem.h"

InputParameters
MFEMMixedBilinearFormKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription(
      "Base class for mixed bilinear form kernels, allowing different trial and test variables.");
  params.addParam<VariableName>(
      "trial_variable",
      "The trial variable this kernel is acting on and which will be solved for. If empty "
      "(default), it will be the same as the test variable.");
  params.addParam<bool>(
      "transpose", false, "If true, adds the transpose of the integrator to the system instead.");
  params.addParam<std::vector<VariableName>>(
      "coupled_variables",
      {},
      "Variables solved for in the same equation system that the coefficients of this kernel "
      "depend "
      "on. If there are any, the coefficients are re-evaluated at each nonlinear iteration instead "
      "of once per solve. The derivatives of the coefficients are not included in the Jacobian.");
  return params;
}

MFEMMixedBilinearFormKernel::MFEMMixedBilinearFormKernel(const InputParameters & parameters)
  : MFEMKernel(parameters),
    _trial_var_name(isParamValid("trial_variable") ? getParam<VariableName>("trial_variable")
                                                   : _test_var_name),
    _transpose(getParam<bool>("transpose")),
    _solution_dependent(!getParam<std::vector<VariableName>>("coupled_variables").empty())
{
  if (_solution_dependent && getMFEMProblem().getNumericType() == MFEMProblem::NumericType::COMPLEX)
    paramError("coupled_variables",
               "Solution-dependent coefficients are not supported in complex problems.");
}

const VariableName &
MFEMMixedBilinearFormKernel::getTrialVariableName() const
{
  return _trial_var_name;
}

mfem::BilinearFormIntegrator *
MFEMMixedBilinearFormKernel::createBFIntegrator()
{
  return _solution_dependent ? nullptr : createTransposableIntegrator();
}

mfem::BilinearFormIntegrator *
MFEMMixedBilinearFormKernel::createNLBFIntegrator()
{
  return _solution_dependent ? createTransposableIntegrator() : nullptr;
}

mfem::BilinearFormIntegrator *
MFEMMixedBilinearFormKernel::createTransposableIntegrator()
{
  return _transpose ? new mfem::TransposeIntegrator(createMBFIntegrator()) : createMBFIntegrator();
}
#endif
