//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMComplexScalarCouplingKernel.h"
#include "MFEMScalarCouplingKernel.h"
#include "MFEMProblem.h"

registerMooseObject("MooseApp", MFEMComplexScalarCouplingKernel);

InputParameters
MFEMComplexScalarCouplingKernel::validParams()
{
  InputParameters params = MFEMComplexKernel::validParams();
  params.addClassDescription(
      "Holds kernels coupling an MFEM field variable and an MFEM scalar variable for the real and "
      "imaginary parts of a complex coupling.");
  params.addRequiredParam<VariableName>(
      "trial_variable",
      "The trial variable this kernel is acting on. Exactly one of 'variable' and "
      "'trial_variable' must be an MFEM scalar variable.");
  return params;
}

MFEMComplexScalarCouplingKernel::MFEMComplexScalarCouplingKernel(const InputParameters & parameters)
  : MFEMComplexKernel(parameters, MFEMScalarCouplingKernel::fieldVariableName(parameters)),
    _trial_var_name(getParam<VariableName>("trial_variable")),
    _scalar_test(getMFEMProblem().getProblemData().scalar_variables.Has(_test_var_name))
{
  if (getMFEMProblem().getNumericType() != MFEMProblem::NumericType::COMPLEX)
    mooseError("Kernels of type '", type(), "' require a problem with numeric_type = complex.");
}

#endif
