//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMComplexScalarKernel.h"
#include "MFEMProblem.h"

registerMooseObject("MooseApp", MFEMComplexScalarKernel);

InputParameters
MFEMComplexScalarKernel::validParams()
{
  InputParameters params = MFEMScalarKernel::validParams();
  params.addClassDescription("Holds scalar kernels for the real and imaginary parts of a complex "
                             "term in the equation of a complex MFEM scalar variable.");
  params.addParam<VariableName>("trial_variable",
                                "Scalar variable multiplied by the coefficients of the components. "
                                "Defaults to 'variable'.");
  return params;
}

MFEMComplexScalarKernel::MFEMComplexScalarKernel(const InputParameters & parameters)
  : MFEMScalarKernel(parameters),
    _trial_var_name(isParamValid("trial_variable") ? getParam<VariableName>("trial_variable")
                                                   : _test_var_name)
{
  if (getMFEMProblem().getNumericType() != MFEMProblem::NumericType::COMPLEX)
    mooseError(
        "Scalar kernels of type '", type(), "' require a problem with numeric_type = complex.");
  if (!getMFEMProblem().getProblemData().scalar_variables.Has(_trial_var_name))
    paramError("trial_variable", "'", _trial_var_name, "' is not an MFEM scalar variable.");
}

bool
MFEMComplexScalarKernel::isBilinear() const
{
  return (_real_kernel && _real_kernel->isBilinear()) ||
         (_imag_kernel && _imag_kernel->isBilinear());
}

std::complex<mfem::real_t>
MFEMComplexScalarKernel::computeComplexBilinearValue()
{
  return std::complex<mfem::real_t>(_real_kernel ? _real_kernel->computeBilinearValue() : 0,
                                    _imag_kernel ? _imag_kernel->computeBilinearValue() : 0);
}

std::complex<mfem::real_t>
MFEMComplexScalarKernel::computeComplexLinearValue()
{
  return std::complex<mfem::real_t>(_real_kernel ? _real_kernel->computeLinearValue() : 0,
                                    _imag_kernel ? _imag_kernel->computeLinearValue() : 0);
}

#endif
