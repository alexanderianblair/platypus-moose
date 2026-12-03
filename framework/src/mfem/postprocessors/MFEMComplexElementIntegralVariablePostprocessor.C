//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMComplexElementIntegralVariablePostprocessor.h"
#include "MFEMProblem.h"

registerMooseObject("MooseApp", MFEMComplexElementIntegralVariablePostprocessor);

namespace
{
/// The real or imaginary part, chosen by the 'part' parameter, of the complex variable
mfem::ParGridFunction &
variablePart(const InputParameters & parameters)
{
  auto & var =
      *cast_ref<MFEMProblem &>(*parameters.getCheckedPointerParam<SubProblem *>("_subproblem"))
           .getComplexGridFunction(parameters.get<VariableName>("variable"));
  return parameters.get<MooseEnum>("part") == "imag" ? var.imag() : var.real();
}
}

InputParameters
MFEMComplexElementIntegralVariablePostprocessor::validParams()
{
  InputParameters params = MFEMElementIntegralVariablePostprocessor::validParams();
  params.setDocString("variable", "Name of the complex scalar variable.");
  MooseEnum part("real imag", "real");
  params.addParam<MooseEnum>("part", part, "Which part of the variable to integrate.");
  params.addClassDescription("Computes the volumetric integral of the real or imaginary part of a "
                             "complex scalar MFEM variable.");
  return params;
}

MFEMComplexElementIntegralVariablePostprocessor::MFEMComplexElementIntegralVariablePostprocessor(
    const InputParameters & parameters)
  : MFEMElementIntegralVariablePostprocessor(parameters, variablePart(parameters))
{
}

#endif
