//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMComplexScalarVariable.h"

registerMooseObject("MooseApp", MFEMComplexScalarVariable);

InputParameters
MFEMComplexScalarVariable::validParams()
{
  InputParameters params = MFEMScalarVariable::validParams();
  params.addClassDescription("Class for adding complex scalar variables (single global complex "
                             "unknowns, not associated with a finite element space) to complex "
                             "MFEM problems.");
  return params;
}

MFEMComplexScalarVariable::MFEMComplexScalarVariable(const InputParameters & parameters)
  : MFEMScalarVariable(parameters, /*num_components=*/2)
{
}

#endif
