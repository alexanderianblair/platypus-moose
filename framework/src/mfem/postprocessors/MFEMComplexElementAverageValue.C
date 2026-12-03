//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMComplexElementAverageValue.h"

registerMooseObject("MooseApp", MFEMComplexElementAverageValue);

InputParameters
MFEMComplexElementAverageValue::validParams()
{
  InputParameters params = MFEMComplexElementIntegralVariablePostprocessor::validParams();
  params.setDocString("variable", "Name of the complex scalar variable to average.");
  params.setDocString("part", "Which part of the variable to average.");
  params.addClassDescription("Computes the volumetric average of the real or imaginary part of a "
                             "complex scalar MFEM variable.");
  return params;
}

MFEMComplexElementAverageValue::MFEMComplexElementAverageValue(const InputParameters & parameters)
  : MFEMComplexElementIntegralVariablePostprocessor(parameters)
{
}

void
MFEMComplexElementAverageValue::execute()
{
  MFEMComplexElementIntegralVariablePostprocessor::execute();
  _volume = volume();
}

PostprocessorValue
MFEMComplexElementAverageValue::getValue() const
{
  return MFEMComplexElementIntegralVariablePostprocessor::getValue() / _volume;
}

#endif
