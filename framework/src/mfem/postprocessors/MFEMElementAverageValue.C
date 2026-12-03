//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMElementAverageValue.h"

registerMooseObject("MooseApp", MFEMElementAverageValue);

InputParameters
MFEMElementAverageValue::validParams()
{
  InputParameters params = MFEMElementIntegralVariablePostprocessor::validParams();
  params.setDocString("variable", "Name of the scalar variable to average.");
  params.addClassDescription("Computes the volumetric average of a scalar MFEM variable.");
  return params;
}

MFEMElementAverageValue::MFEMElementAverageValue(const InputParameters & parameters)
  : MFEMElementIntegralVariablePostprocessor(parameters)
{
}

void
MFEMElementAverageValue::execute()
{
  MFEMElementIntegralVariablePostprocessor::execute();
  _volume = volume();
}

PostprocessorValue
MFEMElementAverageValue::getValue() const
{
  return MFEMElementIntegralVariablePostprocessor::getValue() / _volume;
}

#endif
