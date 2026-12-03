//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#pragma once

#include "MFEMElementIntegralVariablePostprocessor.h"

/**
 * Computes the volumetric integral of the real or imaginary part of a complex scalar MFEM
 * variable over the mesh or a subset of subdomains.
 */
class MFEMComplexElementIntegralVariablePostprocessor
  : public MFEMElementIntegralVariablePostprocessor
{
public:
  static InputParameters validParams();

  MFEMComplexElementIntegralVariablePostprocessor(const InputParameters & parameters);
};

#endif
