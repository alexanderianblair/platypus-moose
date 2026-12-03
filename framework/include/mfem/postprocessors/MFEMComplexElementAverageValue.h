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

#include "MFEMComplexElementIntegralVariablePostprocessor.h"

/**
 * Computes the volumetric average of the real or imaginary part of a complex scalar MFEM variable
 * over the mesh or a subset of subdomains.
 */
class MFEMComplexElementAverageValue : public MFEMComplexElementIntegralVariablePostprocessor
{
public:
  static InputParameters validParams();

  MFEMComplexElementAverageValue(const InputParameters & parameters);

  void execute() override;

  PostprocessorValue getValue() const override;

private:
  /// Volume of the mesh, or of the subdomains averaged over; one until first computed, so that
  /// the average of the zero integral before then is zero
  mfem::real_t _volume{1};
};

#endif
