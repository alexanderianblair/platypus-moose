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
#include "MFEMKernel.h"

/**
 * Base class for nonlinear kernels with a coefficient k that may depend on scalar variables c_i in
 * addition to the variable the kernel acts on.
 */
class MFEMNLCoupledCoefficientKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMNLCoupledCoefficientKernel(const InputParameters & parameters);

  bool hasSolutionDependentCoefficients() const override { return true; }

protected:
  /// Derivatives dk/dc_i, labelled by the name of c_i
  std::map<std::string, mfem::Coefficient *> _dk_dcoupled_coefs;
};

#endif
