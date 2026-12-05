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

#include "MFEMComplexKernel.h"

/**
 * Holds MFEMScalarCouplingKernel objects for the real and imaginary parts of a complex term
 * coupling a complex MFEM field variable and a complex MFEM scalar variable.
 */
class MFEMComplexScalarCouplingKernel : public MFEMComplexKernel
{
public:
  static InputParameters validParams();

  MFEMComplexScalarCouplingKernel(const InputParameters & parameters);

  virtual const VariableName & getTrialVariableName() const override { return _trial_var_name; }

  /// Whether the test variable is the scalar variable, so that the kernel contributes to the
  /// equation of the scalar variable rather than to that of the field variable.
  bool isScalarTest() const { return _scalar_test; }

private:
  /// Name of the trial variable that the kernel is applied to.
  const VariableName _trial_var_name;
  /// Whether the test variable is the scalar variable.
  const bool _scalar_test;
};

#endif
