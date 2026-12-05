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

#include "MFEMScalarKernel.h"

#include <complex>

/**
 * Holds MFEMScalarKernel objects for the real and imaginary parts of a complex term, involving
 * only scalar variables, in the equation of a complex MFEM scalar variable.
 */
class MFEMComplexScalarKernel : public MFEMScalarKernel
{
public:
  static InputParameters validParams();

  MFEMComplexScalarKernel(const InputParameters & parameters);

  virtual const VariableName & getTrialVariableName() const override { return _trial_var_name; }

  /// Whether either component adds a term proportional to the trial variable.
  virtual bool isBilinear() const override;

  /// Complex coefficient of the trial variable on the left hand side of the equation, whose real
  /// and imaginary parts are those of the real and imaginary components.
  std::complex<mfem::real_t> computeComplexBilinearValue();

  /// Complex contribution to the right hand side of the equation, whose real and imaginary parts
  /// are those of the real and imaginary components.
  std::complex<mfem::real_t> computeComplexLinearValue();

  void setRealKernel(std::shared_ptr<MFEMScalarKernel> kernel) { _real_kernel = std::move(kernel); }
  void setImagKernel(std::shared_ptr<MFEMScalarKernel> kernel) { _imag_kernel = std::move(kernel); }

private:
  /// Name of the scalar variable multiplied by the coefficients of the components.
  const VariableName & _trial_var_name;
  /// Kernel for the real part, if any.
  std::shared_ptr<MFEMScalarKernel> _real_kernel;
  /// Kernel for the imaginary part, if any.
  std::shared_ptr<MFEMScalarKernel> _imag_kernel;
};

#endif
