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

#include "MFEMPostprocessor.h"
#include "MFEMBlockRestrictable.h"

/**
 * Computes the volumetric average, or the integral, of the real or imaginary part of a complex
 * scalar MFEM variable over the mesh or a subset of subdomains.
 */
class MFEMComplexElementAverageValue : public MFEMPostprocessor, public MFEMBlockRestrictable
{
public:
  static InputParameters validParams();

  MFEMComplexElementAverageValue(const InputParameters & parameters);

  void initialize() override {}
  void execute() override;

  PostprocessorValue getValue() const override final;

private:
  /// Reference to the complex MFEM grid function whose average is being computed
  mfem::ParComplexGridFunction & _var;
  /// Whether to average the imaginary part rather than the real part
  const bool _imag;
  /// Whether to return the integral rather than the average
  const bool _integral;
  /// Constant coefficient of value 1 used in integration for volume calculation
  mfem::ConstantCoefficient _one;
  /// Linear form used to accumulate the integral of the variable over elements
  mfem::ParLinearForm _lf;
  /// Cached computed value returned by getValue()
  mfem::real_t _value{0};
};

#endif
