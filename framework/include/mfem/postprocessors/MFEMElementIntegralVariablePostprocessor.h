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
 * Computes the volumetric integral of a scalar MFEM variable over the mesh or a subset of
 * subdomains.
 */
class MFEMElementIntegralVariablePostprocessor : public MFEMPostprocessor,
                                                 public MFEMBlockRestrictable
{
public:
  static InputParameters validParams();

  MFEMElementIntegralVariablePostprocessor(const InputParameters & parameters);

  void initialize() override {}
  void execute() override;

  PostprocessorValue getValue() const override;

protected:
  /// Integrate the given scalar gridfunction, such as a part of a complex variable
  MFEMElementIntegralVariablePostprocessor(const InputParameters & parameters,
                                           mfem::ParGridFunction & var);

  /// The volume of the mesh, or of the subdomains the integral is restricted to
  mfem::real_t volume();

private:
  /// The scalar gridfunction to integrate
  mfem::ParGridFunction & _var;
  /// Constant coefficient of value 1 integrated against the variable
  mfem::ConstantCoefficient _one;
  /// Linear form used to accumulate the integral of the variable over elements
  mfem::ParLinearForm _lf;
  /// Cached computed integral returned by getValue()
  mfem::real_t _integral{0};
};

#endif
