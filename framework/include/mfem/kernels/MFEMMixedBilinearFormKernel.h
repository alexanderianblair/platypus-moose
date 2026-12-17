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
 * Class to construct an MFEM mixed bilinear form integrator to apply to the equation system.
 */
class MFEMMixedBilinearFormKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMMixedBilinearFormKernel(const InputParameters & parameters);
  ~MFEMMixedBilinearFormKernel() = default;

  /// Get name of the trial variable (gridfunction) the kernel acts on.
  /// Defaults to the name of the test variable labelling the weak form.
  virtual const VariableName & getTrialVariableName() const override;

  /// Create MFEM mixed bilinear form integrator. Ownership managed by the caller.
  virtual mfem::BilinearFormIntegrator * createMBFIntegrator() { return nullptr; }

  /// We override these to optionally transpose the mixed bilinear form integrator, and to supply it
  /// through the one appropriate to whether its coefficients depend on the solution.
  virtual mfem::BilinearFormIntegrator * createBFIntegrator() override;
  virtual mfem::BilinearFormIntegrator * createNLBFIntegrator() override;

protected:
  /// Name of the trial variable that the kernel is applied to.
  const VariableName _trial_var_name;
  /// Bool controlling whether to add the transpose of the integrator to the system
  bool _transpose;
  /// Whether the coefficients of the integrator depend on variables solved for
  const bool _solution_dependent;

private:
  /// Create the integrator, transposed if requested. Ownership managed by the caller.
  mfem::BilinearFormIntegrator * createTransposableIntegrator();
};

#endif
