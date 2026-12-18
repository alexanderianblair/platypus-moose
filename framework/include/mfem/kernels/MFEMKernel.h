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

#include "MFEMObject.h"
#include "MFEMBlockRestrictable.h"
#include "MFEMWeakFormTerm.h"

/**
 * Class to construct an MFEM integrator to apply to the equation system.
 */
class MFEMKernel : public MFEMObject, public MFEMBlockRestrictable, public MFEMWeakFormTerm
{
public:
  static InputParameters validParams();

  MFEMKernel(const InputParameters & parameters);

  virtual ~MFEMKernel() = default;

  /// Get name of the test variable labelling the weak form this kernel is added to
  const VariableName & getTestVariableName() const override { return _test_var_name; }

  /// Get name of the trial variable (gridfunction) the kernel acts on.
  /// Defaults to the name of the test variable labelling the weak form.
  virtual const VariableName & getTrialVariableName() const override { return _test_var_name; }

  /// Method to disambiguate whether we have a regular kernel or a DG Kernel.
  /// DG Kernels are added to (Bi)linear forms with a different method, so
  /// we first perform this check to see what we are dealing with.
  virtual bool isDGKernel() const { return false; }

  ///@{
  /// Add an integrator to a form on the interior faces for a DG kernel, and on the subdomains the
  /// kernel is restricted to otherwise
  void addIntegrator(mfem::ParLinearForm & form, mfem::LinearFormIntegrator * integ) override;
  void addIntegrator(mfem::ParBilinearForm & form, mfem::BilinearFormIntegrator * integ) override;
  void addIntegrator(mfem::ParMixedBilinearForm & form,
                     mfem::BilinearFormIntegrator * integ) override;
  void addIntegrator(mfem::ParNonlinearForm & form, mfem::NonlinearFormIntegrator * integ) override;
  ///@}

  const MooseObject & getMooseObject() const override { return *this; }

protected:
  /// Name of (the test variable associated with) the weak form that the kernel is applied to.
  const VariableName & _test_var_name;
};

#endif
