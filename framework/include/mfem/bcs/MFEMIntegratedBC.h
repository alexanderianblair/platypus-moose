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

#include "MFEMBoundaryCondition.h"
#include "MFEMWeakFormTerm.h"

class MFEMIntegratedBC : public MFEMBoundaryCondition, public MFEMWeakFormTerm
{
public:
  static InputParameters validParams();

  MFEMIntegratedBC(const InputParameters & parameters);
  virtual ~MFEMIntegratedBC() = default;

  /// Get name of the test variable labelling the weak form this bc is added to
  const VariableName & getTestVariableName() const override { return _test_var_name; }

  /// Get name of the trial variable (gridfunction) the bc acts on.
  /// Defaults to the name of the test variable labelling the weak form.
  virtual const std::string & getTrialVariableName() const override { return _test_var_name; }

  /// Method to disambiguate whether we have a regular BC or a DG BC.
  /// DG BCs are added to (Bi)linear forms with a different method, so
  /// we first perform this check to see what we are dealing with.
  virtual bool isDGBC() const { return false; }

  ///@{
  /// Add an integrator to a form on the boundary faces for a DG BC, and on the boundary elements
  /// otherwise, of the boundaries the BC is restricted to
  void addIntegrator(mfem::ParLinearForm & form, mfem::LinearFormIntegrator * integ) override;
  void addIntegrator(mfem::ParBilinearForm & form, mfem::BilinearFormIntegrator * integ) override;
  void addIntegrator(mfem::ParMixedBilinearForm & form,
                     mfem::BilinearFormIntegrator * integ) override;
  void addIntegrator(mfem::ParNonlinearForm & form, mfem::NonlinearFormIntegrator * integ) override;
  ///@}

  const MooseObject & getMooseObject() const override { return *this; }
};

#endif
