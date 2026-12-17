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

class MFEMIntegratedBC : public MFEMBoundaryCondition
{
public:
  static InputParameters validParams();

  MFEMIntegratedBC(const InputParameters & parameters);
  virtual ~MFEMIntegratedBC() = default;

  /// Create MFEM integrator to apply to the RHS of the weak form. Ownership managed by the caller.
  virtual mfem::LinearFormIntegrator * createLFIntegrator() { return nullptr; };

  /// Create MFEM non-linear integrator to apply to the LHS of the weak form. Ownership managed by the caller.
  virtual mfem::NonlinearFormIntegrator * createNLIntegrator() { return nullptr; };

  /// Create MFEM integrator to apply to the LHS of the weak form. Ownership managed by the caller.
  virtual mfem::BilinearFormIntegrator * createBFIntegrator() { return nullptr; };

  /// Create MFEM integrator to apply to the RHS of the weak form whose coefficients depend on the
  /// solution. Unlike that of createLFIntegrator(), it is re-assembled at each nonlinear iterate.
  /// Ownership managed by the caller.
  virtual mfem::LinearFormIntegrator * createNLLFIntegrator() { return nullptr; }

  /// Create MFEM integrator to apply to the LHS of the weak form that is linear in the trial variable
  /// but whose coefficients depend on the solution. Unlike that of createBFIntegrator(), it is
  /// re-assembled at each nonlinear iterate. Ownership managed by the caller.
  virtual mfem::BilinearFormIntegrator * createNLBFIntegrator() { return nullptr; }

  /// Create MFEM integrator for the derivative, with respect to the trial variable jacobian_var_name
  /// of the equation system, of the LHS minus the RHS of the terms this object adds to the weak form.
  /// This must exclude the derivatives the equation system obtains itself: the gradient of
  /// createNLIntegrator(), and createNLBFIntegrator() with its coefficients held fixed. Returns
  /// nullptr if there are no other dependencies on jacobian_var_name. Ownership managed by the caller.
  virtual mfem::BilinearFormIntegrator *
  createNLJacobianIntegrator(const std::string & /*jacobian_var_name*/)
  {
    return nullptr;
  }

  /// Get name of the trial variable (gridfunction) the bc acts on.
  /// Defaults to the name of the test variable labelling the weak form.
  virtual const std::string & getTrialVariableName() const { return _test_var_name; }

  /// Method to disambiguate whether we have a regular BC or a DG BC.
  /// DG BCs are added to (Bi)linear forms with a different method, so
  /// we first perform this check to see what we are dealing with.
  virtual bool isDGBC() const { return false; }
};

#endif
