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

/**
 * Class to construct an MFEM integrator to apply to the equation system.
 */
class MFEMKernel : public MFEMObject, public MFEMBlockRestrictable
{
public:
  static InputParameters validParams();

  MFEMKernel(const InputParameters & parameters);

  virtual ~MFEMKernel() = default;

  /// Create MFEM integrator to apply to the RHS of the weak form. Ownership managed by the caller.
  virtual mfem::LinearFormIntegrator * createLFIntegrator() { return nullptr; }

  /// Create MFEM integrator to apply to the LHS of the weak form. Ownership managed by the caller.
  virtual mfem::BilinearFormIntegrator * createBFIntegrator() { return nullptr; }
  virtual mfem::NonlinearFormIntegrator * createNLIntegrator() { return nullptr; }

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

  /// Get name of the test variable labelling the weak form this kernel is added to
  const VariableName & getTestVariableName() const { return _test_var_name; }

  /// Get name of the trial variable (gridfunction) the kernel acts on.
  /// Defaults to the name of the test variable labelling the weak form.
  virtual const VariableName & getTrialVariableName() const { return _test_var_name; }

  /// Method to disambiguate whether we have a regular kernel or a DG Kernel.
  /// DG Kernels are added to (Bi)linear forms with a different method, so
  /// we first perform this check to see what we are dealing with.
  virtual bool isDGKernel() const { return false; }

protected:
  /// Name of (the test variable associated with) the weak form that the kernel is applied to.
  const VariableName & _test_var_name;
};

#endif
