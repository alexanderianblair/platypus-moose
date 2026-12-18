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

#include "libmesh/ignore_warnings.h"
#include <mfem.hpp>
#include "libmesh/restore_warnings.h"

class MooseObject;

/**
 * Interface of the objects that add terms to the weak form of a test variable: kernels and
 * integrated boundary conditions. Each creates the integrators of its terms, and adds them to forms
 * on the parts of the mesh it acts on.
 */
class MFEMWeakFormTerm
{
public:
  virtual ~MFEMWeakFormTerm() = default;

  /// Create MFEM integrator to apply to the RHS of the weak form. Ownership managed by the caller.
  virtual mfem::LinearFormIntegrator * createLFIntegrator() { return nullptr; }

  /// Create MFEM integrator to apply to the LHS of the weak form. Ownership managed by the caller.
  virtual mfem::BilinearFormIntegrator * createBFIntegrator() { return nullptr; }

  /// Create MFEM non-linear integrator to apply to the LHS of the weak form. Ownership managed by
  /// the caller.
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
  /// This must exclude the gradient of createNLIntegrator(), which the equation system obtains
  /// itself. For the trial variable of createNLBFIntegrator(), the integrator must include that term
  /// with its coefficients held fixed, so that both can be assembled in one pass; if it is nullptr,
  /// the equation system uses createNLBFIntegrator() alone. Returns nullptr if there are no other
  /// dependencies on jacobian_var_name. Ownership managed by the caller.
  virtual mfem::BilinearFormIntegrator *
  createNLJacobianIntegrator(const std::string & /*jacobian_var_name*/)
  {
    return nullptr;
  }

  /// Get name of the test variable labelling the weak form the terms are added to
  virtual const std::string & getTestVariableName() const = 0;

  /// Get name of the trial variable (gridfunction) the terms act on
  virtual const std::string & getTrialVariableName() const = 0;

  ///@{
  /// Add an integrator created by this object to a form, on the parts of the mesh this object acts
  /// on. The form takes ownership of the integrator.
  virtual void addIntegrator(mfem::ParLinearForm & form, mfem::LinearFormIntegrator * integ) = 0;
  virtual void addIntegrator(mfem::ParBilinearForm & form,
                             mfem::BilinearFormIntegrator * integ) = 0;
  virtual void addIntegrator(mfem::ParMixedBilinearForm & form,
                             mfem::BilinearFormIntegrator * integ) = 0;
  virtual void addIntegrator(mfem::ParNonlinearForm & form,
                             mfem::NonlinearFormIntegrator * integ) = 0;
  ///@}

  /// Get the MOOSE object adding the terms
  virtual const MooseObject & getMooseObject() const = 0;
};

#endif
