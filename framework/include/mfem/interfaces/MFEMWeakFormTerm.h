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

  /// Whether the coefficients of the integrators of createLFIntegrator() and createBFIntegrator()
  /// depend on variables solved for in the equation system. If so, they are re-assembled at each
  /// nonlinear iterate instead of once per solve, and their Jacobian is given by
  /// createJacobianIntegrator() and createOffDiagJacobianIntegrator().
  virtual bool hasSolutionDependentCoefficients() const { return false; }

  ///@{
  /// Create MFEM integrator of the Jacobian of the terms this object adds to the weak form, other
  /// than the gradient of createNLIntegrator(), which the equation system obtains itself: with
  /// respect to the test variable for createJacobianIntegrator(), and to another trial variable
  /// jvar_name of the equation system for createOffDiagJacobianIntegrator(). Only called if
  /// hasSolutionDependentCoefficients() is true. The Jacobian is the derivative of the residual, the
  /// LHS minus the RHS, so the derivative of a source on the RHS has the opposite sign to its
  /// integrator. With respect to the trial variable of createBFIntegrator(), the Jacobian includes
  /// that term with its coefficients held fixed. Returns nullptr if no derivatives of the
  /// coefficients with respect to the variable are supplied, in which case the equation system uses
  /// createBFIntegrator() alone if it acts on the variable. Ownership managed by the caller.
  virtual mfem::BilinearFormIntegrator * createJacobianIntegrator() { return nullptr; }
  virtual mfem::BilinearFormIntegrator *
  createOffDiagJacobianIntegrator(const std::string & /*jvar_name*/)
  {
    return nullptr;
  }
  ///@}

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
