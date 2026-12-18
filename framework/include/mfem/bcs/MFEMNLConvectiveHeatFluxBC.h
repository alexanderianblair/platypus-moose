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

#include "MFEMIntegratedBC.h"

/**
 * \f[
 * (h(T) (T-T_\infty), T')
 * \f]
 */
class MFEMNLConvectiveHeatFluxBC : public MFEMIntegratedBC
{
public:
  static InputParameters validParams();

  /// Construct the nonlinear convective heat flux boundary condition.
  MFEMNLConvectiveHeatFluxBC(const InputParameters & parameters);

  /// Create the integrator of the source (h(T) T_inf(T), T') on the RHS. Ownership managed by the
  /// caller.
  virtual mfem::LinearFormIntegrator * createLFIntegrator() override;
  /// Create the integrator of the term (h(T) T, T') on the LHS. Ownership managed by the caller.
  virtual mfem::BilinearFormIntegrator * createBFIntegrator() override;
  bool hasSolutionDependentCoefficients() const override { return true; }
  /// Create the integrator of the derivative of the LHS minus the RHS with respect to T, if the
  /// derivative of h or T_inf is given. Ownership managed by the caller.
  virtual mfem::BilinearFormIntegrator * createJacobianIntegrator() override;

protected:
  /// Heat transfer coefficient h(T).
  mfem::Coefficient & _heat_transfer_coef;
  /// Derivative dh/dT of the heat transfer coefficient.
  mfem::Coefficient & _d_heat_transfer_dT_coef;
  /// Far-field temperature T_inf(T).
  mfem::Coefficient & _T_inf_coef;
  /// Derivative dT_inf/dT of the far-field temperature coefficient.
  mfem::Coefficient & _d_T_inf_dT_coef;
  /// Trial variable temperature T.
  mfem::Coefficient & _T_coef;
  /// h(T) T_inf(T)
  mfem::ProductCoefficient _heat_transfer_T_inf_coef;
  /// (dh/dT) T
  mfem::ProductCoefficient _d_heat_transfer_dT_T_coef;
  /// (dh/dT) T_inf
  mfem::ProductCoefficient _d_heat_transfer_dT_T_inf_coef;
  /// h dT_inf/dT
  mfem::ProductCoefficient _heat_transfer_d_T_inf_dT_coef;
  /// The derivative of the source -(h(T) T_inf(T))' = -(dh/dT) T_inf - h dT_inf/dT
  mfem::SumCoefficient _d_source_dT_coef;
  /// The derivative of the LHS (h(T) T)' = h + (dh/dT) T
  mfem::SumCoefficient _d_lhs_dT_coef;
};

#endif
