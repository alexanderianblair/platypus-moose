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
#include "MFEMNLCoupledCoefficientKernel.h"

/**
 * \f[
 * (k(|\vec \nabla \times \vec u|) \vec \nabla \times \vec u, \vec \nabla \times \vec v)
 * \f]
 */
class MFEMNLCurlCurlKernel : public MFEMNLCoupledCoefficientKernel
{
public:
  static InputParameters validParams();

  MFEMNLCurlCurlKernel(const InputParameters & parameters);

  virtual mfem::BilinearFormIntegrator * createBFIntegrator() override;
  virtual mfem::BilinearFormIntegrator * createJacobianIntegrator() override;
  virtual mfem::BilinearFormIntegrator *
  createOffDiagJacobianIntegrator(const std::string & jvar_name) override;

protected:
  mfem::Coefficient & _k_coef;
  mfem::VectorCoefficient & _curlu_vec_coef;
  /// Unit vector in the direction of curl u
  mfem::NormalizedVectorCoefficient _curlu_hat_coef;
  /// Outer product of the unit vector in the direction of curl u with itself
  mfem::OuterProductCoefficient _curlu_hat_outer_coef;
  /// |curl u| dk/d|curl u| times the outer product of the unit vector in the direction of curl u
  /// with itself: the derivative of k curl u with respect to curl u, less k
  mfem::ScalarMatrixProductCoefficient _dk_dcurlu_curlu_coef;
  mfem::IdentityMatrixCoefficient _identity_coef;
  /// k I
  mfem::ScalarMatrixProductCoefficient _k_identity_coef;
  /// Derivative of the flux k curl u with respect to curl u
  mfem::MatrixSumCoefficient _dflux_dcurlu_coef;
  /// Derivatives (dk/dc_i) curl u of the flux with respect to each coupled variable c_i
  std::map<std::string, mfem::ScalarVectorProductCoefficient> _dk_dcoupled_curlu_coefs;
};

#endif
