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
 * (k |\vec \nabla \times \vec u|^2, v)
 * \f]
 * Joule heating source evaluated from the curl of a coupled \f$H(\mathrm{curl})\f$ variable
 * \f$\vec u\f$, with \f$k\f$ dependent on \f$|\vec \nabla \times \vec u|\f$ and on scalar
 * variables.
 */
class MFEMNLJouleHeatingKernel : public MFEMNLCoupledCoefficientKernel
{
public:
  static InputParameters validParams();

  MFEMNLJouleHeatingKernel(const InputParameters & parameters);

  virtual mfem::LinearFormIntegrator * createLFIntegrator() override;
  virtual mfem::BilinearFormIntegrator * createJacobianIntegrator() override;
  virtual mfem::BilinearFormIntegrator *
  createOffDiagJacobianIntegrator(const std::string & jvar_name) override;

protected:
  /// Name of the H(curl) variable u whose curl is the current density
  const VariableName & _curl_var_name;
  mfem::Coefficient & _k_coef;
  mfem::Coefficient & _curlu_dk_dcurlu_coef;
  mfem::VectorCoefficient & _curlu_vec_coef;
  /// |curl u|^2
  mfem::InnerProductCoefficient _curlu_sq_coef;
  /// Heating rate k |curl u|^2
  mfem::ProductCoefficient _heating_coef;
  /// 2 k + |curl u| dk/d|curl u|
  mfem::SumCoefficient _dheating_dcurlu_scale_coef;
  /// Derivative of the heating rate with respect to curl u, (2 k + |curl u| dk/d|curl u|) curl u
  mfem::ScalarVectorProductCoefficient _dheating_dcurlu_coef;
  /// Derivatives (dk/dc_i) |curl u|^2 of the heating rate with respect to each coupled variable c_i
  std::map<std::string, mfem::ProductCoefficient> _dheating_dcoupled_coefs;

private:
  /// Create the integrator of the derivative of the residual with respect to the variable var_name,
  /// or nullptr if none is supplied. Ownership managed by the caller.
  mfem::BilinearFormIntegrator * createDerivativeIntegrator(const std::string & var_name);
};

#endif
