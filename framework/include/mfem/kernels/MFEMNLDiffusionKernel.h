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
 * (k(u) \vec \nabla u, \vec \nabla v)
 * \f]
 */
class MFEMNLDiffusionKernel : public MFEMNLCoupledCoefficientKernel
{
public:
  static InputParameters validParams();

  MFEMNLDiffusionKernel(const InputParameters & parameters);

  virtual mfem::BilinearFormIntegrator * createBFIntegrator() override;
  virtual mfem::BilinearFormIntegrator * createJacobianIntegrator() override;
  virtual mfem::BilinearFormIntegrator *
  createOffDiagJacobianIntegrator(const std::string & jvar_name) override;

protected:
  mfem::Coefficient & _k_coef;
  /// grad u
  mfem::GradientGridFunctionCoefficient _grad_trial_coef;
  /// Derivative (dk/du) grad u of the flux with respect to u
  mfem::ScalarVectorProductCoefficient _dk_du_grad_trial_coef;
  /// Derivatives (dk/dc_i) grad u of the flux with respect to each coupled variable c_i
  std::map<std::string, mfem::ScalarVectorProductCoefficient> _dk_dcoupled_grad_trial_coefs;
};

#endif
