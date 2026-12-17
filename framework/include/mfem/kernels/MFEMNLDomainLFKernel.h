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
#include "MFEMKernel.h"

/**
 * \f[
 * -(f(u), v)
 * \f]
 */
class MFEMNLDomainLFKernel : public MFEMKernel
{
public:
  static InputParameters validParams();

  MFEMNLDomainLFKernel(const InputParameters & parameters);

  virtual mfem::NonlinearFormIntegrator * createNLIntegrator() override;

protected:
  mfem::Coefficient & _f_coef;
  mfem::Coefficient & _df_du_coef;
};

#endif
