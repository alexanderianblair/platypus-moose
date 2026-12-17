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

namespace Moose::MFEM
{
/**
 * \f[
 * -(f(u), v)
 * \f]
 */
class NLDomainLFIntegrator : public mfem::NonlinearFormIntegrator
{
public:
  NLDomainLFIntegrator(mfem::Coefficient & f,
                       mfem::Coefficient & df_du,
                       const mfem::IntegrationRule * ir = nullptr);

  virtual void AssembleElementVector(const mfem::FiniteElement & el,
                                     mfem::ElementTransformation & Tr,
                                     const mfem::Vector & elfun,
                                     mfem::Vector & elvect) override;
  virtual void AssembleElementGrad(const mfem::FiniteElement & el,
                                   mfem::ElementTransformation & Tr,
                                   const mfem::Vector & elfun,
                                   mfem::DenseMatrix & elmat) override;

protected:
  /// The rule used by both the residual and the Jacobian. The default rules of the two integrators
  /// below differ on some elements, such as second-order quadrilaterals, on which the Jacobian would
  /// not be the derivative of the residual.
  virtual const mfem::IntegrationRule *
  GetDefaultIntegrationRule(const mfem::FiniteElement & trial_fe,
                            const mfem::FiniteElement & test_fe,
                            const mfem::ElementTransformation & trans) const override;

  mfem::ProductCoefficient _neg_f;
  mfem::ProductCoefficient _neg_df_du;
  /// Residual contribution, -(f(u), v)
  mfem::DomainLFIntegrator _source_integ;
  /// Jacobian contribution, -(df/du du, v)
  mfem::MassIntegrator _mass_integ;
};
}

#endif
