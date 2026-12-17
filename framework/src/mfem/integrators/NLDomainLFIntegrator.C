//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "NLDomainLFIntegrator.h"

namespace Moose::MFEM
{
NLDomainLFIntegrator::NLDomainLFIntegrator(mfem::Coefficient & f,
                                           mfem::Coefficient & df_du,
                                           const mfem::IntegrationRule * ir)
  : mfem::NonlinearFormIntegrator(ir),
    _neg_f(-1.0, f),
    _neg_df_du(-1.0, df_du),
    _source_integ(_neg_f),
    _mass_integ(_neg_df_du)
{
}

void
NLDomainLFIntegrator::AssembleElementVector(const mfem::FiniteElement & el,
                                            mfem::ElementTransformation & Tr,
                                            const mfem::Vector & /*elfun*/,
                                            mfem::Vector & elvect)
{
  _source_integ.SetIntRule(GetIntegrationRule(el, Tr));
  _source_integ.AssembleRHSElementVect(el, Tr, elvect);
}

void
NLDomainLFIntegrator::AssembleElementGrad(const mfem::FiniteElement & el,
                                          mfem::ElementTransformation & Tr,
                                          const mfem::Vector & /*elfun*/,
                                          mfem::DenseMatrix & elmat)
{
  _mass_integ.SetIntRule(GetIntegrationRule(el, Tr));
  _mass_integ.AssembleElementMatrix(el, Tr, elmat);
}

const mfem::IntegrationRule *
NLDomainLFIntegrator::GetDefaultIntegrationRule(const mfem::FiniteElement & trial_fe,
                                                const mfem::FiniteElement & test_fe,
                                                const mfem::ElementTransformation & trans) const
{
  return &mfem::MassIntegrator::GetRule(trial_fe, test_fe, trans);
}
}

#endif
