//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMIntegratedBC.h"

InputParameters
MFEMIntegratedBC::validParams()
{
  InputParameters params = MFEMBoundaryCondition::validParams();
  return params;
}

MFEMIntegratedBC::MFEMIntegratedBC(const InputParameters & parameters)
  : MFEMBoundaryCondition(parameters)
{
}

namespace
{
template <class FormType, class IntegratorType>
void
addBCIntegrator(MFEMIntegratedBC & bc, FormType & form, IntegratorType * integ)
{
  if (bc.isDGBC())
    bc.isBoundaryRestricted() ? form.AddBdrFaceIntegrator(integ, bc.getBoundaryMarkers())
                              : form.AddBdrFaceIntegrator(integ);
  else
    bc.isBoundaryRestricted() ? form.AddBoundaryIntegrator(integ, bc.getBoundaryMarkers())
                              : form.AddBoundaryIntegrator(integ);
}
}

void
MFEMIntegratedBC::addIntegrator(mfem::ParLinearForm & form, mfem::LinearFormIntegrator * integ)
{
  addBCIntegrator(*this, form, integ);
}

void
MFEMIntegratedBC::addIntegrator(mfem::ParBilinearForm & form, mfem::BilinearFormIntegrator * integ)
{
  addBCIntegrator(*this, form, integ);
}

void
MFEMIntegratedBC::addIntegrator(mfem::ParMixedBilinearForm & form,
                                mfem::BilinearFormIntegrator * integ)
{
  addBCIntegrator(*this, form, integ);
}

void
MFEMIntegratedBC::addIntegrator(mfem::ParNonlinearForm & form,
                                mfem::NonlinearFormIntegrator * integ)
{
  addBCIntegrator(*this, form, integ);
}

#endif
