//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMNLDomainLFKernel.h"
#include "MFEMProblem.h"
#include "NLDomainLFIntegrator.h"

registerMooseObject("MooseApp", MFEMNLDomainLFKernel);

InputParameters
MFEMNLDomainLFKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addClassDescription("Adds the domain integrator to an MFEM problem for the nonlinear form "
                             "$-(f(u), v)_\\Omega$ "
                             "arising from the weak form of the nonlinear forcing term $f(u)$ on "
                             "the right hand side of an equation.");
  params.addRequiredParam<MFEMScalarCoefficientName>(
      "f_coefficient", "Name of the coefficient for the nonlinear forcing term f(u).");
  params.addRequiredParam<MFEMScalarCoefficientName>(
      "df_du_coefficient",
      "Name of the coefficient for the derivative of the forcing term f(u) with respect to the "
      "trial variable u.");
  return params;
}

MFEMNLDomainLFKernel::MFEMNLDomainLFKernel(const InputParameters & parameters)
  : MFEMKernel(parameters),
    _f_coef(getScalarCoefficient("f_coefficient")),
    _df_du_coef(getScalarCoefficient("df_du_coefficient"))
{
}

mfem::NonlinearFormIntegrator *
MFEMNLDomainLFKernel::createNLIntegrator()
{
  return new Moose::MFEM::NLDomainLFIntegrator(_f_coef, _df_du_coef);
}

#endif
