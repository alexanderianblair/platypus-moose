//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMNLConvectiveHeatFluxBC.h"
#include "MFEMProblem.h"
#include "JacobianIntegrator.h"

registerMooseObject("MooseApp", MFEMNLConvectiveHeatFluxBC);

namespace
{
/// Default rule of mfem::BoundaryLFIntegrator, of order p + 1 on a boundary element of order p
const mfem::IntegrationRule &
boundaryLFRule(const mfem::FiniteElement & fe)
{
  return mfem::IntRules.Get(fe.GetGeomType(), fe.GetOrder() + 1);
}
}

InputParameters
MFEMNLConvectiveHeatFluxBC::validParams()
{
  InputParameters params = MFEMIntegratedBC::validParams();
  params.addClassDescription(
      "Convective heat transfer boundary condition with temperature and heat "
      "transfer coefficent given by material properties to add to MFEM problems.");
  params.addParam<MFEMScalarCoefficientName>(
      "T_infinity", "0.", "Name of a coefficient specifying the far-field temperature");
  params.addParam<MFEMScalarCoefficientName>(
      "heat_transfer_coefficient",
      "1.",
      "Name of the coefficient specifying the heat transfer coefficient");
  params.addParam<MFEMScalarCoefficientName>(
      "d_heat_transfer_dT_coefficient",
      "0.",
      "Name of the coefficient specifying the derivative of the heat transfer coefficient with "
      "respect to temperature");
  params.addParam<MFEMScalarCoefficientName>(
      "d_T_infinity_dT_coefficient",
      "0.",
      "Name of the coefficient specifying the derivative of the far-field temperature with "
      "respect to temperature");
  return params;
}

MFEMNLConvectiveHeatFluxBC::MFEMNLConvectiveHeatFluxBC(const InputParameters & parameters)
  : MFEMIntegratedBC(parameters),
    _heat_transfer_coef(getScalarCoefficient("heat_transfer_coefficient")),
    _d_heat_transfer_dT_coef(getScalarCoefficient("d_heat_transfer_dT_coefficient")),
    _T_inf_coef(getScalarCoefficient("T_infinity")),
    _d_T_inf_dT_coef(getScalarCoefficient("d_T_infinity_dT_coefficient")),
    _T_coef(getScalarCoefficientByName((getTrialVariableName()))),
    _heat_transfer_T_inf_coef(_heat_transfer_coef, _T_inf_coef),
    _d_heat_transfer_dT_T_coef(_d_heat_transfer_dT_coef, _T_coef),
    _d_heat_transfer_dT_T_inf_coef(_d_heat_transfer_dT_coef, _T_inf_coef),
    _heat_transfer_d_T_inf_dT_coef(_heat_transfer_coef, _d_T_inf_dT_coef),
    _d_source_dT_coef(_d_heat_transfer_dT_T_inf_coef, _heat_transfer_d_T_inf_dT_coef, -1.0, -1.0),
    _d_lhs_dT_coef(_heat_transfer_coef, _d_heat_transfer_dT_T_coef)
{
}

mfem::LinearFormIntegrator *
MFEMNLConvectiveHeatFluxBC::createNLLFIntegrator()
{
  return new mfem::BoundaryLFIntegrator(_heat_transfer_T_inf_coef);
}

mfem::BilinearFormIntegrator *
MFEMNLConvectiveHeatFluxBC::createNLBFIntegrator()
{
  return new mfem::BoundaryMassIntegrator(_heat_transfer_coef);
}

mfem::BilinearFormIntegrator *
MFEMNLConvectiveHeatFluxBC::createNLJacobianIntegrator(const std::string & jacobian_var_name)
{
  // With the derivatives left at their defaults of zero, only the term of createNLBFIntegrator()
  // remains, which the equation system then adds itself
  if (jacobian_var_name != getTrialVariableName() ||
      !(isParamSetByUser("d_heat_transfer_dT_coefficient") ||
        isParamSetByUser("d_T_infinity_dT_coefficient")))
    return nullptr;

  // Each derivative is evaluated with the rule of the term it is the derivative of
  auto * const sum = new mfem::SumIntegrator;
  sum->AddIntegrator(new mfem::BoundaryMassIntegrator(_d_lhs_dT_coef));
  sum->AddIntegrator(new Moose::MFEM::JacobianIntegrator<mfem::BoundaryMassIntegrator>(
      boundaryLFRule, _d_source_dT_coef));
  return sum;
}

#endif
