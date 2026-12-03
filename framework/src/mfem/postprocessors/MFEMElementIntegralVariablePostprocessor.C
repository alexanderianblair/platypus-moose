//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMElementIntegralVariablePostprocessor.h"
#include "MFEMProblem.h"

registerMooseObject("MooseApp", MFEMElementIntegralVariablePostprocessor);

InputParameters
MFEMElementIntegralVariablePostprocessor::validParams()
{
  InputParameters params = MFEMPostprocessor::validParams();
  params += MFEMBlockRestrictable::validParams();
  MFEMExecutedObject::addRequiredDependencyParam<VariableName>(
      params, "variable", "Name of the scalar variable.");
  params.addClassDescription("Computes the volumetric integral of a scalar MFEM variable.");
  return params;
}

MFEMElementIntegralVariablePostprocessor::MFEMElementIntegralVariablePostprocessor(
    const InputParameters & parameters)
  : MFEMElementIntegralVariablePostprocessor(
        parameters,
        *cast_ref<MFEMProblem &>(*parameters.getCheckedPointerParam<SubProblem *>("_subproblem"))
             .getGridFunction(parameters.get<VariableName>("variable")))
{
}

MFEMElementIntegralVariablePostprocessor::MFEMElementIntegralVariablePostprocessor(
    const InputParameters & parameters, mfem::ParGridFunction & var)
  : MFEMPostprocessor(parameters),
    MFEMBlockRestrictable(parameters,
                          getMFEMProblem().getMFEMVariableMesh(getParam<VariableName>("variable"))),
    _var(var),
    _one(1.0),
    _lf(_var.ParFESpace())
{
  // The linear form integrates a scalar shape function against each scalar dof
  if (_var.VectorDim() != 1)
    paramError("variable", "The variable must be scalar.");
  if (isSubdomainRestricted())
    _lf.AddDomainIntegrator(new mfem::DomainLFIntegrator(_one), getSubdomainMarkers());
  else
    _lf.AddDomainIntegrator(new mfem::DomainLFIntegrator(_one));
}

void
MFEMElementIntegralVariablePostprocessor::execute()
{
  _lf.Assemble();
  _integral = _lf(_var);
}

PostprocessorValue
MFEMElementIntegralVariablePostprocessor::getValue() const
{
  return _integral;
}

mfem::real_t
MFEMElementIntegralVariablePostprocessor::volume()
{
  // Integrate the constant 1 projected onto the variable's FE space, with the linear form that
  // execute() assembled
  mfem::ParGridFunction ones(_var.ParFESpace());
  ones.ProjectCoefficient(_one);
  return _lf(ones);
}

#endif
