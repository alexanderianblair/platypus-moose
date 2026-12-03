//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMComplexElementAverageValue.h"
#include "MFEMProblem.h"

registerMooseObject("MooseApp", MFEMComplexElementAverageValue);

InputParameters
MFEMComplexElementAverageValue::validParams()
{
  InputParameters params = MFEMPostprocessor::validParams();
  params += MFEMBlockRestrictable::validParams();
  MFEMExecutedObject::addRequiredDependencyParam<VariableName>(
      params, "variable", "Name of the complex scalar variable to average.");
  MooseEnum part("real imag", "real");
  params.addParam<MooseEnum>("part", part, "Which part of the variable to average.");
  params.addParam<bool>(
      "integral", false, "Whether to return the integral of the variable rather than its average.");
  params.addClassDescription("Computes the volumetric average, or the integral, of the real or "
                             "imaginary part of a complex scalar MFEM variable.");
  return params;
}

MFEMComplexElementAverageValue::MFEMComplexElementAverageValue(const InputParameters & parameters)
  : MFEMPostprocessor(parameters),
    MFEMBlockRestrictable(parameters,
                          getMFEMProblem().getMFEMVariableMesh(getParam<VariableName>("variable"))),
    _var(*getMFEMProblem().getComplexGridFunction(getParam<VariableName>("variable"))),
    _imag(getParam<MooseEnum>("part") == "imag"),
    _integral(getParam<bool>("integral")),
    _one(1.0),
    _lf(_var.ParFESpace())
{
  if (isSubdomainRestricted())
    _lf.AddDomainIntegrator(new mfem::DomainLFIntegrator(_one), getSubdomainMarkers());
  else
    _lf.AddDomainIntegrator(new mfem::DomainLFIntegrator(_one));
}

void
MFEMComplexElementAverageValue::execute()
{
  _lf.Assemble();

  const mfem::real_t integral = _lf(_imag ? _var.imag() : _var.real());
  if (_integral)
  {
    _value = integral;
    return;
  }

  // Compute the volume of the domain (or restricted subdomains) by integrating
  // the constant 1 projected onto the variable's FE space.
  mfem::ParGridFunction ones(_var.ParFESpace());
  ones.ProjectCoefficient(_one);
  const mfem::real_t volume = _lf(ones);

  _value = integral / volume;
}

PostprocessorValue
MFEMComplexElementAverageValue::getValue() const
{
  return _value;
}

#endif
