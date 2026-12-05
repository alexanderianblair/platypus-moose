//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "AddMFEMComplexKernelComponentAction.h"

registerMooseAction("MooseApp",
                    AddMFEMComplexKernelComponentAction,
                    "add_mfem_complex_kernel_components");
registerMooseAction("MooseApp",
                    AddMFEMComplexKernelComponentAction,
                    "add_mfem_complex_scalar_kernel_components");

InputParameters
AddMFEMComplexKernelComponentAction::validParams()
{
  InputParameters params = MooseObjectAction::validParams();
  params.addClassDescription(
      "Add an MFEMKernel or MFEMScalarKernel to serve as the real or imaginary component of an "
      "MFEMComplexKernel or MFEMComplexScalarKernel.");
  return params;
}

AddMFEMComplexKernelComponentAction::AddMFEMComplexKernelComponentAction(
    const InputParameters & parameters)
  : MooseObjectAction(parameters)
{
  // Block restriction is taken from the parent MFEMComplexKernel.
  if (_moose_object_pars.have_parameter<std::vector<SubdomainName>>("block"))
    _moose_object_pars.suppressParameter<std::vector<SubdomainName>>("block");
}

void
AddMFEMComplexKernelComponentAction::act()
{
  std::vector<std::string> elements;
  MooseUtils::tokenize<std::string>(_pars.blockFullpath(), elements);

  const bool scalar_kernel = _current_task == "add_mfem_complex_scalar_kernel_components";
  if (_problem->feBackend() != Moose::FEBackend::MFEM)
  {
    // Scalar kernels have sub-blocks only as the components of MFEM complex scalar kernels
    if (scalar_kernel)
      mooseError("Scalar kernel sub-blocks, such as '",
                 _pars.blockFullpath(),
                 "', are only supported in MFEM problems.");
    return;
  }
  auto & problem = cast_ref<MFEMProblem &>(*_problem);
  const auto & parent_name = elements[elements.size() - 2];
  if (_name == "RealComponent")
    scalar_kernel ? problem.addRealComponentToScalarKernel(_type, parent_name, _moose_object_pars)
                  : problem.addRealComponentToKernel(_type, parent_name, _moose_object_pars);
  else if (_name == "ImagComponent")
    scalar_kernel ? problem.addImagComponentToScalarKernel(_type, parent_name, _moose_object_pars)
                  : problem.addImagComponentToKernel(_type, parent_name, _moose_object_pars);
  else
    mooseError("Sub-block '",
               _pars.blockFullpath(),
               "' is not a component of a complex kernel, which must be named RealComponent or "
               "ImagComponent.");
}

#endif
