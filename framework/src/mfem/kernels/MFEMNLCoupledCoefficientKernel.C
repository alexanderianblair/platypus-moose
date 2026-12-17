//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMNLCoupledCoefficientKernel.h"
#include "MFEMProblem.h"
#include "libMeshReducedNamespace.h"

InputParameters
MFEMNLCoupledCoefficientKernel::validParams()
{
  InputParameters params = MFEMKernel::validParams();
  params.addParam<std::vector<VariableName>>(
      "coupled_variables",
      {},
      "Scalar variables $c_i$ that the coefficient $k$ depends on. Only those solved for in the "
      "same equation system need to be listed, to include their contributions to the Jacobian.");
  params.addParam<std::vector<MFEMScalarCoefficientName>>(
      "dk_dcoupled_coefficients",
      {},
      "Names of the coefficients representing $\\partial k/\\partial c_i$ for each of the "
      "'coupled_variables'.");
  return params;
}

MFEMNLCoupledCoefficientKernel::MFEMNLCoupledCoefficientKernel(const InputParameters & parameters)
  : MFEMKernel(parameters)
{
  const auto & coupled_var_names = getParam<std::vector<VariableName>>("coupled_variables");
  const auto & derivative_names =
      getParam<std::vector<MFEMScalarCoefficientName>>("dk_dcoupled_coefficients");
  if (derivative_names.size() != coupled_var_names.size())
    paramError("dk_dcoupled_coefficients",
               "Must provide one coefficient for each of the 'coupled_variables'.");

  for (const auto i : index_range(coupled_var_names))
  {
    if (getMFEMProblem().getGridFunction(coupled_var_names[i])->VectorDim() != 1)
      paramError("coupled_variables",
                 "Coupled variable '",
                 coupled_var_names[i],
                 "' must be scalar-valued.");
    if (!_dk_dcoupled_coefs
             .emplace(coupled_var_names[i], &getScalarCoefficientByName(derivative_names[i]))
             .second)
      paramError("coupled_variables",
                 "Coupled variable '",
                 coupled_var_names[i],
                 "' is listed more than once.");
  }
}

#endif
