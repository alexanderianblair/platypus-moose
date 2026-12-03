//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMAuxProjection.h"
#include "MooseObject.h"
#include "MooseEnum.h"

#include <memory>
#include <type_traits>

namespace Moose::MFEM
{
InputParameters
AuxProjection::validParams()
{
  InputParameters params = emptyInputParameters();
  MooseEnum projection("interpolation l2", "interpolation");
  params.addParam<MooseEnum>(
      "projection",
      projection,
      "How to project onto the auxvariable: 'interpolation' sets its degrees of freedom from "
      "values of the result, while 'l2', for an auxvariable in an L2 (not L2Int) space, solves the "
      "mass system of each element, preserving the integral of the result over every element to "
      "the accuracy of the quadrature rule.");
  params.addParam<unsigned int>(
      "quadrature_order",
      "Order of the quadrature rule of the 'l2' projection, raised where needed to integrate the "
      "element mass matrix exactly. By default, the sum of the orders of the space of the "
      "auxvariable, of the Jacobian determinant of the element transformation and of each factor "
      "of the result: that of the space of a variable, or of a variable differentiated, zero for "
      "a constant, and two for any other coefficient.");
  return params;
}

AuxProjection::AuxProjection(const MooseObject & object,
                             const mfem::ParFiniteElementSpace & fespace,
                             const std::vector<int> & factor_orders)
  : _object(object),
    _l2(object.getParam<MooseEnum>("projection") == "l2"),
    _quadrature_order(
        object.isParamValid("quadrature_order")
            ? std::optional<unsigned int>(object.getParam<unsigned int>("quadrature_order"))
            : std::nullopt),
    _factor_orders(factor_orders)
{
  if (!_l2 && _quadrature_order)
    object.paramError("quadrature_order", "Only the 'l2' projection uses a quadrature rule.");
  if (!_l2)
    return;
  // The projection is found element by element, which needs each dof to belong to one element
  if (!dynamic_cast<const mfem::L2_FECollection *>(fespace.FEColl()))
    object.paramError("projection", "The 'l2' projection needs an auxvariable in an L2 space.");
  // It preserves the integral over an element only if the constants are in the space. With an
  // INTEGRAL map (L2Int), the basis functions are divided by the Jacobian determinant, so they do
  // not span the constants on an element where it varies.
  if (fespace.FEColl()->GetMapType(fespace.GetMesh()->Dimension()) != mfem::FiniteElement::VALUE)
    object.paramError("projection",
                      "The 'l2' projection needs an L2 space, not L2Int, whose basis does not "
                      "contain the constants on non-affine elements.");
}

int
AuxProjection::CoefficientOrder(const mfem::Coefficient & coef)
{
  if (dynamic_cast<const mfem::ConstantCoefficient *>(&coef))
    return 0;
  if (const auto gf_coef = dynamic_cast<const mfem::GridFunctionCoefficient *>(&coef);
      gf_coef && gf_coef->GetGridFunction())
    return gf_coef->GetGridFunction()->FESpace()->GetMaxElementOrder();
  if (const auto div_coef = dynamic_cast<const mfem::DivergenceGridFunctionCoefficient *>(&coef);
      div_coef && div_coef->GetGridFunction())
    return div_coef->GetGridFunction()->FESpace()->GetMaxElementOrder();
  // Any other coefficient, such as a function, is taken to be at most quadratic within an
  // element, as one varying smoothly over it is; one of higher order, or varying steeply, needs a
  // user-given quadrature order.
  return 2;
}

int
AuxProjection::CoefficientOrder(const mfem::VectorCoefficient & coef)
{
  if (dynamic_cast<const mfem::VectorConstantCoefficient *>(&coef))
    return 0;
  const mfem::GridFunction * gf = nullptr;
  if (const auto gf_coef = dynamic_cast<const mfem::VectorGridFunctionCoefficient *>(&coef))
    gf = gf_coef->GetGridFunction();
  else if (const auto grad_coef =
               dynamic_cast<const mfem::GradientGridFunctionCoefficient *>(&coef))
    gf = grad_coef->GetGridFunction();
  else if (const auto curl_coef = dynamic_cast<const mfem::CurlGridFunctionCoefficient *>(&coef))
    gf = curl_coef->GetGridFunction();
  // As for a scalar coefficient, any other is taken to be at most quadratic within an element
  return gf ? gf->FESpace()->GetMaxElementOrder() : 2;
}

int
AuxProjection::QuadratureOrder(const mfem::FiniteElement & fe,
                               const mfem::ElementTransformation & trans) const
{
  // The order integrating the element mass matrix exactly, as MassIntegrator does. A lower order
  // rule can have fewer points than the element has dofs, leaving the mass matrix singular.
  const int mass_order = 2 * fe.GetOrder() + trans.OrderW();
  if (_quadrature_order)
    return std::max(static_cast<int>(*_quadrature_order), mass_order);
  // The load integrand is a test function times the product of the factors, weighted by the
  // Jacobian determinant of the element transformation
  int load_order = fe.GetOrder() + trans.OrderW();
  for (const auto factor_order : _factor_orders)
    load_order += factor_order;
  return std::max(load_order, mass_order);
}

template <typename Coef>
void
AuxProjection::ProjectL2(
    const std::vector<std::pair<Coef *, mfem::ParGridFunction *>> & projections) const
{
  // The dofs of an L2 space belong to single elements, so the mass matrix is block diagonal and
  // the projection is found element by element. MFEM's ProjectCoefficient with
  // ProjectType::ELEMENT_L2 does so too, but with a rule of order 2p + 1 whatever the coefficient,
  // which in a piecewise constant space is the midpoint rule, no better than interpolation.
  constexpr bool scalar = std::is_same_v<Coef, mfem::Coefficient>;
  using LoadIntegrator =
      std::conditional_t<scalar, mfem::DomainLFIntegrator, mfem::VectorDomainLFIntegrator>;

  mfem::ParFiniteElementSpace & fes = *projections.front().second->ParFESpace();
  const int vdim = fes.GetVDim();
  std::vector<std::unique_ptr<LoadIntegrator>> loads;
  for (const auto & [coef, _] : projections)
  {
    int components = 1;
    if constexpr (!scalar)
      components = coef->GetVDim();
    if (components != vdim)
      _object.paramError("variable",
                         "Cannot L2 project a coefficient of dimension ",
                         components,
                         " onto an auxvariable of dimension ",
                         vdim,
                         ".");
    loads.push_back(std::make_unique<LoadIntegrator>(*coef));
  }

  mfem::MassIntegrator mass;
  mfem::DenseMatrix elmat;
  mfem::DenseMatrixInverse inverse;
  mfem::Vector elvec, x;
  mfem::Array<int> vdofs;
  for (const auto e : make_range(fes.GetNE()))
  {
    const mfem::FiniteElement & fe = *fes.GetFE(e);
    mfem::ElementTransformation & trans = *fes.GetElementTransformation(e);
    const mfem::IntegrationRule & ir =
        mfem::IntRules.Get(fe.GetGeomType(), QuadratureOrder(fe, trans));
    mass.SetIntRule(&ir);
    mass.AssembleElementMatrix(fe, trans, elmat);
    inverse.Factor(elmat);
    fes.GetElementVDofs(e, vdofs);
    x.SetSize(vdofs.Size());
    // Each component is projected with the scalar mass matrix of the element. The element load
    // vector, like the element vdofs, holds the components one after another.
    const int ndof = fe.GetDof();
    for (const auto i : index_range(projections))
    {
      loads[i]->SetIntRule(&ir);
      loads[i]->AssembleRHSElementVect(fe, trans, elvec);
      for (const auto c : make_range(vdim))
      {
        const mfem::Vector component_load(elvec.GetData() + c * ndof, ndof);
        mfem::Vector component(x.GetData() + c * ndof, ndof);
        inverse.Mult(component_load, component);
      }
      projections[i].second->SetSubVector(vdofs, x);
    }
  }
}

void
AuxProjection::Project(mfem::Coefficient & coef, mfem::ParGridFunction & gf) const
{
  if (_l2)
    ProjectL2<mfem::Coefficient>({{&coef, &gf}});
  else
    gf.ProjectCoefficient(coef);
}

void
AuxProjection::Project(mfem::VectorCoefficient & coef, mfem::ParGridFunction & gf) const
{
  if (_l2)
    ProjectL2<mfem::VectorCoefficient>({{&coef, &gf}});
  else
    gf.ProjectCoefficient(coef);
}

void
AuxProjection::Project(mfem::Coefficient & coef_real,
                       mfem::Coefficient & coef_imag,
                       mfem::ParComplexGridFunction & gf) const
{
  if (!_l2)
  {
    gf.ProjectCoefficient(coef_real, coef_imag);
    return;
  }
  // Write through the real and imaginary views, then hand their state back to the complex
  // gridfunction.
  gf.Sync();
  ProjectL2<mfem::Coefficient>({{&coef_real, &gf.real()}, {&coef_imag, &gf.imag()}});
  gf.SyncAlias();
}

void
AuxProjection::Project(mfem::VectorCoefficient & coef_real,
                       mfem::VectorCoefficient & coef_imag,
                       mfem::ParComplexGridFunction & gf) const
{
  if (!_l2)
  {
    gf.ProjectCoefficient(coef_real, coef_imag);
    return;
  }
  gf.Sync();
  ProjectL2<mfem::VectorCoefficient>({{&coef_real, &gf.real()}, {&coef_imag, &gf.imag()}});
  gf.SyncAlias();
}
}

#endif // MOOSE_MFEM_ENABLED
