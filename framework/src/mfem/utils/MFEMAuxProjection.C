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
#include "MFEMProblem.h"
#include "MooseObject.h"
#include "MooseEnum.h"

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
      "How to project onto the auxvariable: 'interpolation' evaluates the result at the nodes of "
      "its L2 space, while 'l2' solves the mass system of each element, preserving the integral "
      "of the result over every element.");
  params.addParam<int>(
      "quadrature_order",
      -1,
      "Order of the quadrature rule of the 'l2' projection. If negative, the sum of the orders of "
      "the target space, of each source (that of the target space for a source that is not a "
      "variable) and of the element transformation, plus two for the scalar coefficient. Either "
      "is raised where needed to the order integrating the element mass matrix exactly.");
  return params;
}

AuxProjection::AuxProjection(const MooseObject & object, const std::vector<int> & source_orders)
  : _l2(object.getParam<MooseEnum>("projection") == "l2"),
    _quadrature_order(object.getParam<int>("quadrature_order")),
    _source_orders(source_orders)
{
  if (!_l2 && object.isParamSetByUser("quadrature_order"))
    object.paramError("quadrature_order", "Only the 'l2' projection uses a quadrature rule.");
}

int
AuxProjection::sourceOrder(MFEMProblem & problem, const std::string & name)
{
  const auto & data = problem.getProblemData();
  if (data.gridfunctions.Has(name))
    return data.gridfunctions.GetRef(name).ParFESpace()->GetMaxElementOrder();
  if (data.cmplx_gridfunctions.Has(name))
    return data.cmplx_gridfunctions.GetRef(name).ParFESpace()->GetMaxElementOrder();
  return -1;
}

int
AuxProjection::quadratureOrder(const mfem::FiniteElement & fe,
                               const mfem::ElementTransformation & trans) const
{
  // The order integrating the element mass matrix exactly, as MassIntegrator does. A lower order
  // rule can have fewer points than the element has dofs, leaving the mass matrix singular.
  const int mass_order = 2 * fe.GetOrder() + trans.OrderW();
  if (_quadrature_order >= 0)
    return std::max(_quadrature_order, mass_order);
  // The load integrand is a test function times the product of the sources and the scalar
  // coefficient. The two allows for a coefficient up to quadratic within an element; one of
  // higher order needs a user-given quadrature order.
  int load_order = fe.GetOrder() + trans.OrderW() + 2;
  for (const auto source_order : _source_orders)
    load_order += source_order >= 0 ? source_order : fe.GetOrder();
  return std::max(load_order, mass_order);
}

void
AuxProjection::projectL2(mfem::Coefficient & coef, mfem::ParGridFunction & gf) const
{
  // The dofs of an L2 space belong to single elements, so the mass matrix is block diagonal and
  // the projection is found element by element.
  mfem::ParFiniteElementSpace & fes = *gf.ParFESpace();
  mfem::MassIntegrator mass;
  mfem::DomainLFIntegrator load(coef);
  mfem::DenseMatrix elmat;
  mfem::Vector elvec, x;
  mfem::Array<int> vdofs;
  for (const auto e : make_range(fes.GetNE()))
  {
    const mfem::FiniteElement & fe = *fes.GetFE(e);
    mfem::ElementTransformation & trans = *fes.GetElementTransformation(e);
    const mfem::IntegrationRule & ir =
        mfem::IntRules.Get(fe.GetGeomType(), quadratureOrder(fe, trans));
    mass.SetIntRule(&ir);
    load.SetIntRule(&ir);
    mass.AssembleElementMatrix(fe, trans, elmat);
    load.AssembleRHSElementVect(fe, trans, elvec);
    mfem::DenseMatrixInverse inverse(elmat);
    x.SetSize(elvec.Size());
    inverse.Mult(elvec, x);
    fes.GetElementVDofs(e, vdofs);
    gf.SetSubVector(vdofs, x);
  }
}

void
AuxProjection::projectL2(mfem::VectorCoefficient & coef, mfem::ParGridFunction & gf) const
{
  // Each component is projected with the scalar mass matrix of the element. The element load
  // vector, like the element vdofs, holds the components one after another.
  mfem::ParFiniteElementSpace & fes = *gf.ParFESpace();
  const int vdim = fes.GetVDim();
  mfem::MassIntegrator mass;
  mfem::VectorDomainLFIntegrator load(coef);
  mfem::DenseMatrix elmat;
  mfem::Vector elvec, x;
  mfem::Array<int> vdofs;
  for (const auto e : make_range(fes.GetNE()))
  {
    const mfem::FiniteElement & fe = *fes.GetFE(e);
    mfem::ElementTransformation & trans = *fes.GetElementTransformation(e);
    const mfem::IntegrationRule & ir =
        mfem::IntRules.Get(fe.GetGeomType(), quadratureOrder(fe, trans));
    mass.SetIntRule(&ir);
    load.SetIntRule(&ir);
    mass.AssembleElementMatrix(fe, trans, elmat);
    load.AssembleRHSElementVect(fe, trans, elvec);
    mfem::DenseMatrixInverse inverse(elmat);
    const int ndof = fe.GetDof();
    x.SetSize(elvec.Size());
    for (const auto c : make_range(vdim))
    {
      const mfem::Vector component_load(elvec.GetData() + c * ndof, ndof);
      mfem::Vector component(x.GetData() + c * ndof, ndof);
      inverse.Mult(component_load, component);
    }
    fes.GetElementVDofs(e, vdofs);
    gf.SetSubVector(vdofs, x);
  }
}

void
AuxProjection::project(mfem::Coefficient & coef, mfem::ParGridFunction & gf) const
{
  if (_l2)
    projectL2(coef, gf);
  else
    gf.ProjectCoefficient(coef);
}

void
AuxProjection::project(mfem::VectorCoefficient & coef, mfem::ParGridFunction & gf) const
{
  if (_l2)
    projectL2(coef, gf);
  else
    gf.ProjectCoefficient(coef);
}

void
AuxProjection::project(mfem::Coefficient & coef_real,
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
  projectL2(coef_real, gf.real());
  projectL2(coef_imag, gf.imag());
  gf.SyncAlias();
}

void
AuxProjection::project(mfem::VectorCoefficient & coef_real,
                       mfem::VectorCoefficient & coef_imag,
                       mfem::ParComplexGridFunction & gf) const
{
  if (!_l2)
  {
    gf.ProjectCoefficient(coef_real, coef_imag);
    return;
  }
  gf.Sync();
  projectL2(coef_real, gf.real());
  projectL2(coef_imag, gf.imag());
  gf.SyncAlias();
}
}

#endif // MOOSE_MFEM_ENABLED
