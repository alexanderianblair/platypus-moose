//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#pragma once

#include "InputParameters.h"
#include "libmesh/ignore_warnings.h"
#include "mfem.hpp"
#include "libmesh/restore_warnings.h"

#include <string>
#include <vector>

class MooseObject;
class MFEMProblem;

namespace Moose::MFEM
{
/**
 * Projection of a coefficient onto an auxvariable in an L2 space, either by interpolation at the
 * nodes of the space or by an L2 projection, which solves the mass system of each element and so
 * preserves the integral of the coefficient over every element. Holds the parameters choosing
 * between the two, for the auxkernels that offer the choice.
 */
class AuxProjection
{
public:
  /// The 'projection' and 'quadrature_order' parameters
  static InputParameters validParams();

  /**
   * @param object the auxkernel holding the parameters
   * @param source_orders the polynomial orders of the fields multiplied together in the projected
   * coefficients, negative where unknown (see sourceOrder)
   */
  AuxProjection(const MooseObject & object, const std::vector<int> & source_orders);

  /// Project onto a scalar L2 gridfunction
  void project(mfem::Coefficient & coef, mfem::ParGridFunction & gf) const;
  /// Project onto a vector L2 gridfunction
  void project(mfem::VectorCoefficient & coef, mfem::ParGridFunction & gf) const;
  /// Project onto a complex scalar L2 gridfunction
  void project(mfem::Coefficient & coef_real,
               mfem::Coefficient & coef_imag,
               mfem::ParComplexGridFunction & gf) const;
  /// Project onto a complex vector L2 gridfunction
  void project(mfem::VectorCoefficient & coef_real,
               mfem::VectorCoefficient & coef_imag,
               mfem::ParComplexGridFunction & gf) const;

  /// The maximum element order of the real or complex variable called name, or -1 if there is none
  static int sourceOrder(MFEMProblem & problem, const std::string & name);

private:
  /// Order of the quadrature rule of the L2 projection on an element
  int quadratureOrder(const mfem::FiniteElement & fe,
                      const mfem::ElementTransformation & trans) const;

  /// L2 projections, of one or of several components sharing the element mass matrix
  void projectL2(mfem::Coefficient & coef, mfem::ParGridFunction & gf) const;
  void projectL2(mfem::VectorCoefficient & coef, mfem::ParGridFunction & gf) const;

  /// Whether to L2 project rather than interpolate
  const bool _l2;
  /// User-given quadrature order, or negative to choose it from the orders of the FE spaces
  const int _quadrature_order;
  /// Polynomial orders of the source fields, negative where unknown
  const std::vector<int> _source_orders;
};
}

#endif // MOOSE_MFEM_ENABLED
