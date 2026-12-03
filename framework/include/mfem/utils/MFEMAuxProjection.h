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

#include <optional>
#include <utility>
#include <vector>

class MooseObject;

namespace Moose::MFEM
{
/**
 * Projection of a coefficient onto an auxvariable, either by interpolation, which sets the degrees
 * of freedom of the auxvariable from values of the coefficient, or, onto an L2 (not L2Int) space,
 * by an L2 projection, which solves the mass system of each element and so preserves the integral
 * of the coefficient over every element to the accuracy of the quadrature rule. Holds the
 * parameters choosing between the two, for the auxkernels that offer the choice.
 */
class AuxProjection
{
public:
  /// The 'projection' and 'quadrature_order' parameters
  static InputParameters validParams();

  /**
   * @param object the auxkernel holding the parameters
   * @param fespace the space of the auxvariable
   * @param factor_orders the polynomial orders, within an element, of the factors of the
   * projected coefficients (see CoefficientOrder)
   */
  AuxProjection(const MooseObject & object,
                const mfem::ParFiniteElementSpace & fespace,
                const std::vector<int> & factor_orders);

  /// Project onto a real gridfunction
  void Project(mfem::Coefficient & coef, mfem::ParGridFunction & gf) const;
  void Project(mfem::VectorCoefficient & coef, mfem::ParGridFunction & gf) const;
  /// Project the real and imaginary parts onto a complex gridfunction
  void Project(mfem::Coefficient & coef_real,
               mfem::Coefficient & coef_imag,
               mfem::ParComplexGridFunction & gf) const;
  void Project(mfem::VectorCoefficient & coef_real,
               mfem::VectorCoefficient & coef_imag,
               mfem::ParComplexGridFunction & gf) const;

  /**
   * The polynomial order of a coefficient within an element, for choosing a quadrature rule: that
   * of the finite element space of a gridfunction, or of the gridfunction differentiated, zero for
   * a constant, and two for any other coefficient
   */
  static int CoefficientOrder(const mfem::Coefficient & coef);
  static int CoefficientOrder(const mfem::VectorCoefficient & coef);

private:
  /// Order of the quadrature rule of the L2 projection on an element
  int QuadratureOrder(const mfem::FiniteElement & fe,
                      const mfem::ElementTransformation & trans) const;

  /// L2 projections of coefficients onto gridfunctions of the same L2 space, sharing the element
  /// mass matrices
  template <typename Coef>
  void ProjectL2(const std::vector<std::pair<Coef *, mfem::ParGridFunction *>> & projections) const;

  /// The auxkernel holding the parameters, for error messages
  const MooseObject & _object;

  /// Whether to L2 project rather than interpolate
  const bool _l2;
  /// User-given quadrature order, if any
  const std::optional<unsigned int> _quadrature_order;
  /// Polynomial orders of the factors of the projected coefficients
  const std::vector<int> _factor_orders;
};
}

#endif // MOOSE_MFEM_ENABLED
