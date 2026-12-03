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

#include "MFEMComplexAuxKernel.h"
#include "MFEMAuxProjection.h"

/**
 * Project \f$ s k \vec u \cdot \vec v* \f$ onto a complex scalar MFEM auxvariable, where s is a
 * complex constant and k a real scalar coefficient.
 *
 * The projection either interpolates the inner product at the nodes of the target space or, as
 * an L2 projection, solves the element mass system for it. The L2 projection preserves its
 * integral over every element, to the accuracy of the quadrature rule, as needed when the
 * result is a density such as a Joule heating density; interpolation does not, and misses steep
 * variations within an element.
 *
 * Notes:
 *  - The target variable's FE Space must be L2.
 *  - Currently supports only interior DOFs (no shared/constrained DOFs).
 */
class MFEMComplexInnerProductAux : public MFEMComplexAuxKernel
{
public:
  static InputParameters validParams();

  MFEMComplexInnerProductAux(const InputParameters & parameters);
  ~MFEMComplexInnerProductAux() override = default;

  void execute() override;

protected:
  /// Scaling factor applied on the resulting field
  const std::complex<mfem::real_t> _scale_factor;

  /// Coefficient wrappers
  mfem::VectorCoefficient & _u_coef_real;
  mfem::VectorCoefficient & _u_coef_imag;
  mfem::VectorCoefficient & _v_coef_real;
  mfem::VectorCoefficient & _v_coef_imag;

  mfem::InnerProductCoefficient _dot_ur_vr;
  mfem::InnerProductCoefficient _dot_ur_vi;
  mfem::InnerProductCoefficient _dot_ui_vr;
  mfem::InnerProductCoefficient _dot_ui_vi;

  /// Coefficients that sum the inner product terms
  mfem::SumCoefficient _sum_coef_real;
  mfem::SumCoefficient _sum_coef_imag;

  /// Real scalar coefficient k scaling the inner product
  mfem::Coefficient & _coef;

  /// Final coefficients, the inner product scaled by k
  mfem::ProductCoefficient _final_coef_real;
  mfem::ProductCoefficient _final_coef_imag;

  /// Interpolation or L2 projection onto the auxvariable
  const Moose::MFEM::AuxProjection _projection;
};

#endif // MOOSE_MFEM_ENABLED
