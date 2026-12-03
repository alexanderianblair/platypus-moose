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
 * Project \f$ s k \vec u \wedge \vec v* \f$ onto a complex vector MFEM auxvariable, where s is
 * a complex constant and k a real scalar coefficient.
 *
 * The result is either interpolated at the nodes of the target space or, as an L2 projection,
 * found by solving the mass system of each element, which preserves its integral over every
 * element, to the accuracy of the quadrature rule, as a density needs.
 *
 * Notes:
 *  - Enforces 3D: all involved vdim must be 3.
 *  - The target variable's FE Space must be L2.
 *  - Currently supports only interior DOFs (no shared/constrained DOFs).
 */
class MFEMComplexExteriorProductAux : public MFEMComplexAuxKernel
{
public:
  static InputParameters validParams();

  MFEMComplexExteriorProductAux(const InputParameters & parameters);
  ~MFEMComplexExteriorProductAux() override = default;

  void execute() override;

protected:
  /// Scaling factor applied on the resulting field
  const std::complex<mfem::real_t> _scale_factor;

  /// Coefficient wrappers
  mfem::VectorCoefficient & _u_coef_real;
  mfem::VectorCoefficient & _u_coef_imag;
  mfem::VectorCoefficient & _v_coef_real;
  mfem::VectorCoefficient & _v_coef_imag;

  mfem::VectorCrossProductCoefficient _cross_ur_vr;
  mfem::VectorCrossProductCoefficient _cross_ur_vi;
  mfem::VectorCrossProductCoefficient _cross_ui_vr;
  mfem::VectorCrossProductCoefficient _cross_ui_vi;

  /// Coefficients that sum the cross product terms
  mfem::VectorSumCoefficient _sum_coef_real;
  mfem::VectorSumCoefficient _sum_coef_imag;

  /// Real scalar coefficient k scaling the exterior product
  mfem::Coefficient & _coef;

  /// Final coefficients, the exterior product scaled by k
  mfem::ScalarVectorProductCoefficient _final_coef_real;
  mfem::ScalarVectorProductCoefficient _final_coef_imag;

  /// Interpolation or L2 projection onto the auxvariable
  const Moose::MFEM::AuxProjection _projection;
};

#endif // MOOSE_MFEM_ENABLED
