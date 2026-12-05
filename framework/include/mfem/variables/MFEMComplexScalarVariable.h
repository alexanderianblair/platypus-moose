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

#include "MFEMScalarVariable.h"

/**
 * Constructs and stores the value of a complex scalar variable: a single global complex unknown,
 * not associated with any finite element space, that is solved for together with the complex MFEM
 * field variables.
 *
 * The value holds the real and imaginary parts, replicated on every rank. In the true-DoF vectors
 * of an MFEM solve, the scalar variable occupies one block whose two entries, the real and
 * imaginary parts, are owned by rank 0.
 */
class MFEMComplexScalarVariable : public MFEMScalarVariable
{
public:
  static InputParameters validParams();

  MFEMComplexScalarVariable(const InputParameters & parameters);
};

#endif
