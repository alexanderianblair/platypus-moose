# MFEMComplexScalarVariable

!if! function=hasCapability('mfem')

## Overview

`MFEMComplexScalarVariable` defines a complex scalar variable: a single global complex unknown, not
associated with any finite element space, that is solved for together with the
[MFEMComplexVariable.md] fields of an `MFEMProblem` whose
[!param](/Problem/MFEMProblem/numeric_type) is `complex`. Complex scalar variables represent
lumped quantities in the frequency domain, such as the phasors of circuit currents and terminal
voltages, and Lagrange multipliers for complex integral constraints. It is the complex counterpart
of [MFEMScalarVariable.md].

Each complex scalar variable has one complex equation. Terms involving only scalar variables are
added with [MFEMComplexScalarKernel.md], and terms coupling a complex scalar variable to a complex
finite element variable with [MFEMComplexScalarCouplingKernel.md]. Each holds real scalar or
coupling kernels for the real and imaginary parts of its coefficient.

The real and imaginary parts of the value are replicated on every rank, and in the solve occupy
one block, owned by rank 0, of the real-valued system equivalent to the complex system. Complex
scalar variables are initialized to zero, or with the real part set to
[!param](/Variables/MFEMComplexScalarVariable/initial_condition) and the imaginary part to zero. The parts of the value are
reported by [MFEMScalarVariableValue.md].

Declaring a MOOSE variable of the `SCALAR` family in a complex `MFEMProblem` creates an
`MFEMComplexScalarVariable`.

## Example Input File Syntax

!listing test/tests/mfem/scalar_variables/complex_circuit.i block=Variables Kernels ScalarKernels

!syntax parameters /Variables/MFEMComplexScalarVariable

!syntax inputs /Variables/MFEMComplexScalarVariable

!syntax children /Variables/MFEMComplexScalarVariable

!if-end!

!else
!include mfem/mfem_warning.md
