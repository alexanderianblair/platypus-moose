# MFEMComplexScalarCouplingKernel

!if! function=hasCapability('mfem')

## Overview

Holds two kernels coupling field and scalar variables, set in the `RealComponent` and
`ImagComponent` sub-blocks, for the real and imaginary parts of a complex term coupling an
[MFEMComplexVariable.md] and an [MFEMComplexScalarVariable.md]. Exactly one of
[!param](/Kernels/MFEMComplexScalarCouplingKernel/variable), the test variable, and
[!param](/Kernels/MFEMComplexScalarCouplingKernel/trial_variable) must be a scalar variable.
Either sub-block may be omitted.

The components are kernels such as [MFEMDomainScalarCouplingKernel.md] and
[MFEMVectorFEDomainScalarCouplingKernel.md], with the variables of the
`MFEMComplexScalarCouplingKernel`. When a component adds $s \, (f, v)_\Omega$ to the equation of
the finite element variable, with coefficient $f_r$ for the real part and $f_i$ for the imaginary
part, together they add

!equation
s \, (f_r + i f_i, v)_\Omega \,\,\, \forall v \in V

where $s$ is the complex scalar variable. When the test variable is the scalar variable, they add

!equation
(f_r + i f_i, u)_\Omega

to the left hand side of the equation of the scalar variable, where $u$ is the complex finite
element trial variable. Neither $u$ nor $v$ is conjugated, as for sesquilinear forms with real
basis functions. Subdomain restriction is set on the `MFEMComplexScalarCouplingKernel`, not on its
components.

## Example Input File Syntax

!listing test/tests/mfem/scalar_variables/complex_lagrange_multiplier.i block=Kernels ScalarKernels

!syntax parameters /Kernels/MFEMComplexScalarCouplingKernel

!syntax inputs /Kernels/MFEMComplexScalarCouplingKernel

!syntax children /Kernels/MFEMComplexScalarCouplingKernel

!if-end!

!else
!include mfem/mfem_warning.md
