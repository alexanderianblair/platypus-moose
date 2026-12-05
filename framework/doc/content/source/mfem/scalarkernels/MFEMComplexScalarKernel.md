# MFEMComplexScalarKernel

!if! function=hasCapability('mfem')

## Overview

Holds two scalar kernels, set in the `RealComponent` and `ImagComponent` sub-blocks, for the real
and imaginary parts of a complex term in the equation of an [MFEMComplexScalarVariable.md]. Either
sub-block may be omitted. A component such as [MFEMScalarMassKernel.md] with coefficient $k_r$
for the real part and another with coefficient $k_i$ for the imaginary part together add

!equation
(k_r + i k_i) s

to the left hand side of the equation, where $s$ is the complex scalar variable
[!param](/ScalarKernels/MFEMComplexScalarKernel/trial_variable), defaulting to the scalar
variable of the equation. Components such as [MFEMScalarSourceKernel.md] likewise add the real and
imaginary parts of a complex term to the right hand side. For example, the impedance
$R + i \omega L$ of a circuit at angular frequency $\omega$ is the sum of a resistance $R$ for the
real part and a reactance $\omega L$ for the imaginary part.

The components act on the variables of the `MFEMComplexScalarKernel`, so their own `variable` and
`trial_variable` parameters are set from it.

## Example Input File Syntax

!listing test/tests/mfem/scalar_variables/complex_circuit.i block=ScalarKernels

!syntax parameters /ScalarKernels/MFEMComplexScalarKernel

!syntax inputs /ScalarKernels/MFEMComplexScalarKernel

!syntax children /ScalarKernels/MFEMComplexScalarKernel

!if-end!

!else
!include mfem/mfem_warning.md
