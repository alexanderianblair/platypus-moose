# AddMFEMComplexKernelComponentAction

!if! function=hasCapability('mfem')

## Overview

Action called to add a real or imaginary component of an [MFEMComplexKernel.md], each in the form of a separate [MFEMKernel.md] user object, or of an [MFEMComplexScalarKernel.md], each in the form of a separate `MFEMScalarKernel`.

## Example Input File Syntax

!listing test/tests/mfem/complex/complex.i block=Kernels

!listing test/tests/mfem/scalar_variables/complex_circuit.i block=ScalarKernels

!syntax parameters /Kernels/AddMFEMComplexKernelComponentAction

!if-end!

!else
!include mfem/mfem_warning.md
