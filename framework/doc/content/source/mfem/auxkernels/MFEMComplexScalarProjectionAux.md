# MFEMComplexScalarProjectionAux

!if! function=hasCapability('mfem')

## Overview

AuxKernel for projecting a pair of scalar coefficients onto a complex scalar auxiliary variable
in, e.g., $H^1$ or $L^2$.

!include mfem/mfem_aux_projection.md

## Example Input File Syntax

!listing test/tests/mfem/auxkernels/coefficient_projection.i block=AuxKernels/complex_scalar_project

## Input File Syntax

!syntax parameters /AuxKernels/MFEMComplexScalarProjectionAux

!syntax inputs /AuxKernels/MFEMComplexScalarProjectionAux

!syntax children /AuxKernels/MFEMComplexScalarProjectionAux

!if-end!

!else
!include mfem/mfem_warning.md
