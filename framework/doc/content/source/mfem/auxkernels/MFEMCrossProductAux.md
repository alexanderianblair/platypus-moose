# MFEMCrossProductAux

!if! function=hasCapability('mfem')

## Overview

AuxKernel for calculating the cross product of two vector fields and projecting
the result onto an MFEM auxiliary variable in an L2 vector finite element space.

!equation
k \vec u \times \vec v

where $\vec u$ and $\vec v$ are the two vector fields and $k$ is an optional scalar
coefficient.

!include mfem/mfem_aux_projection.md

## Example Input File Syntax

!listing mfem/auxkernels/crossproduct.i block=/AuxKernels

with an L2 projection:

!listing test/tests/mfem/auxkernels/product_projection.i block=AuxKernels/cross_project

!syntax parameters /AuxKernels/MFEMCrossProductAux

!syntax inputs /AuxKernels/MFEMCrossProductAux

!syntax children /AuxKernels/MFEMCrossProductAux

!if-end!

!else
!include mfem/mfem_warning.md
