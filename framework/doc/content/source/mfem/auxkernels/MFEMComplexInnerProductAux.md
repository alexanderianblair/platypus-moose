# MFEMComplexInnerProductAux

!if! function=hasCapability('mfem')

## Overview

AuxKernel for calculating the inner product of two complex vector fields and projecting
the result onto an MFEM complex auxiliary variable in an L2 finite element space.

!equation
s k \vec u \cdot \vec v*

where $\vec u$ and $\vec v$ are the two complex vector fields, $s$ is an optional
complex scaling constant and $k$ an optional real scalar coefficient, such as a material property
that differs between subdomains.

!include mfem/mfem_aux_projection.md

## Example Input File Syntax

!listing test/tests/mfem/auxkernels/product_projection.i block=AuxKernels/complex_inner_project

## Input File Syntax

!syntax parameters /AuxKernels/MFEMComplexInnerProductAux

!syntax inputs /AuxKernels/MFEMComplexInnerProductAux

!syntax children /AuxKernels/MFEMComplexInnerProductAux

!if-end!

!else
!include mfem/mfem_warning.md
