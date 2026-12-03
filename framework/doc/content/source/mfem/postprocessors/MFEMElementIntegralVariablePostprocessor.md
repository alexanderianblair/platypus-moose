# MFEMElementIntegralVariablePostprocessor

!if! function=hasCapability('mfem')

## Overview

Computes the volumetric integral of a scalar MFEM variable over the mesh or a block-restricted
subset of subdomains:

!equation
\int_\Omega u \, \mathrm{d}V

where $\Omega$ is the full mesh domain, or the union of subdomains specified by
[!param](/Postprocessors/MFEMElementIntegralVariablePostprocessor/block).
[MFEMElementAverageValue.md] divides the integral by the volume of $\Omega$, and
[MFEMComplexElementIntegralVariablePostprocessor.md] integrates the real or imaginary part of a
complex variable.

## Example Input File Syntax

!listing test/tests/mfem/auxkernels/product_projection.i block=Postprocessors/InnerProjectedIntegral

!syntax parameters /Postprocessors/MFEMElementIntegralVariablePostprocessor

!syntax inputs /Postprocessors/MFEMElementIntegralVariablePostprocessor

!syntax children /Postprocessors/MFEMElementIntegralVariablePostprocessor

!if-end!

!else
!include mfem/mfem_warning.md
