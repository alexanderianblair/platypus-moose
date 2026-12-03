# MFEMComplexElementIntegralVariablePostprocessor

!if! function=hasCapability('mfem')

## Overview

Computes the volumetric integral of the real or imaginary part, chosen by
[!param](/Postprocessors/MFEMComplexElementIntegralVariablePostprocessor/part), of a complex scalar
MFEM variable over the mesh or a block-restricted subset of subdomains:

!equation
\int_\Omega u \, \mathrm{d}V

where $\Omega$ is the full mesh domain, or the union of subdomains specified by
[!param](/Postprocessors/MFEMComplexElementIntegralVariablePostprocessor/block). It gives, for
instance, the power dissipated by a Joule heating density found by [MFEMComplexInnerProductAux.md],
which an L2 projection of the density preserves. It is the complex counterpart of
[MFEMElementIntegralVariablePostprocessor.md], and [MFEMComplexElementAverageValue.md] divides the
integral by the volume of $\Omega$.

## Example Input File Syntax

!listing test/tests/mfem/auxkernels/product_projection.i block=Postprocessors/ComplexInnerProjectedIntegral Postprocessors/ComplexInnerProjectedImagIntegral

!syntax parameters /Postprocessors/MFEMComplexElementIntegralVariablePostprocessor

!syntax inputs /Postprocessors/MFEMComplexElementIntegralVariablePostprocessor

!syntax children /Postprocessors/MFEMComplexElementIntegralVariablePostprocessor

!if-end!

!else
!include mfem/mfem_warning.md
