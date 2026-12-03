# MFEMComplexElementAverageValue

!if! function=hasCapability('mfem')

## Overview

Computes the volumetric average of the real or imaginary part, chosen by
[!param](/Postprocessors/MFEMComplexElementAverageValue/part), of a complex scalar MFEM variable
over the mesh or a block-restricted subset of subdomains:

!equation
\bar{u} = \frac{\int_\Omega u \, \mathrm{d}V}{\int_\Omega \mathrm{d}V}

where $\Omega$ is the full mesh domain, or the union of subdomains specified by
[!param](/Postprocessors/MFEMComplexElementAverageValue/block). It is the complex counterpart of
[MFEMElementAverageValue.md], and [MFEMComplexElementIntegralVariablePostprocessor.md] gives the
integral itself.

## Example Input File Syntax

!listing test/tests/mfem/auxkernels/product_projection.i block=Postprocessors/ComplexInnerProjectedAverage Postprocessors/ComplexInnerProjectedBlockAverage

!syntax parameters /Postprocessors/MFEMComplexElementAverageValue

!syntax inputs /Postprocessors/MFEMComplexElementAverageValue

!syntax children /Postprocessors/MFEMComplexElementAverageValue

!if-end!

!else
!include mfem/mfem_warning.md
