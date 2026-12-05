# MFEMScalarVariableValue

!if! function=hasCapability('mfem')

## Overview

Reports the value of an [MFEMScalarVariable.md], or the real or imaginary part, selected by
[!param](/Postprocessors/MFEMScalarVariableValue/component), of the value of an
[MFEMComplexScalarVariable.md].

## Example Input File Syntax

!listing test/tests/mfem/scalar_variables/transient_circuit.i block=Postprocessors

The parts of the value of a complex scalar variable are reported separately:

!listing test/tests/mfem/scalar_variables/complex_circuit.i block=Postprocessors

!syntax parameters /Postprocessors/MFEMScalarVariableValue

!syntax inputs /Postprocessors/MFEMScalarVariableValue

!syntax children /Postprocessors/MFEMScalarVariableValue

!if-end!

!else
!include mfem/mfem_warning.md
