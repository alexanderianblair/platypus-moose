# Two coils in the frequency domain at angular frequency omega, with resistances R1 and R2 and self
# inductances L1 and L2, coupled by the mutual inductance M, carry complex currents I1 and I2
# obeying
#   (R1 + i omega L1) I1 + i omega M I2 = V,
#   i omega M I1 + (R2 + i omega L2) I2 = 0.
# Only the first coil is driven by the source voltage V, so
#   I1 = (22 - 36 i) / 89,  I2 = (-8 + 5 i) / 89.

R1 = 1
L1 = 1
R2 = 2
L2 = 2
# M^2 < L1 L2, as the inductance matrix of physical coils is positive definite
M = 0.5
omega = 2
V = 1

# MFEM problems require a mesh, although this one has no field variables
[Mesh]
  [gen]
    type = MFEMGeneratedMeshGenerator
    dim = 2
    nx = 1
    ny = 1
  []
[]

[Problem]
  type = MFEMProblem
  numeric_type = complex
[]

[Variables]
  [I1]
    type = MFEMComplexScalarVariable
  []
  [I2]
    type = MFEMComplexScalarVariable
  []
[]

[ScalarKernels]
  [impedance_1]
    type = MFEMComplexScalarKernel
    variable = I1
    [RealComponent]
      type = MFEMScalarMassKernel
      coefficient = ${R1}
    []
    [ImagComponent]
      type = MFEMScalarMassKernel
      coefficient = ${fparse omega * L1}
    []
  []
  [mutual_inductance_1]
    type = MFEMComplexScalarKernel
    variable = I1
    trial_variable = I2
    [ImagComponent]
      type = MFEMScalarMassKernel
      coefficient = ${fparse omega * M}
    []
  []
  [voltage]
    type = MFEMComplexScalarKernel
    variable = I1
    [RealComponent]
      type = MFEMScalarSourceKernel
      function = ${V}
    []
  []
  [impedance_2]
    type = MFEMComplexScalarKernel
    variable = I2
    [RealComponent]
      type = MFEMScalarMassKernel
      coefficient = ${R2}
    []
    [ImagComponent]
      type = MFEMScalarMassKernel
      coefficient = ${fparse omega * L2}
    []
  []
  [mutual_inductance_2]
    type = MFEMComplexScalarKernel
    variable = I2
    trial_variable = I1
    [ImagComponent]
      type = MFEMScalarMassKernel
      coefficient = ${fparse omega * M}
    []
  []
[]

[Solvers]
  [direct]
    type = MFEMMUMPS
    print_level = 0
  []
[]

[Executioner]
  type = MFEMSteady
  device = cpu
[]

[Postprocessors]
  [I1_real]
    type = MFEMScalarVariableValue
    variable = I1
  []
  [I1_imag]
    type = MFEMScalarVariableValue
    variable = I1
    component = imag
  []
  [I2_real]
    type = MFEMScalarVariableValue
    variable = I2
  []
  [I2_imag]
    type = MFEMScalarVariableValue
    variable = I2
    component = imag
  []
[]

[Outputs]
  csv = true
[]
