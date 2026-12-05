# A complex magnetic vector potential A on the unit square, with natural boundary conditions, in
# the frequency domain at angular frequency omega, driven by a coil whose current density per unit
# current is j0 = (1, 0). The complex coil current I obeys a circuit equation with resistance R,
# inductance L, source voltage V, and a term coupling it to the field:
#   (curl A, curl w) + i omega (A, w) - I (j0, w) = 0,
#   (R + i omega L) I + i omega (j0, A) = V.
# A = a j0 is uniform, with i omega a = I, so I = V / (R + 1 + i omega L) = (1 - i) / 4 and
# a = -(1 + i) / 8. This A lies in the finite element space, so the discrete solution is exact.

R = 1
L = 1
omega = 2
V = 1

[Mesh]
  [gen]
    type = MFEMGeneratedMeshGenerator
    dim = 2
    nx = 4
    ny = 4
  []
[]

[Problem]
  type = MFEMProblem
  numeric_type = complex
[]

[FESpaces]
  [HCurlFESpace]
    type = MFEMVectorFESpace
    fec_type = ND
    fec_order = FIRST
  []
[]

[Variables]
  [A]
    type = MFEMComplexVariable
    fespace = HCurlFESpace
  []
  [I]
    type = MFEMComplexScalarVariable
  []
[]

[Kernels]
  [curl_curl]
    type = MFEMComplexKernel
    variable = A
    [RealComponent]
      type = MFEMCurlCurlKernel
    []
  []
  [induction]
    type = MFEMComplexKernel
    variable = A
    [ImagComponent]
      type = MFEMVectorFEMassKernel
      coefficient = ${omega}
    []
  []
  [coil_current]
    type = MFEMComplexScalarCouplingKernel
    variable = A
    trial_variable = I
    [RealComponent]
      type = MFEMVectorFEDomainScalarCouplingKernel
      vector_coefficient = '-1 0'
    []
  []
  [emf]
    type = MFEMComplexScalarCouplingKernel
    variable = I
    trial_variable = A
    [ImagComponent]
      type = MFEMVectorFEDomainScalarCouplingKernel
      vector_coefficient = '${omega} 0'
    []
  []
[]

[ScalarKernels]
  [impedance]
    type = MFEMComplexScalarKernel
    variable = I
    [RealComponent]
      type = MFEMScalarMassKernel
      coefficient = ${R}
    []
    [ImagComponent]
      type = MFEMScalarMassKernel
      coefficient = ${fparse omega * L}
    []
  []
  [voltage]
    type = MFEMComplexScalarKernel
    variable = I
    [RealComponent]
      type = MFEMScalarSourceKernel
      function = ${V}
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
  [I_real]
    type = MFEMScalarVariableValue
    variable = I
  []
  [I_imag]
    type = MFEMScalarVariableValue
    variable = I
    component = imag
  []
  [A_error]
    type = MFEMComplexVectorL2Error
    variable = A
    function_real = '-0.125 0'
    function_imag = '-0.125 0'
  []
[]

[Outputs]
  csv = true
[]
