# Complex Poisson problem on the unit square with u = 1 on the boundary and a complex Lagrange
# multiplier lambda prescribing a complex integral of u:
#   (grad u, grad v) + lambda (c, v) = (f, v),  (d, u) = g,
# with c = i, d = 1 + 2 i and g = d (37 + 2 i) / 36. With p = x (1 - x) y (1 - y) and
# q = 2 [x (1 - x) + y (1 - y)] = -laplacian(p), and f = q - 3 + i (2 q + 5), the solution is
# u = 1 + p + 2 i p and lambda = 5 + 3 i, as lambda c = -3 + 5 i. This u lies in the finite element
# space, so the discrete solution is exact.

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
  [H1FESpace]
    type = MFEMScalarFESpace
    fec_type = H1
    fec_order = SECOND
  []
[]

[Variables]
  [u]
    type = MFEMComplexVariable
    fespace = H1FESpace
  []
  [lambda]
    family = SCALAR
    order = FIRST
  []
[]

[Functions]
  [exact_real]
    type = ParsedFunction
    expression = '1 + x * (1 - x) * y * (1 - y)'
  []
  [exact_imag]
    type = ParsedFunction
    expression = '2 * x * (1 - x) * y * (1 - y)'
  []
  [forcing_real]
    type = ParsedFunction
    expression = '2 * (x * (1 - x) + y * (1 - y)) - 3'
  []
  [forcing_imag]
    type = ParsedFunction
    expression = '4 * (x * (1 - x) + y * (1 - y)) + 5'
  []
[]

[BCs]
  [boundary]
    type = MFEMComplexScalarDirichletBC
    variable = u
    coefficient_real = 1
    coefficient_imag = 0
  []
[]

[Kernels]
  [diffusion]
    type = MFEMComplexKernel
    variable = u
    [RealComponent]
      type = MFEMDiffusionKernel
    []
  []
  [source]
    type = MFEMComplexKernel
    variable = u
    [RealComponent]
      type = MFEMDomainLFKernel
      coefficient = forcing_real
    []
    [ImagComponent]
      type = MFEMDomainLFKernel
      coefficient = forcing_imag
    []
  []
  [multiplier]
    type = MFEMComplexScalarCouplingKernel
    variable = u
    trial_variable = lambda
    [ImagComponent]
      type = MFEMDomainScalarCouplingKernel
    []
  []
  [constraint]
    type = MFEMComplexScalarCouplingKernel
    variable = lambda
    trial_variable = u
    [RealComponent]
      type = MFEMDomainScalarCouplingKernel
    []
    [ImagComponent]
      type = MFEMDomainScalarCouplingKernel
      coefficient = 2
    []
  []
[]

[ScalarKernels]
  [integral]
    type = MFEMComplexScalarKernel
    variable = lambda
    [RealComponent]
      type = MFEMScalarSourceKernel
      function = ${fparse 33 / 36}
    []
    [ImagComponent]
      type = MFEMScalarSourceKernel
      function = ${fparse 76 / 36}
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
  [u_error]
    type = MFEMComplexL2Error
    variable = u
    function_real = exact_real
    function_imag = exact_imag
  []
  [lambda_real]
    type = MFEMScalarVariableValue
    variable = lambda
  []
  [lambda_imag]
    type = MFEMScalarVariableValue
    variable = lambda
    component = imag
  []
[]

[Outputs]
  csv = true
[]
