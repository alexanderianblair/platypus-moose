# Checks the L2 projections of MFEMScalarProjectionAux, MFEMVectorProjectionAux,
# MFEMComplexScalarProjectionAux and MFEMComplexVectorProjectionAux onto piecewise constant spaces.
#
# The mesh is the beam [0,8]x[0,1]x[0,1] of eight unit hexahedra, element k spanning k <= x <= k+1.
# The L2 projection takes the mean of a coefficient over each element: for x^2 this is
# k^2 + k + 1/3, written below with k = floor(x), as the L2 errors are integrated at interior
# points. Interpolation would instead take the value at the centre, (k+1/2)^2. The vector
# coefficients are scaled by 1 + y, whose mean is 3/2. Each error reported is at roundoff.

[Mesh]
  type = MFEMFileMesh
  file = ../mesh/beam-hex.mesh
[]

[Problem]
  type = MFEMProblem
  solve = false
[]

[FESpaces]
  [L2FESpace]
    type = MFEMScalarFESpace
    fec_type = L2
    fec_order = CONSTANT
  []
  [L2VectorFESpace]
    type = MFEMVectorFESpace
    fec_type = L2
    fec_order = CONSTANT
  []
  [H1FESpace]
    type = MFEMScalarFESpace
    fec_type = H1
    fec_order = FIRST
  []
[]

[AuxVariables]
  [scalar_projected]
    type = MFEMVariable
    fespace = L2FESpace
  []
  [vector_projected]
    type = MFEMVariable
    fespace = L2VectorFESpace
  []
  [complex_scalar_projected]
    type = MFEMComplexVariable
    fespace = L2FESpace
  []
  [complex_vector_projected]
    type = MFEMComplexVariable
    fespace = L2VectorFESpace
  []
[]

[Functions]
  [x_squared]
    type = ParsedFunction
    expression = 'x^2'
  []
  [x_linear]
    type = ParsedFunction
    expression = 'x'
  []
  [weight]
    type = ParsedFunction
    expression = '1 + y'
  []
  [vector_function] # (x^2, 0, 1)
    type = ParsedVectorFunction
    expression_x = 'x^2'
    expression_y = '0'
    expression_z = '1'
  []
  [vector_function_imag] # (0, x^2, 0)
    type = ParsedVectorFunction
    expression_x = '0'
    expression_y = 'x^2'
    expression_z = '0'
  []
  [x_squared_mean]
    type = ParsedFunction
    expression = 'floor(x)^2 + floor(x) + 1/3'
  []
  [x_linear_mean]
    type = ParsedFunction
    expression = 'floor(x) + 0.5'
  []
  [vector_mean] # (1 + y) (x^2, 0, 1)
    type = ParsedVectorFunction
    expression_x = '1.5 * (floor(x)^2 + floor(x) + 1/3)'
    expression_y = '0'
    expression_z = '1.5'
  []
  [vector_mean_imag] # (1 + y) (0, x^2, 0)
    type = ParsedVectorFunction
    expression_x = '0'
    expression_y = '1.5 * (floor(x)^2 + floor(x) + 1/3)'
    expression_z = '0'
  []
[]

[AuxKernels]
  [scalar_project]
    type = MFEMScalarProjectionAux
    variable = scalar_projected
    coefficient = x_squared
    projection = l2
  []
  [vector_project]
    type = MFEMVectorProjectionAux
    variable = vector_projected
    vector_coefficient = vector_function
    coefficient = weight
    projection = l2
  []
  [complex_scalar_project]
    type = MFEMComplexScalarProjectionAux
    variable = complex_scalar_projected
    coefficient_real = x_squared
    coefficient_imag = x_linear
    projection = l2
  []
  [complex_vector_project]
    type = MFEMComplexVectorProjectionAux
    variable = complex_vector_projected
    vector_coefficient_real = vector_function
    vector_coefficient_imag = vector_function_imag
    coefficient = weight
    projection = l2
  []
[]

[Postprocessors]
  [ScalarProjectedError]
    type = MFEML2Error
    variable = scalar_projected
    function = x_squared_mean
  []
  [VectorProjectedError]
    type = MFEMVectorL2Error
    variable = vector_projected
    function = vector_mean
  []
  [ComplexScalarProjectedError]
    type = MFEMComplexL2Error
    variable = complex_scalar_projected
    function_real = x_squared_mean
    function_imag = x_linear_mean
  []
  [ComplexVectorProjectedError]
    type = MFEMComplexVectorL2Error
    variable = complex_vector_projected
    function_real = vector_mean
    function_imag = vector_mean_imag
  []
[]

[Executioner]
  type = MFEMSteady
  device = cpu
[]

[Outputs]
  csv = true
  file_base = OutputData/CoefficientProjection
[]
