# Checks the interpolation and the L2 projection of the products of vector fields made by
# MFEMInnerProductAux, MFEMCrossProductAux, MFEMComplexInnerProductAux and
# MFEMComplexExteriorProductAux onto piecewise constant spaces, together with the integrals and
# averages of MFEMElementIntegralVariablePostprocessor, MFEMElementAverageValue,
# MFEMComplexElementIntegralVariablePostprocessor and MFEMComplexElementAverageValue.
#
# The mesh is the beam [0,8]x[0,1]x[0,1] of eight unit hexahedra, element k spanning k <= x <= k+1.
# Interpolation takes the value of a product at the centre of each element, and the L2 projection
# its mean over the element: for x^2 these are (k+1/2)^2 and k^2 + k + 1/3, written below with
# k = floor(x), as the L2 errors are integrated at interior points. Every product is scaled by the
# coefficient 1 + y, whose mean and centre value are both 3/2. The sources are represented exactly
# by the linear L2 spaces, so each error reported is at roundoff.
#
# Over the whole beam, the integral of the complex inner product below, (x^2 + 1)(1 + y)/2, is
# 134, which the L2 projection preserves; interpolation gives the midpoint rule, 133.5. Its
# average is 134/8 = 16.75; over block 2, x >= 4, it integrates to 115 and averages 115/4 = 28.75.
# Without the factor of 1/2, the real inner product integrates to 268 and averages 33.5.
#
# The complex inner product u.w* = x - i x^2 has an imaginary part whose mean differs from its centre
# value, and its scale factor i/2 swaps the parts, so that the L2 projection of each part, and the
# scaling, are checked.

[Mesh]
  type = MFEMFileMesh
  file = ../mesh/beam-hex.mesh
[]

[Problem]
  type = MFEMProblem
  solve = false
[]

[FESpaces]
  [L2VectorFESpace]
    type = MFEMVectorFESpace
    fec_type = L2
    fec_order = FIRST
  []
  [L2FESpace]
    type = MFEMScalarFESpace
    fec_type = L2
    fec_order = CONSTANT
  []
  [L2ConstantVectorFESpace]
    type = MFEMVectorFESpace
    fec_type = L2
    fec_order = CONSTANT
  []
[]

# The real sources are set by initial conditions, as the real product auxkernels take them as
# coefficients, whose values are not ordered against the auxkernels setting them.
[Variables]
  [a] # (x, 1, 0)
    type = MFEMVariable
    fespace = L2VectorFESpace
  []
  [b] # (x, 0, 0)
    type = MFEMVariable
    fespace = L2VectorFESpace
  []
  [c] # (0, x, 1)
    type = MFEMVariable
    fespace = L2VectorFESpace
  []
[]

[AuxVariables]
  [u] # (x, 0, 0) + i (0, 1, 0)
    type = MFEMComplexVariable
    fespace = L2VectorFESpace
  []
  [v] # (0, x, 0) + i (0, 0, 1)
    type = MFEMComplexVariable
    fespace = L2VectorFESpace
  []
  [w] # (1, 0, 0) + i (x, 0, 0)
    type = MFEMComplexVariable
    fespace = L2VectorFESpace
  []
  [inner_interpolated]
    type = MFEMVariable
    fespace = L2FESpace
  []
  [inner_projected]
    type = MFEMVariable
    fespace = L2FESpace
  []
  [cross_interpolated]
    type = MFEMVariable
    fespace = L2ConstantVectorFESpace
  []
  [cross_projected]
    type = MFEMVariable
    fespace = L2ConstantVectorFESpace
  []
  [complex_inner_interpolated]
    type = MFEMComplexVariable
    fespace = L2FESpace
  []
  [complex_inner_projected]
    type = MFEMComplexVariable
    fespace = L2FESpace
  []
  [complex_inner_uw_projected]
    type = MFEMComplexVariable
    fespace = L2FESpace
  []
  [exterior_interpolated]
    type = MFEMComplexVariable
    fespace = L2ConstantVectorFESpace
  []
  [exterior_projected]
    type = MFEMComplexVariable
    fespace = L2ConstantVectorFESpace
  []
[]

[Functions]
  [a_function]
    type = ParsedVectorFunction
    expression_x = 'x'
    expression_y = '1'
    expression_z = '0'
  []
  [b_function]
    type = ParsedVectorFunction
    expression_x = 'x'
    expression_y = '0'
    expression_z = '0'
  []
  [c_function]
    type = ParsedVectorFunction
    expression_x = '0'
    expression_y = 'x'
    expression_z = '1'
  []
  [u_real_function]
    type = ParsedVectorFunction
    expression_x = 'x'
    expression_y = '0'
    expression_z = '0'
  []
  [u_imag_function]
    type = ParsedVectorFunction
    expression_x = '0'
    expression_y = '1'
    expression_z = '0'
  []
  [v_real_function]
    type = ParsedVectorFunction
    expression_x = '0'
    expression_y = 'x'
    expression_z = '0'
  []
  [v_imag_function]
    type = ParsedVectorFunction
    expression_x = '0'
    expression_y = '0'
    expression_z = '1'
  []
  [w_real_function]
    type = ParsedVectorFunction
    expression_x = '1'
    expression_y = '0'
    expression_z = '0'
  []
  [w_imag_function]
    type = ParsedVectorFunction
    expression_x = 'x'
    expression_y = '0'
    expression_z = '0'
  []
  [weight]
    type = ParsedFunction
    expression = '1 + y'
  []
  # a.a = x^2 + 1, scaled by 1 + y
  [inner_centre]
    type = ParsedFunction
    expression = '1.5 * ((floor(x) + 0.5)^2 + 1)'
  []
  [inner_mean]
    type = ParsedFunction
    expression = '1.5 * (floor(x)^2 + floor(x) + 1/3 + 1)'
  []
  # u.w* = x - i x^2, scaled by i (1 + y)/2
  [complex_inner_uw_real_mean]
    type = ParsedFunction
    expression = '0.75 * (floor(x)^2 + floor(x) + 1/3)'
  []
  [complex_inner_uw_imag_mean]
    type = ParsedFunction
    expression = '0.75 * (floor(x) + 0.5)'
  []
  # b x c = (0, -x, x^2), scaled by 1 + y
  [cross_centre]
    type = ParsedVectorFunction
    expression_x = '0'
    expression_y = '-1.5 * (floor(x) + 0.5)'
    expression_z = '1.5 * (floor(x) + 0.5)^2'
  []
  [cross_mean]
    type = ParsedVectorFunction
    expression_x = '0'
    expression_y = '-1.5 * (floor(x) + 0.5)'
    expression_z = '1.5 * (floor(x)^2 + floor(x) + 1/3)'
  []
  # u x v* = (1, 0, x^2) + i (0, x, 0), scaled by (1 + y)/2
  [exterior_real_centre]
    type = ParsedVectorFunction
    expression_x = '0.75'
    expression_y = '0'
    expression_z = '0.75 * (floor(x) + 0.5)^2'
  []
  [exterior_real_mean]
    type = ParsedVectorFunction
    expression_x = '0.75'
    expression_y = '0'
    expression_z = '0.75 * (floor(x)^2 + floor(x) + 1/3)'
  []
  [exterior_imag]
    type = ParsedVectorFunction
    expression_x = '0'
    expression_y = '0.75 * (floor(x) + 0.5)'
    expression_z = '0'
  []
[]

[ICs]
  [a_ic]
    type = MFEMVectorIC
    variable = a
    vector_coefficient = a_function
  []
  [b_ic]
    type = MFEMVectorIC
    variable = b
    vector_coefficient = b_function
  []
  [c_ic]
    type = MFEMVectorIC
    variable = c
    vector_coefficient = c_function
  []
[]

[AuxKernels]
  [set_u]
    type = MFEMComplexVectorProjectionAux
    variable = u
    vector_coefficient_real = u_real_function
    vector_coefficient_imag = u_imag_function
  []
  [set_v]
    type = MFEMComplexVectorProjectionAux
    variable = v
    vector_coefficient_real = v_real_function
    vector_coefficient_imag = v_imag_function
  []
  [set_w]
    type = MFEMComplexVectorProjectionAux
    variable = w
    vector_coefficient_real = w_real_function
    vector_coefficient_imag = w_imag_function
  []
  [inner_interpolate]
    type = MFEMInnerProductAux
    variable = inner_interpolated
    first_source_vec = a
    second_source_vec = a
    coefficient = weight
  []
  [inner_project]
    type = MFEMInnerProductAux
    variable = inner_projected
    first_source_vec = a
    second_source_vec = a
    coefficient = weight
    projection = l2
  []
  [cross_interpolate]
    type = MFEMCrossProductAux
    variable = cross_interpolated
    first_source_vec = b
    second_source_vec = c
    coefficient = weight
  []
  [cross_project]
    type = MFEMCrossProductAux
    variable = cross_projected
    first_source_vec = b
    second_source_vec = c
    coefficient = weight
    projection = l2
  []
  [complex_inner_interpolate]
    type = MFEMComplexInnerProductAux
    variable = complex_inner_interpolated
    first_source_vec = u
    second_source_vec = u
    coefficient = weight
    scale_factor_real = 0.5
  []
  [complex_inner_project]
    type = MFEMComplexInnerProductAux
    variable = complex_inner_projected
    first_source_vec = u
    second_source_vec = u
    coefficient = weight
    scale_factor_real = 0.5
    projection = l2
  []
  [complex_inner_uw_project]
    type = MFEMComplexInnerProductAux
    variable = complex_inner_uw_projected
    first_source_vec = u
    second_source_vec = w
    coefficient = weight
    scale_factor_real = 0
    scale_factor_imag = 0.5
    projection = l2
  []
  [exterior_interpolate]
    type = MFEMComplexExteriorProductAux
    variable = exterior_interpolated
    first_source_vec = u
    second_source_vec = v
    coefficient = weight
    scale_factor_real = 0.5
  []
  [exterior_project]
    type = MFEMComplexExteriorProductAux
    variable = exterior_projected
    first_source_vec = u
    second_source_vec = v
    coefficient = weight
    scale_factor_real = 0.5
    projection = l2
  []
[]

[Postprocessors]
  [InnerInterpolatedError]
    type = MFEML2Error
    variable = inner_interpolated
    function = inner_centre
  []
  [InnerProjectedError]
    type = MFEML2Error
    variable = inner_projected
    function = inner_mean
  []
  [CrossInterpolatedError]
    type = MFEMVectorL2Error
    variable = cross_interpolated
    function = cross_centre
  []
  [CrossProjectedError]
    type = MFEMVectorL2Error
    variable = cross_projected
    function = cross_mean
  []
  [ComplexInnerUWProjectedError]
    type = MFEMComplexL2Error
    variable = complex_inner_uw_projected
    function_real = complex_inner_uw_real_mean
    function_imag = complex_inner_uw_imag_mean
  []
  [ExteriorInterpolatedError]
    type = MFEMComplexVectorL2Error
    variable = exterior_interpolated
    function_real = exterior_real_centre
    function_imag = exterior_imag
  []
  [ExteriorProjectedError]
    type = MFEMComplexVectorL2Error
    variable = exterior_projected
    function_real = exterior_real_mean
    function_imag = exterior_imag
  []
  [InnerProjectedIntegral] # 268
    type = MFEMElementIntegralVariablePostprocessor
    variable = inner_projected
  []
  [InnerProjectedAverage] # 33.5
    type = MFEMElementAverageValue
    variable = inner_projected
  []
  [ComplexInnerInterpolatedIntegral] # 133.5
    type = MFEMComplexElementIntegralVariablePostprocessor
    variable = complex_inner_interpolated
  []
  [ComplexInnerProjectedIntegral] # 134
    type = MFEMComplexElementIntegralVariablePostprocessor
    variable = complex_inner_projected
  []
  [ComplexInnerProjectedImagIntegral] # 0
    type = MFEMComplexElementIntegralVariablePostprocessor
    variable = complex_inner_projected
    part = imag
  []
  [ComplexInnerProjectedAverage] # 16.75
    type = MFEMComplexElementAverageValue
    variable = complex_inner_projected
  []
  [ComplexInnerProjectedBlockAverage] # 28.75
    type = MFEMComplexElementAverageValue
    variable = complex_inner_projected
    block = 2
  []
[]

[Executioner]
  type = MFEMSteady
  device = cpu
[]

[Outputs]
  csv = true
  file_base = OutputData/ProductProjection
[]
