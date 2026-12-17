# Nonlinear forcing term with a manufactured solution. u = 1 / (1 + x) satisfies
#
#   -div(grad u) = -2 u^3.

[Mesh]
  type = MFEMFileMesh
  file = ../mesh/square_quad9.e
[]

[Problem]
  type = MFEMProblem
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
    type = MFEMVariable
    fespace = H1FESpace
  []
[]

[ICs]
  # Differs from the solution in the interior of the domain
  [u]
    type = MFEMScalarIC
    variable = u
    coefficient = initial
  []
[]

[Functions]
  [exact]
    type = ParsedFunction
    expression = '1 / (1 + x)'
  []
  [initial]
    type = ParsedFunction
    expression = '1 + x * y'
  []
  [f]
    type = MFEMParsedFunction
    expression = '-2 * u^3'
    symbol_names = 'u'
    symbol_values = 'u'
  []
  [df_du]
    type = MFEMParsedFunction
    expression = '-6 * u^2'
    symbol_names = 'u'
    symbol_values = 'u'
  []
[]

[Kernels]
  [diffusion]
    type = MFEMDiffusionKernel
    variable = u
  []
  [forcing]
    type = MFEMNLDomainLFKernel
    variable = u
    f_coefficient = f
    df_du_coefficient = df_du
  []
[]

[BCs]
  [exact]
    type = MFEMScalarDirichletBC
    variable = u
    coefficient = exact
  []
[]

[Postprocessors]
  [error]
    type = MFEML2Error
    variable = u
    function = exact
  []
[]

[Solvers]
  active = 'boomeramg cg newton'
  [boomeramg]
    type = MFEMHypreBoomerAMG
  []
  [cg]
    type = MFEMHyprePCG
    preconditioner = boomeramg
    l_tol = 1e-10
  []
  [newton]
    type = MFEMNewtonNonlinearSolver
    max_its = 10
    rel_tol = 1e-10
    print_level = 1
  []
  [petsc]
    type = MFEMPetscNonlinearSolver
    max_its = 10
    rel_tol = 1e-10
  []
[]

[Executioner]
  type = MFEMSteady
  device = cpu
[]

[Outputs]
  csv = true
  execute_on = TIMESTEP_END
[]
