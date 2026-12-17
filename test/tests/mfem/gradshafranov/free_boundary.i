# Free-boundary Grad-Shafranov equilibrium of a spherical tokamak plasma, given the currents in its
# poloidal field coils and the profiles p'(psi) and FF'(psi), where p is the plasma pressure,
# F = R B_phi, and primes denote derivatives with respect to the poloidal flux per radian psi.
#
# The flux satisfies
#
#   ((1/R) grad psi, grad v) = (mu0 R p'(psi) + FF'(psi)/R, v)_plasma + (mu0 J_phi, v)_coils,
#
# which is solved for psi by Newton's method. The plasma occupies the region in which psi exceeds
# psi_b, the flux at which both profiles fall to zero. Its shape and total current are results.
#
# x is the major radius R and y the height z above the midplane. The coils and the plasma are
# symmetric about the midplane, so only z > 0 is modeled.

# Total current in each of the coils above the midplane (A)
I_1 = 2.677485e6
I_2 = -0.320000e6
I_3 = 2.270507e6
I_4 = -0.787515e6
I_5 = -7.839008e6

# Profiles p'(psi) = p_prime_0 (1 - psi_N^alpha) and FF'(psi) = FF_prime_0 (1 - psi_N^alpha), where
# psi_N = (psi_0 - psi) / (psi_0 - psi_b). They are fitted to the toroidal current density
# calculated by Bluemira for a plasma held by these coils, for which psi_0 and psi_b are the fluxes
# at the magnetic axis and the X-point (Wb/rad).
p_prime_0 = 3.137e5 # Pa/(Wb/rad)
FF_prime_0 = -1.5235 # T
alpha = 1.2
psi_0 = 15.256
psi_b = 1.2726
psi_width = ${fparse psi_0 - psi_b}

# Area of the plasma block in tokamak_mesh.i (m^2)
plasma_block_area = ${fparse 6.0 * 7.361}

mu0 = 1.25663706212e-6

[Mesh]
  type = MFEMFileMesh
  file = tokamak_mesh_in.e
[]

[Problem]
  type = MFEMProblem
[]

[FESpaces]
  [H1]
    type = MFEMScalarFESpace
    fec_type = H1
    fec_order = SECOND
  []
  [L2]
    type = MFEMScalarFESpace
    fec_type = L2
    fec_order = SECOND
  []
  [RT]
    type = MFEMVectorFESpace
    fec_type = RT
    fec_order = FIRST
  []
[]

[Variables]
  [psi]
    type = MFEMVariable
    fespace = H1
  []
[]

[AuxVariables]
  [J_phi]
    type = MFEMVariable
    fespace = L2
  []
  [A_phi]
    type = MFEMVariable
    fespace = H1
  []
  # Poloidal magnetic field
  [B]
    type = MFEMVariable
    fespace = RT
  []
[]

[ICs]
  # The equation has several solutions, one of them without a plasma, and the initial condition
  # selects which one Newton's method finds. The equilibrium sought is the one whose fluxes at the
  # magnetic axis and the X-point are psi_0 and psi_b. It is found from this elliptical plasma, which
  # is somewhat smaller than the final one, but may not be from one that is much smaller or larger.
  [psi]
    type = MFEMScalarIC
    variable = psi
    coefficient = psi_initial
  []
[]

[Functions]
  [psi_initial]
    type = ParsedFunction
    expression = 'max(0, ${psi_b} + ${psi_width} * (1 - ((x - 5) / 2)^2 - (y / 5)^2))'
  []
  [inv_r]
    type = ParsedFunction
    expression = '1 / x'
  []
  # Limited to the range of the profiles, over which it goes from 0 at psi_0 to 1 at psi_b
  [psi_N]
    type = MFEMParsedFunction
    expression = 'min(1, max(0, (${psi_0} - psi) / ${psi_width}))'
    symbol_names = 'psi'
    symbol_values = 'psi'
  []
  [p_prime]
    type = MFEMParsedFunction
    expression = '${p_prime_0} * (1 - psi_N^${alpha})'
    symbol_names = 'psi_N'
    symbol_values = 'psi_N'
  []
  [FF_prime]
    type = MFEMParsedFunction
    expression = '${FF_prime_0} * (1 - psi_N^${alpha})'
    symbol_names = 'psi_N'
    symbol_values = 'psi_N'
  []
  # Derivatives of the profiles with respect to psi
  [dp_prime_dpsi]
    type = MFEMParsedFunction
    expression = 'if(psi_N < 1, ${p_prime_0} * ${alpha} * psi_N^(${alpha} - 1) / ${psi_width}, 0)'
    symbol_names = 'psi_N'
    symbol_values = 'psi_N'
  []
  [dFF_prime_dpsi]
    type = MFEMParsedFunction
    expression = 'if(psi_N < 1, ${FF_prime_0} * ${alpha} * psi_N^(${alpha} - 1) / ${psi_width}, 0)'
    symbol_names = 'psi_N'
    symbol_values = 'psi_N'
  []
  # mu0 times the toroidal current density of the plasma, and its derivative with respect to psi
  [plasma_source]
    type = MFEMParsedFunction
    expression = '${mu0} * x * p_prime + FF_prime / x'
    symbol_names = 'p_prime FF_prime'
    symbol_values = 'p_prime FF_prime'
  []
  [dplasma_source_dpsi]
    type = MFEMParsedFunction
    expression = '${mu0} * x * dp_prime_dpsi + dFF_prime_dpsi / x'
    symbol_names = 'dp_prime_dpsi dFF_prime_dpsi'
    symbol_values = 'dp_prime_dpsi dFF_prime_dpsi'
  []
  [coil_source]
    type = MFEMParsedFunction
    expression = '${mu0} * current_density'
    symbol_names = 'current_density'
    symbol_values = 'current_density'
  []
  [J_plasma]
    type = MFEMParsedFunction
    expression = 'plasma_source / ${mu0}'
    symbol_names = 'plasma_source'
    symbol_values = 'plasma_source'
  []
  # Zero on the axis, where psi is also zero
  [psi_over_r]
    type = MFEMParsedFunction
    expression = 'if(x > 0, psi / x, 0)'
    symbol_names = 'psi'
    symbol_values = 'psi'
  []
[]

# The toroidal current density, which in each coil is its current over its cross-sectional area: four
# times the product of the half width and half height listed in tokamak_mesh.i. The plasma is confined
# to the plasma block, as psi also exceeds psi_b close to some of the coils.
[FunctorMaterials]
  [vacuum]
    type = MFEMGenericFunctorMaterial
    prop_names = current_density
    prop_values = 0
    block = vacuum
  []
  [plasma]
    type = MFEMGenericFunctorMaterial
    prop_names = current_density
    prop_values = J_plasma
    block = plasma
  []
  [coil_1]
    type = MFEMGenericFunctorMaterial
    prop_names = current_density
    prop_values = '${fparse I_1 / (4 * 0.135 * 0.336)}'
    block = coil_1
  []
  [coil_2]
    type = MFEMGenericFunctorMaterial
    prop_names = current_density
    prop_values = '${fparse I_2 / (4 * 0.185 * 0.235)}'
    block = coil_2
  []
  [coil_3]
    type = MFEMGenericFunctorMaterial
    prop_names = current_density
    prop_values = '${fparse I_3 / (4 * 0.185 * 0.286)}'
    block = coil_3
  []
  [coil_4]
    type = MFEMGenericFunctorMaterial
    prop_names = current_density
    prop_values = '${fparse I_4 / (4 * 0.135 * 0.361)}'
    block = coil_4
  []
  [coil_5]
    type = MFEMGenericFunctorMaterial
    prop_names = current_density
    prop_values = '${fparse I_5 / (4 * 0.185 * 0.336)}'
    block = coil_5
  []
[]

[Kernels]
  [flux]
    type = MFEMDiffusionKernel
    variable = psi
    coefficient = inv_r
  []
  [coils]
    type = MFEMDomainLFKernel
    variable = psi
    coefficient = coil_source
    block = 'coil_1 coil_2 coil_3 coil_4 coil_5'
  []
  [plasma]
    type = MFEMNLDomainLFKernel
    variable = psi
    f_coefficient = plasma_source
    df_du_coefficient = dplasma_source_dpsi
    block = plasma
  []
[]

# psi is zero on the axis by definition. The midplane is left with the natural condition of zero
# normal derivative, which imposes the up-down symmetry.
[BCs]
  [psi]
    type = MFEMScalarDirichletBC
    variable = psi
    boundary = 'axis far_field'
    coefficient = 0
  []
[]

[AuxKernels]
  [J_phi]
    type = MFEMScalarProjectionAux
    variable = J_phi
    coefficient = current_density
  []
  [A_phi]
    type = MFEMScalarProjectionAux
    variable = A_phi
    coefficient = psi_over_r
  []
  [B]
    type = MFEMMeridionalCurlAux
    variable = B
    source = A_phi
  []
[]

[VectorPostprocessors]
  [midplane]
    type = MFEMVariableLineValueSampler
    variables = psi
    start_point = '1.2 0 0'
    end_point = '7.2 0 0'
    num_points = 601
  []
[]

[Postprocessors]
  # Flux at the magnetic axis, the maximum of psi along the midplane
  [psi_axis]
    type = VectorPostprocessorReductionValue
    vectorpostprocessor = midplane
    vector_name = psi_0
    value_type = max
  []
  [J_phi_average]
    type = MFEMElementAverageValue
    variable = J_phi
    block = plasma
    outputs = none
  []
  # Total plasma current (A), half of which flows above the midplane
  [I_p]
    type = ParsedPostprocessor
    expression = '2 * ${plasma_block_area} * J_phi_average'
    pp_names = J_phi_average
  []
[]

[Solvers]
  [boomeramg]
    type = MFEMHypreBoomerAMG
    # Keeps the GMRES iteration count low on the elongated elements towards the far field
    strength_threshold = 0.5
    print_level = 0
  []
  # The Jacobian is symmetric but indefinite, as the plasma current increases with psi
  [gmres]
    type = MFEMHypreGMRES
    preconditioner = boomeramg
    l_tol = 1e-10
    l_max_its = 200
    kdim = 100
    print_level = 0
  []
  [newton]
    type = MFEMNewtonNonlinearSolver
    max_its = 20
    rel_tol = 1e-10
    print_level = 1
  []
[]

[Executioner]
  type = MFEMSteady
[]

[Outputs]
  [csv]
    type = CSV
    file_base = OutputData/FreeBoundary
    execute_on = TIMESTEP_END
  []
  [ParaViewDataCollection]
    type = MFEMParaViewDataCollection
    file_base = OutputData/FreeBoundary
    high_order_output = true
  []
[]
