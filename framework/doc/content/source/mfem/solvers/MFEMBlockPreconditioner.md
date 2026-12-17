# MFEMBlockPreconditioner

!if! function=hasCapability('mfem')

## Overview

Preconditioner for equation systems of several variables that applies a separate solver to each. This
allows each variable to use a solver suited to its finite element space, such as
[MFEMHypreAMS.md] for a variable in $H(\mathrm{curl})$ and [MFEMHypreBoomerAMG.md] for one in $H^1$,
where no single solver would be effective for the whole system.

The variables are listed in [!param](/Solvers/MFEMBlockPreconditioner/variables), and the solver for
each in [!param](/Solvers/MFEMBlockPreconditioner/block_solvers). For an equation system with blocks
$\mathbf{A}_{ij}$, the [!param](/Solvers/MFEMBlockPreconditioner/structure) of the preconditioner may
be

- `diagonal`, which finds $\vec{y}_i = \hat{\mathbf{A}}_{ii}^{-1} \vec{x}_i$ for each variable, or
- `lower_triangular`, which finds
  $\vec{y}_i = \hat{\mathbf{A}}_{ii}^{-1} \left(\vec{x}_i - \sum_{j<i} \mathbf{A}_{ij} \vec{y}_j\right)$
  for each variable in the order they are listed.

where $\hat{\mathbf{A}}_{ii}^{-1}$ is the action of the solver for variable $i$. The latter accounts
for the couplings of each variable to those listed before it, so variables should be listed before
those they have the strongest influence on.

This preconditioner must be used with a solver that only needs the action of the equation system:
[MFEMGMRESSolver.md], or [MFEMCGSolver.md] if the equation system and preconditioner are symmetric and
positive definite. The blocks of the equation system are then not merged into a single matrix.
Iterative solvers with a relative tolerance make the preconditioner vary between applications, so are
not suitable as block solvers.

## Example Input File Syntax

!listing mfem/nonlinear/nl_electrothermal.i block=/Solvers

!syntax parameters /Solvers/MFEMBlockPreconditioner

!syntax inputs /Solvers/MFEMBlockPreconditioner

!syntax children /Solvers/MFEMBlockPreconditioner

!if-end!

!else
!include mfem/mfem_warning.md
