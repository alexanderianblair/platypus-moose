# MFEMNLDiffusionKernel

!if! function=hasCapability('mfem')

## Overview

Adds the domain integrator for integrating the non-linear form

!equation
(k(u)\vec\nabla u, \vec\nabla v)_\Omega \,\,\, \forall v \in V

where $u, v \in H^1$ and $k(u)$ is a scalar non-linear diffusivity coefficient that may depend on
the trial variable $u$.

The above terms arises from the weak form of the non-linear operator

!equation
- \vec\nabla \cdot \left( k(u) \vec\nabla u \right)

The diffusivity may also depend on other scalar variables $c_i$. If a $c_i$ is solved for in the same
equation system as $u$, listing it in [!param](/Kernels/MFEMNLDiffusionKernel/coupled_variables) and
$\partial k / \partial c_i$ in
[!param](/Kernels/MFEMNLDiffusionKernel/dk_dcoupled_coefficients) includes the off-diagonal
contribution to the Jacobian

!equation
\left(\frac{\partial k}{\partial c_i} \delta c_i \vec\nabla u, \vec\nabla v\right)_\Omega

## Example Input File Syntax

!listing mfem/nonlinear/nldiffusion_common.i block=/Kernels

Two variables whose diffusivities depend on each other can be solved for in one equation system:

!listing mfem/nonlinear/nlmixeddiffusion.i block=/Kernels

!syntax parameters /Kernels/MFEMNLDiffusionKernel

!syntax inputs /Kernels/MFEMNLDiffusionKernel

!syntax children /Kernels/MFEMNLDiffusionKernel

!if-end!

!else
!include mfem/mfem_warning.md
