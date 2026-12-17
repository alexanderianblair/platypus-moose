# MFEMNLDomainLFKernel

!if! function=hasCapability('mfem')

## Overview

Adds the domain integrator for integrating the nonlinear form

!equation
-(f(u), v)_\Omega \,\,\, \forall v \in V

where $u, v \in H^1$ and $f(u)$ is a scalar nonlinear forcing coefficient that may depend on the
trial variable $u$.

This term arises from the weak form of the nonlinear forcing term $f(u)$ on the right hand side of
an equation. It has the same sign as [MFEMDomainLFKernel.md], which can be used instead when the
forcing term does not depend on $u$.

The derivative $\mathrm{d}f/\mathrm{d}u$ is used to form the Jacobian, and is set with the parameter
[!param](/Kernels/MFEMNLDomainLFKernel/df_du_coefficient).

## Example Input File Syntax

!listing mfem/nonlinear/nldomainlf.i block=Functions Kernels

!syntax parameters /Kernels/MFEMNLDomainLFKernel

!syntax inputs /Kernels/MFEMNLDomainLFKernel

!syntax children /Kernels/MFEMNLDomainLFKernel

!if-end!

!else
!include mfem/mfem_warning.md
