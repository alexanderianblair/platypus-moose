# Free-Boundary Grad-Shafranov Equilibrium

## Summary

Solves the nonlinear Grad-Shafranov equation for the equilibrium of an axisymmetric tokamak plasma,
given the currents in its poloidal field coils and the profiles $p'(\psi)$ and $FF'(\psi)$. The
position, shape and total current of the plasma are results of the calculation.

## Description

The poloidal magnetic flux per radian $\psi = R A_\phi$ of an axisymmetric plasma satisfies the
Grad-Shafranov equation

\begin{equation}
\begin{split}
-\vec\nabla \cdot \left(\frac{1}{R} \vec\nabla \psi\right) = \mu_0 J_\phi
\,\,\,&\mathrm{on}\,\, \Omega \\
\psi = 0 \,\,\, &\mathrm{on}\,\, \Gamma_\mathrm{axis} \cup \Gamma_\mathrm{far}
\end{split}
\end{equation}

where $R$ and $z$ are the major radius and the height above the midplane, and the divergence and
gradient are those of the $(R, z)$ plane. The toroidal current density $J_\phi$ is prescribed in the
coils. In the plasma it is

\begin{equation}
J_\phi = R p'(\psi) + \frac{FF'(\psi)}{\mu_0 R}
\end{equation}

where $p$ is the plasma pressure, $F = R B_\phi$, and primes denote derivatives with respect to
$\psi$. The weak form is

\begin{equation}
\left(\frac{1}{R} \vec\nabla \psi, \vec\nabla v\right)_\Omega
- \left(\mu_0 R p'(\psi) + \frac{FF'(\psi)}{R}, v\right)_{\Omega_\mathrm{plasma}}
- (\mu_0 J_\phi, v)_{\Omega_\mathrm{coils}} = 0
\,\,\, \forall v \in V
\end{equation}

where $\psi, v \in H^1(\Omega)$ vanish on $\Gamma_\mathrm{axis} \cup \Gamma_\mathrm{far}$. The three
terms are added by [MFEMDiffusionKernel.md], [MFEMNLDomainLFKernel.md] and [MFEMDomainLFKernel.md].

### Profiles

This example uses

\begin{equation}
p'(\psi) = p'_0 \left(1 - \psi_N^\alpha\right),
\qquad
FF'(\psi) = FF'_0 \left(1 - \psi_N^\alpha\right),
\qquad
\psi_N = \frac{\psi_0 - \psi}{\psi_0 - \psi_b}
\end{equation}

with $\psi_N$ limited to between 0 and 1. The fluxes $\psi_0$ and $\psi_b$ at which $\psi_N$ is 0
and 1 are part of the profiles, and are inputs like $p'_0$, $FF'_0$ and $\alpha$. To use other
profiles, replace the functions `p_prime` and `FF_prime`, and their derivatives `dp_prime_dpsi` and
`dFF_prime_dpsi`, which are needed for the Jacobian.

Plasma current flows wherever $\psi > \psi_b$ in the `plasma` block of the mesh. The boundary of the
plasma is therefore found as part of the solution, and does not have to follow the mesh.

### Solution

The equation is solved with [MFEMNewtonNonlinearSolver.md]. The Jacobian is symmetric but
indefinite, since the plasma current increases with $\psi$, so the linear systems are solved with
[MFEMHypreGMRES.md] rather than the conjugate gradient method.

The equation has several solutions for the same coil currents and profiles, including one without a
plasma, and the initial condition determines which of them is found. The equilibrium sought is the
one in which the fluxes at the magnetic axis and the X-point are $\psi_0$ and $\psi_b$. The
postprocessor `psi_axis` should therefore be compared with $\psi_0$ when changing the inputs.
Starting from a plasma somewhat smaller than the final one finds this equilibrium more reliably than
starting from one that fills the plasma block.

### Geometry

The coil positions and currents are those of a spherical tokamak equilibrium calculated with
[Bluemira](https://github.com/Fusion-Power-Plant-Framework/bluemira), to whose toroidal current
density the profiles are fitted. The coils and the plasma are symmetric about the midplane, so only
the upper half is modeled. Doing so also excludes vertical displacements of the plasma, to which a
plasma this elongated is unstable.

| Coil | $R$ (m) | $z$ (m) | Current (MA) |
| - | - | - | - |
| 1 | 2.578 | 9.722 | 2.677 |
| 2 | 3.953 | 10.866 | -0.320 |
| 3 | 8.000 | 10.866 | 2.271 |
| 4 | 8.000 | 7.000 | -0.788 |
| 5 | 8.981 | 2.333 | -7.839 |

### Result

Newton's method converges in six iterations to a plasma bounded by an X-point. A separate
calculation that replaces the finite element discretization with the free-space Green's function of
the Grad-Shafranov operator gives nearly the same equilibrium:

| Quantity | This example | Green's function |
| - | - | - |
| Plasma current | 22.94 MA | 22.95 MA |
| Flux at the magnetic axis | 15.256 Wb/rad | 15.255 Wb/rad |
| Flux at the X-point | 1.273 Wb/rad | 1.274 Wb/rad |
| Magnetic axis position, $R$ | 5.17 m | 5.17 m |
| X-point position, $(R, z)$ | (3.75, 7.32) m | (3.75, 7.32) m |
| Plasma extent on the midplane, $R$ | 1.34 m to 7.03 m | 1.34 m to 7.03 m |

The poloidal magnetic field $\vec B = \vec\nabla \times (A_\phi \hat\phi)$ is calculated from
$A_\phi = \psi / R$ with [MFEMMeridionalCurlAux.md].

## Example Files

The mesh is generated first, by running

```
moose_test-opt -i tokamak_mesh.i --mesh-only
```

!listing test/tests/mfem/gradshafranov/tokamak_mesh.i

It is then read by the input file for the equilibrium calculation.

!listing test/tests/mfem/gradshafranov/free_boundary.i
