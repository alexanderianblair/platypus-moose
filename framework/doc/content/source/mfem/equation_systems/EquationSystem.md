# EquationSystem

!if! function=hasCapability('mfem')

The EquationSystem is responsible for defining and assembling the weak form of the PDE into an
[`mfem::Operator`](https://docs.mfem.org/html/classmfem_1_1Operator.html) used to solve an iteration
of the FE problem. This operator is passed to a linear or nonlinear solver as appropriate in a
[ProblemOperator.md], which handles the update of the
state of all variables (including any required nonlinear iterations).

!equation
{\left(\mathcal{L}(u), v\right)_{\Omega}=\left(f,v\right)_{\Omega}\,\,\,\forall v \in V}

Discretizing the trial variable $u$ by $u\approx u_h = \sum_i u_i \phi_i(\vec x)$,
and approximating the test space $V$ by a finite dimensional subspace spanned by
the basis $\{\varphi_i\}$, the weak form becomes

!equation
{\sum_{j}u_j\left(\mathcal{L}(\phi_j),\varphi_i\right)_{\Omega}=\left(f,\varphi_i\right)_{\Omega}}

after variation over the test variable $v$. This can be expressed in matrix form by
defining $A_{ij} = \left(\mathcal{L}(\phi_j), \varphi_i\right)_{\Omega}$ and
${b_i=\left(f,\varphi_i\right)_{\Omega}}$.

!equation
{\sum_j A_{ij} u_j = b_i}

[MFEMKernels](source/mfem/kernels/MFEMKernel.md) contribute domain integrators to the weak form, and
[MFEMIntegratedBCs](source/mfem/bcs/MFEMIntegratedBC.md) contribute boundary integrators to the weak
form. [`mfem::BilinearFormIntegrators`](https://mfem.org/bilininteg/) add contributions to
$A_{ij}(\varphi_i, \phi_j)$ and [`mfem::LinearFormIntegrators`](https://mfem.org/lininteg/) add
contributions to $b_i(\varphi_i)$ when assembled.

[MFEMKernels](source/mfem/kernels/MFEMKernel.md) can also contribute to domain integrators for
non-linear actions. This allows to form the residual $\mathcal{L}(u)$ for non-linear Newton's
method as shown below

!equation
{\mathbf{J}\left(\vec{u}_n\right) \delta \vec{u}_{n+1}=-\vec{R}\left(\vec{u}_n\right)}

!equation
{\vec{u}_{n+1}=\vec{u}_n+\delta \vec{u}_{n+1}}

where $\mathbf{J}$ is the Jacobian, and $\delta \vec{u}$ is the incremental solution.

## Systems of several variables

An equation system of several variables has one residual block $\vec{R}_i$ for each test variable and
one Jacobian block $\mathbf{J}_{ij} = \partial \vec{R}_i / \partial \vec{u}_j$ for each pair of test and
trial variables. The terms that kernels and integrated boundary conditions add to the weak form of
test variable $i$ are supplied by the following methods of `MFEMWeakFormTerm`, the interface they
share, each of which returns an MFEM integrator. The object that created an integrator adds it to
each form it belongs to, on the subdomains, boundaries or faces the object acts on.

| Method | Term | Contribution to the Jacobian |
| - | - | - |
| `createLFIntegrator()` | Source on the RHS | None, unless its coefficients depend on the solution |
| `createBFIntegrator()` | Linear in the trial variable $j$ | $\mathbf{J}_{ij}$ |
| `createNLIntegrator()` | Nonlinear in the test variable $i$ | $\mathbf{J}_{ii}$, from the gradient of the integrator |

The integrator of `createNLIntegrator()` is evaluated at each iterate. Those of `createLFIntegrator()`
and `createBFIntegrator()` are assembled once per solve, unless `hasSolutionDependentCoefficients()`
returns true, in which case they are re-assembled at each iterate. A term whose coefficients depend on
the solution must therefore set this flag, as otherwise its coefficients would be fixed at the values
they had before the solve. Terms that act on time derivatives and those of DG kernels cannot
currently have solution-dependent coefficients.

The Jacobian of terms with solution-dependent coefficients is supplied by `createJacobianIntegrator()`
with respect to the test variable $i$, and by `createOffDiagJacobianIntegrator(jvar_name)` with
respect to each other trial variable $j$, following the conventions of `computeQpJacobian()` and
`computeQpOffDiagJacobian()` in MOOSE kernels. Their integrators give the derivative of the residual,
the LHS minus the RHS, so the derivative of a source from `createLFIntegrator()` has the opposite sign
to it. With respect to the trial variable of `createBFIntegrator()`, the Jacobian includes that term
with its coefficients held fixed, which allows the whole derivative to be assembled in one pass; if
the Jacobian method returns nullptr, the equation system uses that term alone. The derivatives of the
coefficients affect only the rate at which Newton's method converges, not the solution it converges
to. They should be evaluated with the same quadrature rule as the term they are the derivative of,
which `Moose::MFEM::CustomRuleIntegrator` allows.

The linear operator and Jacobian are merged into a single matrix unless the solver acts on each of
their blocks separately, as [MFEMBlockPreconditioner.md] does.

!if-end!

!else
!include mfem/mfem_warning.md
