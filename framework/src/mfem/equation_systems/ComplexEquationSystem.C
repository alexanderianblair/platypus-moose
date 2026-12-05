//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "ComplexEquationSystem.h"
#include "CoefficientManager.h"
#include "MFEMScalarVariableUtils.h"
#include "libmesh/int_range.h"

namespace Moose::MFEM
{

void
ComplexEquationSystem::Init(GridFunctions & gridfunctions,
                            ComplexGridFunctions & cmplx_gridfunctions,
                            mfem::AssemblyLevel assembly_level)
{
  _assembly_level = assembly_level;

  if (gridfunctions.size())
    mooseError("Mixing real and complex variables is currently not supported.");

  for (auto & test_var_name : _test_var_names)
  {
    if (!cmplx_gridfunctions.Has(test_var_name))
    {
      mooseError("MFEM complex variable ",
                 test_var_name,
                 " requested by equation system during initialization was "
                 "not found in gridfunctions");
    }
    // Store pointers to test FESpaces
    _test_pfespaces.push_back(cmplx_gridfunctions.Get(test_var_name)->ParFESpace());
    // Create auxiliary gridfunctions for storing essential constraints from Dirichlet conditions
    _cmplx_var_ess_constraints.emplace_back(std::make_unique<mfem::ParComplexGridFunction>(
        cmplx_gridfunctions.Get(test_var_name)->ParFESpace()));
  }

  // Store pointers to FESpaces of all coupled variables
  for (auto & coupled_var_name : _coupled_var_names)
    _coupled_pfespaces.push_back(cmplx_gridfunctions.Get(coupled_var_name)->ParFESpace());

  // Extract which coupled variables are to be trivially eliminated and which are trial variables
  SetTrialVariableNames();
  CheckConstrainedVariablesAreTrialVariables(_cmplx_essential_bc_map);
  CheckConstrainedVariablesAreTrialVariables(_cmplx_essential_constraint_map);
  CheckScalarCouplings();

  // Store pointers to coupled variable ComplexGridFunctions that are to be eliminated prior to
  // forming the jacobian
  for (auto & eliminated_var_name : _eliminated_var_names)
    _cmplx_eliminated_variables.Register(eliminated_var_name,
                                         cmplx_gridfunctions.GetShared(eliminated_var_name));

  // Get a reference to the complex GridFunctions
  _complex_gfuncs = &cmplx_gridfunctions;
}

void
ComplexEquationSystem::BuildLinearForms()
{
  // Register linear forms
  for (const auto i : index_range(_test_var_names))
  {
    auto test_var_name = _test_var_names.at(i);
    _clfs.Register(test_var_name,
                   std::make_shared<mfem::ParComplexLinearForm>(_test_pfespaces.at(i)));
    _clfs.GetRef(test_var_name) = 0.0;
  }

  for (auto & test_var_name : _test_var_names)
  {
    // Apply kernels
    auto clf = _clfs.GetShared(test_var_name);
    ApplyDomainLFIntegrators(test_var_name, clf, _cmplx_kernels_map);
    ApplyBoundaryLFIntegrators(test_var_name, clf, _cmplx_integrated_bc_map);
    clf->Assemble();
  }

  // Apply essential constraints on strongly constrained DoFs
  ApplyEssentialConstraints();

  // Eliminate trivially eliminated variables by subtracting contributions from linear forms
  EliminateCoupledVariables();
}

void
ComplexEquationSystem::BuildBilinearForms()
{
  // Register bilinear forms
  for (const auto i : index_range(_test_var_names))
  {
    auto test_var_name = _test_var_names.at(i);
    _slfs.Register(test_var_name,
                   std::make_shared<mfem::ParSesquilinearForm>(_test_pfespaces.at(i)));

    // Apply kernels
    auto slf = _slfs.GetShared(test_var_name);
    slf->SetAssemblyLevel(_assembly_level);
    ApplyBoundaryBLFIntegrators<mfem::ParSesquilinearForm>(
        test_var_name, test_var_name, slf, _cmplx_integrated_bc_map);
    ApplyDomainBLFIntegrators<mfem::ParSesquilinearForm>(
        test_var_name, test_var_name, slf, _cmplx_kernels_map);
    // Assemble
    slf->Assemble();
    slf->Finalize();
  }
}

void
ComplexEquationSystem::BuildMixedBilinearForms()
{
  // Register mixed sesquilinear forms. Note that not all combinations may
  // have a kernel.

  // Create mslf for each test/coupled variable pair with an added kernel.
  // Mixed sesquilinear forms with coupled variables that are not trial variables are
  // associated with contributions from eliminated variables.
  for (const auto i : index_range(_test_var_names))
  {
    auto test_var_name = _test_var_names.at(i);
    auto test_mslfs =
        std::make_shared<Moose::MFEM::NamedFieldsMap<mfem::ParMixedSesquilinearForm>>();
    for (const auto j : index_range(_coupled_var_names))
    {
      const auto & coupled_var_name = _coupled_var_names.at(j);
      auto mslf = std::make_shared<mfem::ParMixedSesquilinearForm>(_coupled_pfespaces.at(j),
                                                                   _test_pfespaces.at(i));
      // Register MixedSesquilinearForm if kernels exist for it, and assemble
      // kernels
      if (_cmplx_kernels_map.Has(test_var_name) &&
          _cmplx_kernels_map.Get(test_var_name)->Has(coupled_var_name) &&
          test_var_name != coupled_var_name)
      {
        mslf->SetAssemblyLevel(_assembly_level);
        // Apply all mixed kernels with this test/trial pair
        ApplyDomainBLFIntegrators<mfem::ParMixedSesquilinearForm>(
            coupled_var_name, test_var_name, mslf, _cmplx_kernels_map);
        // Assemble mixed bilinear forms
        mslf->Assemble();
        mslf->Finalize();
        // Register mixed bilinear forms associated with a single trial variable
        // for the current test variable
        test_mslfs->Register(coupled_var_name, mslf);
      }
    }
    // Register all mixed bilinear form sets associated with a single test
    // variable
    _mslfs.Register(test_var_name, test_mslfs);
  }
}

void
ComplexEquationSystem::ApplyComplexEssentialConstraint(const std::string & var_name,
                                                       mfem::ParComplexGridFunction & trial_gf,
                                                       mfem::Array<int> & global_bdr_markers,
                                                       mfem::Array<int> & global_ess_tdofs)
{
  // A mesh without boundary elements, such as a periodic one, has no boundary attributes
  const auto & bdr_attributes = trial_gf.ParFESpace()->GetParMesh()->bdr_attributes;
  global_bdr_markers.SetSize(bdr_attributes.Size() ? bdr_attributes.Max() : 0, 0);
  global_ess_tdofs.SetSize(0);
  if (_cmplx_essential_bc_map.Has(var_name))
    for (auto & bc : _cmplx_essential_bc_map.GetRef(var_name))
    {
      // Set constrained DoFs values on essential boundaries
      bc->ApplyBC(trial_gf);
      // Fetch marker array labelling essential boundaries of current BC
      mfem::Array<int> ess_bdrs(bc->getBoundaryMarkers());
      // Add these boundary markers to the set of markers labelling all essential boundaries
      for (const auto i : make_range(ess_bdrs.Size()))
        global_bdr_markers[i] |= ess_bdrs[i];

      // Append to the global list so we can detect duplicate essential true DoFs below
      mfem::Array<int> ess_tdofs;
      trial_gf.ParFESpace()->GetEssentialTrueDofs(ess_bdrs, ess_tdofs);
      global_ess_tdofs.Append(ess_tdofs);
    }

  // Set constrained DoF values and append the constrained tdofs. The constraints on a variable act
  // on disjoint sets of subdomains and we error below if any one DoF is constrained more than once,
  // so they may be applied in any order.
  if (_cmplx_essential_constraint_map.Has(var_name))
    for (auto & constraint : _cmplx_essential_constraint_map.GetRef(var_name))
      constraint->ApplyConstraint(trial_gf, global_ess_tdofs);

  // We do not allow users to constrain the same DoFs more than once.
  // mfem::Array::Unique only drops *consecutive* duplicates, so the list must be sorted first.
  const int num_ess_tdofs = global_ess_tdofs.Size();
  global_ess_tdofs.Sort();
  global_ess_tdofs.Unique();
  if (global_ess_tdofs.Size() != num_ess_tdofs)
    mooseError("Duplicate essential true degrees of freedom for variable '",
               var_name,
               "'. Check for overlapping essential constraints or boundary conditions.");
}

void
ComplexEquationSystem::ApplyEssentialConstraints()
{
  _ess_tdof_lists.resize(_trial_var_names.size());
  _ess_bdr_markers.resize(_trial_var_names.size());
  for (const auto i : index_range(_trial_var_names))
  {
    const auto & trial_var_name = _trial_var_names.at(i);
    mfem::ParComplexGridFunction & trial_gf = *_cmplx_var_ess_constraints.at(i);

    // Make sure we update the size, if this mesh has changed recently for instance
    trial_gf.Update();

    // Initial guess for iterative solvers (initial condition or the previous time step solution)
    cast_ref<mfem::Vector &>(trial_gf) = _complex_gfuncs->GetRef(trial_var_name);

    // Set strongly constrained DoFs of trial_gf and set essential bdr markers
    ApplyComplexEssentialConstraint(
        trial_var_name, trial_gf, _ess_bdr_markers.at(i), _ess_tdof_lists.at(i));
  }
}

void
ComplexEquationSystem::AddComplexKernel(std::shared_ptr<MFEMComplexKernel> kernel)
{
  const auto & trial_var_name = kernel->getTrialVariableName();
  const auto & test_var_name = kernel->getTestVariableName();
  AddCoupledVariableNameIfMissing(trial_var_name);
  AddTestVariableNameIfMissing(test_var_name);
  // Register new complex kernels map if not present for the test variable
  if (!_cmplx_kernels_map.Has(test_var_name))
  {
    auto kernel_field_map =
        std::make_shared<NamedFieldsMap<std::vector<std::shared_ptr<MFEMComplexKernel>>>>();
    _cmplx_kernels_map.Register(test_var_name, std::move(kernel_field_map));
  }
  // Register new complex kernels map if not present for the test/trial variable pair
  if (!_cmplx_kernels_map.Get(test_var_name)->Has(trial_var_name))
  {
    auto kernels = std::make_shared<std::vector<std::shared_ptr<MFEMComplexKernel>>>();
    _cmplx_kernels_map.Get(test_var_name)->Register(trial_var_name, std::move(kernels));
  }
  _cmplx_kernels_map.GetRef(test_var_name).Get(trial_var_name)->push_back(std::move(kernel));
}

void
ComplexEquationSystem::AddComplexIntegratedBC(std::shared_ptr<MFEMComplexIntegratedBC> bc)
{
  const auto & trial_var_name = bc->getTrialVariableName();
  const auto & test_var_name = bc->getTestVariableName();
  AddCoupledVariableNameIfMissing(trial_var_name);
  AddTestVariableNameIfMissing(test_var_name);
  // Register new complex integrated bc map if not present for the test variable
  if (!_cmplx_integrated_bc_map.Has(test_var_name))
  {
    auto integrated_bc_field_map =
        std::make_shared<NamedFieldsMap<std::vector<std::shared_ptr<MFEMComplexIntegratedBC>>>>();
    _cmplx_integrated_bc_map.Register(test_var_name, std::move(integrated_bc_field_map));
  }
  // Register new complex integrated bc map if not present for the test/trial variable pair
  if (!_cmplx_integrated_bc_map.Get(test_var_name)->Has(trial_var_name))
  {
    auto bcs = std::make_shared<std::vector<std::shared_ptr<MFEMComplexIntegratedBC>>>();
    _cmplx_integrated_bc_map.Get(test_var_name)->Register(trial_var_name, std::move(bcs));
  }
  _cmplx_integrated_bc_map.GetRef(test_var_name).Get(trial_var_name)->push_back(std::move(bc));
}

void
ComplexEquationSystem::AddComplexEssentialBCs(std::shared_ptr<MFEMComplexEssentialBC> bc)
{
  // Essential BCs act on a trial gridfunction and are applied while iterating the
  // trial variables, so they are keyed by trial variable name. The variable's
  // equation is established by its kernels; a BC does not create one, and Init
  // checks that one exists.
  const auto & trial_var_name = bc->getTrialVariableName();
  // Register new complex essential bc map if not present for the trial variable
  if (!_cmplx_essential_bc_map.Has(trial_var_name))
  {
    auto bcs = std::make_shared<std::vector<std::shared_ptr<MFEMComplexEssentialBC>>>();
    _cmplx_essential_bc_map.Register(trial_var_name, std::move(bcs));
  }
  _cmplx_essential_bc_map.GetRef(trial_var_name).push_back(std::move(bc));
}

void
ComplexEquationSystem::AddComplexEssentialConstraint(
    std::shared_ptr<MFEMComplexEssentialConstraint> constraint)
{
  const auto & trial_var_name = constraint->getTrialVariableName();
  // Register new complex essential constraint map if not present for the trial variable
  if (!_cmplx_essential_constraint_map.Has(trial_var_name))
  {
    auto constraints =
        std::make_shared<std::vector<std::shared_ptr<MFEMComplexEssentialConstraint>>>();
    _cmplx_essential_constraint_map.Register(trial_var_name, std::move(constraints));
  }
  auto & constraints = _cmplx_essential_constraint_map.GetRef(trial_var_name);
  for (const auto & other : constraints)
    constraint->checkDisjointSubdomains(*other);
  constraints.push_back(std::move(constraint));
}

void
ComplexEquationSystem::AddScalarKernel(std::shared_ptr<MFEMScalarKernel> kernel)
{
  auto complex_kernel = std::dynamic_pointer_cast<MFEMComplexScalarKernel>(kernel);
  if (!complex_kernel)
    mooseError("Scalar kernel '",
               kernel->name(),
               "' acts on a complex scalar variable, so must be an MFEMComplexScalarKernel holding "
               "scalar kernels for the real and imaginary parts.");
  const auto & test_var_name = complex_kernel->getTestVariableName();
  const auto & trial_var_name = complex_kernel->getTrialVariableName();
  RegisterScalarKernelVariables(*complex_kernel, trial_var_name);
  AddToNestedMap(
      _cmplx_scalar_kernels_map, test_var_name, trial_var_name, std::move(complex_kernel));
}

void
ComplexEquationSystem::AddComplexScalarCouplingKernel(
    std::shared_ptr<MFEMComplexScalarCouplingKernel> kernel)
{
  // A coupling without components would count as acting on its scalar variable
  if (!kernel->_real_kernel && !kernel->_imag_kernel)
    mooseError("Kernel '", kernel->name(), "' has neither a RealComponent nor an ImagComponent.");
  const auto & test_var_name = kernel->getTestVariableName();
  const auto & trial_var_name = kernel->getTrialVariableName();
  RegisterScalarCouplingKernelVariables(test_var_name, trial_var_name, kernel->isScalarTest());
  AddToNestedMap(
      _cmplx_scalar_coupling_kernels_map, test_var_name, trial_var_name, std::move(kernel));
}

bool
ComplexEquationSystem::HasEssentialConstraints(const std::string & var_name) const
{
  return _cmplx_essential_constraint_map.Has(var_name);
}

void
ComplexEquationSystem::EliminateCoupledVariables()
{
  for (const auto & test_var_name : _test_var_names)
    for (const auto & eliminated_var_name : _eliminated_var_names)
      if (_mslfs.Has(test_var_name) && _mslfs.Get(test_var_name)->Has(eliminated_var_name) &&
          !VectorContainsName(_test_var_names, eliminated_var_name))
      {
        auto & mslf = *_mslfs.Get(test_var_name)->Get(eliminated_var_name);
        auto & clf = *_clfs.Get(test_var_name);
        const mfem::real_t scale = -1.0;
        const mfem::real_t conv =
            (mslf.GetConvention() == mfem::ComplexOperator::HERMITIAN) ? 1.0 : -1.0;

        // y += scale * (A_r + i * A_i) * (x_r + i * x_i)
        // and take the complex conjugate of the result if convention is BLOCK_SYMMETRIC
        mslf.real().AddMult(
            _cmplx_eliminated_variables.Get(eliminated_var_name)->real(), clf.real(), scale);
        mslf.real().AddMult(
            _cmplx_eliminated_variables.Get(eliminated_var_name)->imag(), clf.imag(), conv * scale);
        mslf.imag().AddMult(
            _cmplx_eliminated_variables.Get(eliminated_var_name)->imag(), clf.real(), -scale);
        mslf.imag().AddMult(
            _cmplx_eliminated_variables.Get(eliminated_var_name)->real(), clf.imag(), conv * scale);
        clf.SyncAlias();
      }
}

void
ComplexEquationSystem::FormSystemOperator(mfem::OperatorHandle & op,
                                          mfem::BlockVector & trueX,
                                          mfem::BlockVector & trueRHS)
{
  auto & test_var_name = _test_var_names.at(0);
  mfem::Vector aux_x, aux_rhs;
  mfem::OperatorPtr aux_a;

  auto slf = _slfs.Get(test_var_name);
  slf->FormLinearSystem(_ess_tdof_lists.at(0),
                        *_cmplx_var_ess_constraints.at(0),
                        *_clfs.Get(test_var_name),
                        aux_a,
                        aux_x,
                        aux_rhs,
                        /*copy_interior=*/true);

  trueX.GetBlock(0) = aux_x;
  trueRHS.GetBlock(0) = aux_rhs;
  trueX.SyncFromBlocks();
  trueRHS.SyncFromBlocks();

  op.Reset(aux_a.Ptr());
  aux_a.SetOperatorOwner(false);
}

void
ComplexEquationSystem::FormSystemMatrix(mfem::OperatorHandle & op,
                                        mfem::BlockVector & trueX,
                                        mfem::BlockVector & trueRHS)
{
  // Allocate block operator, with the blocks of scalar variables following those of fields
  DeleteHBlocks();
  _h_blocks.SetSize(_test_var_names.size() + _scalar_var_names.size(),
                    _trial_var_names.size() + _scalar_var_names.size());
  _h_blocks = nullptr;
  // Zero out RHS and sync memory
  trueRHS = 0.0;
  trueRHS.SyncToBlocks();

  for (const auto i : index_range(_test_var_names))
  {
    auto test_var_name = _test_var_names.at(i);

    for (const auto j : index_range(_trial_var_names))
    {
      auto trial_var_name = _trial_var_names.at(j);

      mfem::Vector aux_x, aux_rhs;
      mfem::ParComplexLinearForm aux_lf(_test_pfespaces.at(i));
      std::unique_ptr<mfem::OperatorHandle> aux_a = std::make_unique<mfem::OperatorHandle>();

      if (test_var_name == trial_var_name)
      {
        mooseAssert(i == j, "Trial and test variables must have the same ordering.");
        auto slf = _slfs.Get(test_var_name);
        slf->FormLinearSystem(_ess_tdof_lists.at(j),
                              *_cmplx_var_ess_constraints.at(j),
                              *_clfs.Get(test_var_name),
                              *aux_a,
                              aux_x,
                              aux_rhs,
                              /*copy_interior=*/true);
        trueX.GetBlock(i) = aux_x;
      }
      else if (_mslfs.Has(test_var_name) && _mslfs.Get(test_var_name)->Has(trial_var_name))
      {
        auto mslf = _mslfs.Get(test_var_name)->Get(trial_var_name);
        mslf->FormRectangularLinearSystem(_ess_tdof_lists.at(j),
                                          _ess_tdof_lists.at(i),
                                          *_cmplx_var_ess_constraints.at(j),
                                          aux_lf = 0.,
                                          *aux_a,
                                          aux_x,
                                          aux_rhs);
      }
      else
        continue;

      trueRHS.GetBlock(i) += aux_rhs;
      _h_blocks(i, j) = aux_a->As<mfem::ComplexHypreParMatrix>()->GetSystemMatrix();
    }
  }
  FormScalarBlocks(trueX, trueRHS);

  // Sync memory
  trueX.SyncFromBlocks();
  trueRHS.SyncFromBlocks();

  // Create monolithic matrix
  op.Reset(mfem::HypreParMatrixFromBlocks(_h_blocks));
}

void
ComplexEquationSystem::BuildScalarForms()
{
  _cmplx_scalar_coupling_lfs = NamedFieldsMap<NamedFieldsMap<mfem::ParComplexLinearForm>>();
  for (const auto & [test_var_name, trial_kernels_map] : _cmplx_scalar_coupling_kernels_map)
  {
    auto test_lfs = std::make_shared<NamedFieldsMap<mfem::ParComplexLinearForm>>();
    for (const auto & [trial_var_name, kernels] : *trial_kernels_map)
    {
      const auto & field_var_name =
          IsScalarVariable(test_var_name) ? trial_var_name : test_var_name;
      auto lf = std::make_shared<mfem::ParComplexLinearForm>(
          _complex_gfuncs->Get(field_var_name)->ParFESpace());
      for (const auto & kernel : *kernels)
      {
        auto * const integ_real = kernel->getRealLFIntegrator();
        auto * const integ_imag = kernel->getImagLFIntegrator();
        if (integ_real || integ_imag)
          kernel->isSubdomainRestricted()
              ? lf->AddDomainIntegrator(integ_real, integ_imag, kernel->getSubdomainMarkers())
              : lf->AddDomainIntegrator(integ_real, integ_imag);
      }
      lf->Assemble();
      test_lfs->Register(trial_var_name, std::move(lf));
    }
    _cmplx_scalar_coupling_lfs.Register(test_var_name, std::move(test_lfs));
  }

  const auto num_scalars = _scalar_var_names.size();
  _scalar_matrix.SetSize(num_scalars);
  _scalar_matrix = 0.0;
  _scalar_matrix_imag.SetSize(num_scalars);
  _scalar_matrix_imag = 0.0;
  _scalar_rhs.SetSize(num_scalars);
  _scalar_rhs = 0.0;
  _scalar_rhs_imag.SetSize(num_scalars);
  _scalar_rhs_imag = 0.0;
  for (const auto & [test_var_name, trial_kernels_map] : _cmplx_scalar_kernels_map)
  {
    const auto i = ScalarVarIndex(test_var_name);
    for (const auto & [trial_var_name, kernels] : *trial_kernels_map)
      for (const auto & kernel : *kernels)
      {
        if (kernel->isBilinear())
        {
          const auto j = ScalarVarIndex(trial_var_name);
          const auto value = kernel->computeComplexBilinearValue();
          _scalar_matrix(i, j) += value.real();
          _scalar_matrix_imag(i, j) += value.imag();
        }
        const auto rhs = kernel->computeComplexLinearValue();
        _scalar_rhs(i) += rhs.real();
        _scalar_rhs_imag(i) += rhs.imag();
      }
  }
}

namespace
{
/// Block of the real-valued system equivalent to a complex system, whose complex block has real
/// part @p real and imaginary part @p imag. It is in the default HERMITIAN convention, as are the
/// sesquilinear and complex linear forms of the system.
std::unique_ptr<mfem::HypreParMatrix>
ComplexSystemBlock(std::unique_ptr<mfem::HypreParMatrix> real,
                   std::unique_ptr<mfem::HypreParMatrix> imag)
{
  return std::unique_ptr<mfem::HypreParMatrix>(
      mfem::ComplexHypreParMatrix(real.get(), imag.get(), false, false).GetSystemMatrix());
}
}

void
ComplexEquationSystem::FormScalarBlocks(mfem::BlockVector & trueX, mfem::BlockVector & trueRHS)
{
  if (_scalar_var_names.empty())
    return;
  const auto num_fields = _trial_var_names.size();

  // Essential true DoFs of both parts of each field, whose true DoFs on each rank are those of
  // the real part followed by those of the imaginary part
  std::vector<mfem::Array<int>> ess_tdof_lists(num_fields);
  for (const auto j : make_range(num_fields))
  {
    const auto num_ess_tdofs = _ess_tdof_lists[j].Size();
    const auto * const ess_tdofs = _ess_tdof_lists[j].HostRead();
    const auto true_vsize = _test_pfespaces[j]->GetTrueVSize();
    ess_tdof_lists[j].SetSize(2 * num_ess_tdofs);
    for (const auto k : make_range(num_ess_tdofs))
    {
      ess_tdof_lists[j][k] = ess_tdofs[k];
      ess_tdof_lists[j][num_ess_tdofs + k] = ess_tdofs[k] + true_vsize;
    }
  }

  for (const auto i : index_range(_scalar_var_names))
  {
    const auto & scalar_var_name = _scalar_var_names[i];
    auto & scalar_rhs = trueRHS.GetBlock(num_fields + i);
    if (scalarTrueVSize(_comm))
    {
      // The real and imaginary parts, ordered as in the value of the scalar variable
      auto * const scalar_rhs_data = scalar_rhs.HostWrite();
      scalar_rhs_data[0] = _scalar_rhs(i);
      scalar_rhs_data[1] = _scalar_rhs_imag(i);
    }
    scalarValueToTrueVector(
        _scalar_variables->GetRef(scalar_var_name), trueX.GetBlock(num_fields + i), _comm);

    // Blocks coupling scalar variables, present where kernels couple them. Presence depends only
    // on the kernels, never on coefficient values, as building a block is collective. The
    // diagonal block is always present, if only as an explicit zero, so that the sizes of the
    // block row and column are defined.
    for (const auto j : index_range(_scalar_var_names))
      if (i == j || _scalar_bilinear_couplings.count({scalar_var_name, _scalar_var_names[j]}))
        _h_blocks(num_fields + i, num_fields + j) =
            ComplexSystemBlock(scalarScalarMatrix(_comm, _scalar_matrix(i, j)),
                               scalarScalarMatrix(_comm, _scalar_matrix_imag(i, j)))
                .release();

    // Blocks coupling the scalar variable and field variables
    for (const auto j : index_range(_trial_var_names))
    {
      const auto & field_var_name = _trial_var_names[j];
      auto & fespace = *_test_pfespaces[j];

      // Row: l(u) in the equation of the scalar variable. Its entries at essentially constrained
      // true DoFs of the field are eliminated, moving their contributions to the right hand side.
      if (_cmplx_scalar_coupling_lfs.Has(scalar_var_name) &&
          _cmplx_scalar_coupling_lfs.GetRef(scalar_var_name).Has(field_var_name))
      {
        auto & lf = _cmplx_scalar_coupling_lfs.GetRef(scalar_var_name).GetRef(field_var_name);
        mfem::Vector row_real(fespace.GetTrueVSize()), row_imag(fespace.GetTrueVSize());
        lf.real().ParallelAssemble(row_real);
        lf.imag().ParallelAssemble(row_imag);
        auto row_block =
            ComplexSystemBlock(std::unique_ptr<mfem::HypreParMatrix>(
                                   scalarColumnMatrix(fespace, row_real)->Transpose()),
                               std::unique_ptr<mfem::HypreParMatrix>(
                                   scalarColumnMatrix(fespace, row_imag)->Transpose()));
        const std::unique_ptr<mfem::HypreParMatrix> eliminated(
            row_block->EliminateCols(ess_tdof_lists[j]));
        eliminated->Mult(-1.0, trueX.GetBlock(j), 1.0, scalar_rhs);
        _h_blocks(num_fields + i, j) = row_block.release();
      }

      // Column: s l(v) in the equation of the field variable. Its entries at essentially
      // constrained true DoFs of the field are zeroed, as those rows are identities.
      if (_cmplx_scalar_coupling_lfs.Has(field_var_name) &&
          _cmplx_scalar_coupling_lfs.GetRef(field_var_name).Has(scalar_var_name))
      {
        auto & lf = _cmplx_scalar_coupling_lfs.GetRef(field_var_name).GetRef(scalar_var_name);
        mfem::Vector column_real(fespace.GetTrueVSize()), column_imag(fespace.GetTrueVSize());
        lf.real().ParallelAssemble(column_real);
        lf.imag().ParallelAssemble(column_imag);
        auto column_block = ComplexSystemBlock(scalarColumnMatrix(fespace, column_real),
                                               scalarColumnMatrix(fespace, column_imag));
        column_block->EliminateRows(ess_tdof_lists[j]);
        _h_blocks(j, num_fields + i) = column_block.release();
      }
    }
  }
}

// Equation system Mult
void
ComplexEquationSystem::Mult(const mfem::Vector & x, mfem::Vector & residual) const
{
  _linear_operator->Mult(x, residual);
  x.HostRead();
  residual.HostRead();
}

void
ComplexEquationSystem::SetTrialVariablesFromTrueVectors(const mfem::BlockVector & trueX) const
{
  for (const auto i : index_range(_trial_var_names))
  {
    auto & trial_var_name = _trial_var_names.at(i);
    trueX.GetBlock(i).SyncMemory(trueX);
    _complex_gfuncs->Get(trial_var_name)->Distribute(&(trueX.GetBlock(i)));
  }
  SetScalarVariablesFromTrueVectors(trueX);
  // Solution variables changed: stored projections of solution-dependent coefficients are stale.
  if (_coefficient_manager)
    _coefficient_manager->markSolutionChanged();
}
}

#endif
