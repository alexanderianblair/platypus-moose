//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#include "MFEMBlockPreconditioner.h"
#include "MFEMEigensolverBase.h"
#include "MFEMProblem.h"
#include "libMeshReducedNamespace.h"

registerMooseObject("MooseApp", MFEMBlockPreconditioner);

namespace Moose::MFEM
{
BlockPreconditioner::BlockPreconditioner(
    const std::vector<std::shared_ptr<LinearSolverBase>> & block_solvers,
    const std::vector<int> & block_indices,
    const bool lower_triangular)
  : _block_solvers(block_solvers),
    _block_indices(block_indices),
    _lower_triangular(lower_triangular)
{
}

void
BlockPreconditioner::SetOperator(const mfem::Operator & op)
{
  _block_op = dynamic_cast<const mfem::BlockOperator *>(&op);
  if (!_block_op)
    mooseError("MFEMBlockPreconditioner must be applied to the whole of a real equation system "
               "with legacy assembly.");
  height = op.Height();
  width = op.Width();

  for (const auto k : index_range(_block_solvers))
  {
    const auto i = _block_indices[k];
    _block_solvers[k]->SetOperator(_block_op->GetBlock(i, i));
    // The vector passed to each solver doesn't hold an initial guess
    _block_solvers[k]->GetSolver().iterative_mode = false;
  }
}

void
BlockPreconditioner::Mult(const mfem::Vector & x, mfem::Vector & y) const
{
  mooseAssert(_block_op, "SetOperator() must be called before Mult()");
  const auto & offsets = _block_op->RowOffsets();

  x.Read();
  y.Write();
  _x_blocks.Update(const_cast<mfem::Vector &>(x), offsets);
  _y_blocks.Update(y, offsets);

  _block_rhs.UseDevice(true);
  for (const auto k : index_range(_block_solvers))
  {
    const auto i = _block_indices[k];
    _block_rhs = _x_blocks.GetBlock(i);
    if (_lower_triangular)
      for (const auto solved : make_range(k))
        if (const auto j = _block_indices[solved]; !_block_op->IsZeroBlock(i, j))
          _block_op->GetBlock(i, j).AddMult(_y_blocks.GetBlock(j), _block_rhs, -1.0);
    _block_solvers[k]->GetSolver().Mult(_block_rhs, _y_blocks.GetBlock(i));
  }

  for (const auto i : make_range(_y_blocks.NumBlocks()))
    _y_blocks.GetBlock(i).SyncAliasMemory(y);
}
} // namespace Moose::MFEM

InputParameters
MFEMBlockPreconditioner::validParams()
{
  InputParameters params = Moose::MFEM::LinearSolverBase::validParams();
  params.addClassDescription("Block preconditioner for MFEM equation systems of several variables, "
                             "applying a separate solver to the diagonal block of each variable.");
  params.addRequiredParam<std::vector<VariableName>>(
      "variables",
      "All variables solved for in the equation system, in the order their solvers are applied.");
  params.addRequiredParam<std::vector<MFEMSolverName>>(
      "block_solvers", "Solver applied to the diagonal block of each of the 'variables'.");
  MooseEnum structure("diagonal lower_triangular", "diagonal");
  params.addParam<MooseEnum>(
      "structure",
      structure,
      "Blocks of the operator the preconditioner is formed from: those on the diagonal only, or "
      "also those coupling each variable to the variables listed before it. The latter is not "
      "symmetric, so cannot be used with a conjugate gradient solver.");
  return params;
}

MFEMBlockPreconditioner::MFEMBlockPreconditioner(const InputParameters & parameters)
  : Moose::MFEM::LinearSolverBase(parameters)
{
  const auto & variable_names = getParam<std::vector<VariableName>>("variables");
  const auto & solver_names = getParam<std::vector<MFEMSolverName>>("block_solvers");
  if (solver_names.size() != variable_names.size())
    paramError("block_solvers", "Must provide one solver for each of the 'variables'.");

  const auto & trial_var_names = _equation_system->GetTrialVarNames();
  for (const auto & variable_name : variable_names)
  {
    const auto it = std::find(trial_var_names.begin(), trial_var_names.end(), variable_name);
    if (it == trial_var_names.end())
      paramError(
          "variables", "Variable '", variable_name, "' is not solved for in the equation system.");
    const int index = std::distance(trial_var_names.begin(), it);
    if (std::find(_block_indices.begin(), _block_indices.end(), index) != _block_indices.end())
      paramError("variables", "Variable '", variable_name, "' is listed more than once.");
    _block_indices.push_back(index);
  }
  if (_block_indices.size() != trial_var_names.size())
    paramError("variables",
               "Must list all variables solved for in the equation system: ",
               MooseUtils::stringJoin(trial_var_names),
               ".");

  if (std::set<std::string>(solver_names.begin(), solver_names.end()).size() != solver_names.size())
    paramError(
        "block_solvers",
        "Each variable must have its own solver, as a solver holds data for one block only.");

  for (const auto & solver_name : solver_names)
  {
    auto & solver = getMFEMProblem().getMFEMObject<Moose::MFEM::LinearSolverBase>(
        "Moose::MFEM::SolverBase", solver_name);
    if (dynamic_cast<const Moose::MFEM::EigensolverBase *>(&solver))
      paramError("block_solvers", "Eigensolvers cannot be used as preconditioners.");
    if (solver.RequiresBlockOperator())
      paramError("block_solvers", "Block preconditioners cannot be nested.");
    // Take shared ownership so the block solvers outlive this one
    _block_solvers.push_back(
        std::static_pointer_cast<Moose::MFEM::LinearSolverBase>(solver.getSharedPtr()));
  }

  ConstructSolver();
}

void
MFEMBlockPreconditioner::ConstructSolver()
{
  for (const auto & block_solver : _block_solvers)
  {
    if (auto * const preconditioner = block_solver->GetPreconditioner())
      preconditioner->ConstructSolver();
    block_solver->ConstructSolver();
  }
  _solver = std::make_unique<Moose::MFEM::BlockPreconditioner>(
      _block_solvers, _block_indices, getParam<MooseEnum>("structure") == "lower_triangular");
}

#endif
