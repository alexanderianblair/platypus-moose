//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#ifdef MOOSE_MFEM_ENABLED

#pragma once

#include "MFEMLinearSolverBase.h"

namespace Moose::MFEM
{
/**
 * Block diagonal or block lower triangular preconditioner for an mfem::BlockOperator, applying a
 * separate solver to each diagonal block.
 *
 * mfem::BlockLowerTriangularPreconditioner solves for blocks in the order they appear in the
 * operator, which for an EquationSystem depends on the order its kernels were added in. This class
 * solves for them in any order.
 */
class BlockPreconditioner : public mfem::Solver
{
public:
  /**
   * @param block_solvers  Solver for each diagonal block, in the order they are to be applied
   * @param block_indices  Index in the operator of the block each solver is applied to
   * @param lower_triangular  Whether to subtract the contributions of the blocks already solved for
   *                          from the right-hand side of each subsequent block
   */
  BlockPreconditioner(const std::vector<std::shared_ptr<LinearSolverBase>> & block_solvers,
                      const std::vector<int> & block_indices,
                      bool lower_triangular);

  void SetOperator(const mfem::Operator & op) override;
  void Mult(const mfem::Vector & x, mfem::Vector & y) const override;

private:
  const std::vector<std::shared_ptr<LinearSolverBase>> _block_solvers;
  const std::vector<int> _block_indices;
  const bool _lower_triangular;
  const mfem::BlockOperator * _block_op = nullptr;
  mutable mfem::BlockVector _x_blocks, _y_blocks;
  /// Right-hand side of the block being solved for
  mutable mfem::Vector _block_rhs;
};
} // namespace Moose::MFEM

/**
 * Preconditioner for equation systems of several variables, applying a separate solver to each.
 */
class MFEMBlockPreconditioner : public Moose::MFEM::LinearSolverBase
{
public:
  static InputParameters validParams();

  MFEMBlockPreconditioner(const InputParameters & parameters);

  void ConstructSolver() override;

  bool RequiresBlockOperator() const override { return true; }

private:
  /// Solver for each variable, in the order they are applied
  std::vector<std::shared_ptr<Moose::MFEM::LinearSolverBase>> _block_solvers;
  /// Index of each variable in the equation system, in the order its solver is applied
  std::vector<int> _block_indices;
};

#endif
