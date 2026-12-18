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
#include "libmesh/ignore_warnings.h"
#include <mfem.hpp>
#include "libmesh/restore_warnings.h"

namespace Moose::MFEM
{
/**
 * Evaluates a BilinearFormIntegrator of type T with the quadrature rule of the residual term it is
 * the derivative of. The default rules of MFEM integrators follow differing conventions, so the
 * default rule of T may not give the exact derivative of the discrete residual.
 */
template <class T>
class CustomRuleIntegrator : public T
{
public:
  /// Function returning the rule the residual is evaluated with on a test element
  using RuleFunction = const mfem::IntegrationRule & (*)(const mfem::FiniteElement & test_fe);

  template <typename... Args>
  CustomRuleIntegrator(RuleFunction residual_rule, Args &&... args)
    : T(std::forward<Args>(args)...), _residual_rule(residual_rule)
  {
  }

protected:
  const mfem::IntegrationRule *
  GetDefaultIntegrationRule(const mfem::FiniteElement & /*trial_fe*/,
                            const mfem::FiniteElement & test_fe,
                            const mfem::ElementTransformation & /*trans*/) const override
  {
    return &_residual_rule(test_fe);
  }

private:
  const RuleFunction _residual_rule;
};
}

#endif
