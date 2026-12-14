/** 
 *  \file codac2_tanh.h
 * ----------------------------------------------------------------------------
 *  \date       2024
 *  \author     Simon Rohou, Damien Massé
 *  \copyright  Copyright 2024 Codac Team
 *  \license    GNU Lesser General Public License (LGPL)
 */

#pragma once

#include "codac2_Interval.h"
#include "codac2_AnalyticType.h"
#include "codac2_AnalyticExprWrapper.h"

namespace codac2
{
  struct TanhOp : public GenericFwdOp<TanhOp>
  {
    template<typename X1>
    static std::string str(const X1& x1)
    {
      return "tanh(" + x1->str() + ")";
    }

    template<typename X1>
    static std::pair<Index,Index> output_shape([[maybe_unused]] const X1& s1)
    {
      return {1,1};
    }

    static Interval fwd(const Interval& x1);
    static bool defined(const Interval& x1);
    static std::tuple<IntervalMatrix> fwd_Jacobian(const Interval& x1);
    static void bwd(const Interval& y, Interval& x1);
  };

  // Analytic operator
  // The following function can be used to build analytic expressions.

  inline ScalarExpr
  tanh(const ScalarExpr& x1)
  {
    return { std::make_shared<AnalyticOperationExpr<TanhOp,ScalarType,ScalarType>>(x1) };
  }
  
  // Inline functions

  inline Interval TanhOp::fwd(const Interval& x1)
  {
    return tanh(x1);
  }

  inline bool TanhOp::defined([[maybe_unused]] const Interval& x1)
  {
    return true;
  }

  inline std::tuple<IntervalMatrix> TanhOp::fwd_Jacobian(const Interval& x1)
  {
    return { { { 1.0/sqr(cosh(x1)) } } };
  }

  inline void TanhOp::bwd(const Interval& y, Interval& x1)
  {
    if(y.is_empty() || y.ub() <= -1. || y.lb() >= 1.)
      x1.set_empty();
    else
      x1 = gaol::atanh_rel(y, x1);
  }
}
