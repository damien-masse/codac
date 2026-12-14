/** 
 *  \file codac2_sqr.h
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
#include "codac2_generic_op.h"

namespace codac2
{
  struct SqrOp : GenericFwdOp<SqrOp>
  {
    template<typename X1>
    static std::string str(const X1& x1)
    {
      return x1->str(!x1->is_str_leaf()) + "^2";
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
  sqr(const ScalarExpr& x1)
  {
    return { std::make_shared<AnalyticOperationExpr<SqrOp,ScalarType,ScalarType>>(x1) };
  }

  // Inline functions

  inline Interval SqrOp::fwd(const Interval& x1)
  {
    return sqr(x1);
  }

  inline bool SqrOp::defined([[maybe_unused]] const Interval& x1)
  {
    return true;
  }

  inline std::tuple<IntervalMatrix> SqrOp::fwd_Jacobian(const Interval& x1)
  {
    return { { { 2*x1 } } };
  }

  inline void SqrOp::bwd(const Interval& y, Interval& x1)
  {
    x1 = gaol::sqrt_rel(y, x1);
  }
}
