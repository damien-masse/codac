/** 
 *  \file codac2_tan.h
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
  struct TanOp : GenericFwdOp<TanOp>
  {
    template<typename X1>
    static std::string str(const X1& x1)
    {
      return "tan(" + x1->str() + ")";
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
  tan(const ScalarExpr& x1)
  {
    return { std::make_shared<AnalyticOperationExpr<TanOp,ScalarType,ScalarType>>(x1) };
  }
  
  // Inline functions

  inline Interval TanOp::fwd(const Interval& x1)
  {
    return tan(x1);
  }

  inline bool TanOp::defined(const Interval& x1)
  {
    return !cos(x1).contains(0.); // def domain of the derivative of tan
  }

  inline std::tuple<IntervalMatrix> TanOp::fwd_Jacobian(const Interval& x1)
  {
    return { { { 1.0/sqr(cos(x1)) } } };
  }

  inline void TanOp::bwd(const Interval& y, Interval& x1)
  {
    x1 = gaol::atan_rel(y, x1);
  }
}
