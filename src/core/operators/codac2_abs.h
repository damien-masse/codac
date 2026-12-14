/** 
 *  \file codac2_abs.h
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
  struct AbsOp : public GenericFwdOp<AbsOp>
  {
    template<typename X1>
    static std::string str(const X1& x1)
    {
      return "|" + x1->str() + "|";
    }

    template<typename X1>
    static std::pair<Index,Index> output_shape([[maybe_unused]] const X1& x1)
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
  abs(const ScalarExpr& x1)
  {
    return { std::make_shared<AnalyticOperationExpr<AbsOp,ScalarType,ScalarType>>(x1) };
  }
    
  // Inline functions

  inline Interval AbsOp::fwd(const Interval& x1)
  {
    return abs(x1);
  }
  inline bool AbsOp::defined(const Interval& x1) {
    return !x1.contains(0.);
  }
  inline std::tuple<IntervalMatrix> 
	AbsOp::fwd_Jacobian(const Interval& x1) {
     return { { { (x1/abs(x1)) } } };
  }

  inline void AbsOp::bwd(const Interval& y, Interval& x1)
  {
    x1 = gaol::invabs_rel(y & Interval(0,oo), x1);
  }
}
