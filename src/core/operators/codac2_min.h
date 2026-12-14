/** 
 *  \file codac2_min.h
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
#include "codac2_chi.h"

namespace codac2
{
  struct MinOp : GenericFwdOp<MinOp>  
  {
    template<typename X1,typename X2>
    static std::string str(const X1& x1, const X2& x2)
    {
      return "min(" +  x1->str() + "," + x2->str() + ")";
    }

    template<typename X1, typename X2>
    static std::pair<Index,Index> output_shape([[maybe_unused]] const X1& s1, [[maybe_unused]] const X2& s2)
    {
      return {1,1};
    }

    static Interval fwd(const Interval& x1, const Interval& x2);
    static bool defined(const Interval& x1, const Interval& x2);
    static IntervalMatrix fwd_Jacobian_with_args(
        const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
        const Interval& x1, const Interval& x2);
    static void bwd(const Interval& y, Interval& x1, Interval& x2);
  };

  // Analytic operator
  // The following function can be used to build analytic expressions.

  inline ScalarExpr
  min(const ScalarExpr& x1, const ScalarExpr& x2)
  {
    return { std::make_shared<AnalyticOperationExpr<MinOp,ScalarType,ScalarType,ScalarType>>(x1,x2) };
  }

  inline bool MinOp::defined(const Interval& x1, const Interval& x2) {
     return !x1.intersects(x2);
  }

  inline IntervalMatrix MinOp::fwd_Jacobian_with_args(
        const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
        const Interval& x1, const Interval& x2) {
     return ChiOp::fwd(x1-x2, std::get<0>(da), std::get<1>(da));
  }


  // Inline functions

  inline Interval MinOp::fwd(const Interval& x1, const Interval& x2)
  {
    return min(x1,x2);
  }

  inline void MinOp::bwd(const Interval& y, Interval& x1, Interval& x2)
  {
    // The content of this function comes from the IBEX library.
    // See ibex::Interval (IBEX lib, main author: Gilles Chabert)
    //   https://ibex-lib.readthedocs.io

    Interval mx1 = -x1;
    Interval mx2 = -x2;

    MaxOp::bwd(-y,mx1,mx2);

    if(mx1.is_empty() || mx2.is_empty())
    {
      x1.set_empty();
      x2.set_empty();
    }

    else
    {
      x1 = -mx1;
      x2 = -mx2;
    }
  }
}
