/** 
 *  \file codac2_max.h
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
#include "codac2_chi.h"

namespace codac2
{
  struct MaxOp : GenericFwdOp<MaxOp>
  {
    template<typename X1,typename X2>
    static std::string str(const X1& x1, const X2& x2)
    {
      return "max(" + x1->str() + "," + x2->str() + ")";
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
  max(const ScalarExpr& x1, const ScalarExpr& x2)
  {
    return { std::make_shared<AnalyticOperationExpr<MaxOp,ScalarType,ScalarType,ScalarType>>(x1,x2) };
  }

  inline bool MaxOp::defined(const Interval& x1, const Interval& x2) {
     return !x1.intersects(x2);
  }

  inline IntervalMatrix MaxOp::fwd_Jacobian_with_args(
	const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
	const Interval& x1, const Interval& x2) {
     return ChiOp::fwd(x1-x2, std::get<1>(da), std::get<0>(da));

  }

  // Inline functions

  inline Interval MaxOp::fwd(const Interval& x1, const Interval& x2)
  {
    return max(x1,x2);
  }

  inline void MaxOp::bwd(const Interval& y, Interval& x1, Interval& x2)
  {
    // The content of this function comes from the IBEX library.
    // See ibex::Interval (IBEX lib, main author: Gilles Chabert)
    //   https://ibex-lib.readthedocs.io

    if(y.is_empty())
    {
      x1.set_empty();
      x2.set_empty();
    }

    // Disjoint intervals
    else if(x2.lb() > x1.ub() || y.lb() > x1.ub())
    {
      // Then, max(x,x2) is necessarily x2
      if((x2 &= y).is_empty())
        x1.set_empty();
    }

    else if(x1.lb() > x2.ub() || y.lb() > x2.ub())
    {
      if((x1 &= y).is_empty())
        x2.set_empty();
    }

    else if(y.ub() < x1.lb() || y.ub() < x2.lb())
    {
      x1.set_empty();
      x2.set_empty();
    }

    else
    {
      // At this point, x1, x2 and y all mutually intersect

      if(x1.ub() > y.ub())
        x1 = Interval(x1.lb(),y.ub());

      if(x2.ub() > y.ub())
        x2 = Interval(x2.lb(),y.ub());
    }
  }
}
