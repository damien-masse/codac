/** 
 *  \file codac2_ceil.h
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
  struct CeilOp : GenericFwdOp<CeilOp>
  {
    template<typename X1>
    static std::string str(const X1& x1)
    {
      return "⌈" + x1->str() + "⌉";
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
  ceil(const ScalarExpr& x1)
  {
    return { std::make_shared<AnalyticOperationExpr<CeilOp,ScalarType,ScalarType>>(x1) };
  }

  // Inline functions

  inline Interval CeilOp::fwd(const Interval& x1)
  {
    return ceil(x1);
  }

  inline bool CeilOp::defined([[maybe_unused]] const Interval& x1)
  {
    return true;
  }

  inline std::tuple<IntervalMatrix> 
	  CeilOp::fwd_Jacobian([[maybe_unused]] const Interval& x1)
  {
    if (CeilOp::fwd(x1).is_degenerated()) return { { { 0.0 } } };
    return { IntervalMatrix(0,0) };
  }

  inline void CeilOp::bwd(const Interval& y, Interval& x1)
  {
    // The content of this function comes from the IBEX library.
    // See ibex::Interval (IBEX lib, main author: Gilles Chabert)
    //   https://ibex-lib.readthedocs.io

    if(y.is_empty())
      x1.set_empty();

    else
    {
      double r = std::floor(y.ub());
      double l = std::ceil(y.lb());

      if(r < l)
        x1.set_empty();

      else
        x1 &= Interval(l,r) + Interval(-1,0);
    }
  }
}
