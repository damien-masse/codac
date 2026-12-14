/** 
 *  \file codac2_asinh.h
 * ----------------------------------------------------------------------------
 *  \date       2026
 *  \author     Simon Rohou, Damien Massé
 *  \copyright  Copyright 2026 Codac Team
 *  \license    GNU Lesser General Public License (LGPL)
 */

#pragma once

#include "codac2_Interval.h"
#include "codac2_AnalyticType.h"
#include "codac2_AnalyticExprWrapper.h"

namespace codac2
{
  struct AsinhOp : public GenericFwdOp<AsinhOp>
  {
    template<typename X1>
    static std::string str(const X1& x1)
    {
      return "asinh(" + x1->str() + ")";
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
  asinh(const ScalarExpr& x1)
  {
    return { std::make_shared<AnalyticOperationExpr<AsinhOp,ScalarType,ScalarType>>(x1) };
  }

  // Inline functions

  inline Interval AsinhOp::fwd(const Interval& x1)
  {
    return asinh(x1);
  }

  inline bool AsinhOp::defined([[maybe_unused]] const Interval& x1) {
    return true;
  }

  inline std::tuple<IntervalMatrix>
        AsinhOp::fwd_Jacobian(const Interval& x1) {
     auto den = sqrt(1.+sqr(x1));
     return { { { 1.0/den } } };
  }

  inline void AsinhOp::bwd(const Interval& y, Interval& x1)
  {
    x1 &= sinh(y);
  }
}
