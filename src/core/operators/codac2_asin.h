/** 
 *  \file codac2_asin.h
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
  struct AsinOp : public GenericFwdOp<AsinOp>
  {
    template<typename X1>
    static std::string str(const X1& x1)
    {
      return "asin(" + x1->str() + ")";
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
  asin(const ScalarExpr& x1)
  {
    return { std::make_shared<AnalyticOperationExpr<AsinOp,ScalarType,ScalarType>>(x1) };
  }
  
  // Inline functions

  inline Interval AsinOp::fwd(const Interval& x1)
  {
    return asin(x1);
  }

  inline bool AsinOp::defined(const Interval& x1) {
    return x1.is_subset({-1,1}) // def domain of asin
      && !x1.contains(1.); // def domain of the derivative of asin
  }

  inline std::tuple<IntervalMatrix> 
        AsinOp::fwd_Jacobian(const Interval& x1) {
     return { { { 1.0/sqrt(1.-sqr(x1)) } } };
  }

  inline void AsinOp::bwd(const Interval& y, Interval& x1)
  {
    x1 &= sin(y);
  }
}
