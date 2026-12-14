/** 
 *  \file codac2_acosh.h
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
  struct AcoshOp : public GenericFwdOp<AcoshOp>
  {
    template<typename X1>
    static std::string str(const X1& x1)
    {
      return "acosh(" + x1->str() + ")";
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
  acosh(const ScalarExpr& x1)
  {
    return { std::make_shared<AnalyticOperationExpr<AcoshOp,ScalarType,ScalarType>>(x1) };
  }

  // Inline functions

  inline Interval AcoshOp::fwd(const Interval& x1)
  {
    return acosh(x1);
  }

  inline bool AcoshOp::defined(const Interval& x1) {
    return x1.lb()>1.;
  }

  inline std::tuple<IntervalMatrix>
        AcoshOp::fwd_Jacobian(const Interval& x1) {
     auto den = sqrt(sqr(x1 & Interval(1,oo))-1.);
     return { { { 1.0/den } } };
  }

  inline void AcoshOp::bwd(const Interval& y, Interval& x1)
  {
    x1 &= cosh(y & Interval(0,oo));
  }
}
