/** 
 *  \file codac2_cosh.h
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
  struct CoshOp : GenericFwdOp<CoshOp>
  {
    template<typename X1>
    static std::string str(const X1& x1)
    {
      return "cosh(" + x1->str() + ")";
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
  cosh(const ScalarExpr& x1)
  {
    return { std::make_shared<AnalyticOperationExpr<CoshOp,ScalarType,ScalarType>>(x1) };
  }
  
  // Inline functions

  inline Interval CoshOp::fwd(const Interval& x1)
  {
    return cosh(x1);
  }

  inline bool CoshOp::defined([[maybe_unused]] const Interval& x1)
  {
    return true;
  }

  inline std::tuple<IntervalMatrix> CoshOp::fwd_Jacobian(const Interval& x1)
  {
    return { { { sinh(x1) } } };
  }

  inline void CoshOp::bwd(const Interval& y, Interval& x1)
  {
    x1 = gaol::acosh_rel(y, x1);
  }
}
