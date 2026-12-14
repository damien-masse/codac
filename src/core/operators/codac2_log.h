/** 
 *  \file codac2_log.h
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
  struct LogOp : public GenericFwdOp<LogOp>
  {
    template<typename X1>
    static std::string str(const X1& x1)
    {
      return "log(" + x1->str() + ")";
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
  log(const ScalarExpr& x1)
  {
    return { std::make_shared<AnalyticOperationExpr<LogOp,ScalarType,ScalarType>>(x1) };
  }
  
  // Inline functions

  inline Interval LogOp::fwd(const Interval& x1)
  {
    return log(x1);
  }

  inline bool LogOp::defined(const Interval& x1) 
  {
     return x1.lb()>0.0;
  }

  inline std::tuple<IntervalMatrix> LogOp::fwd_Jacobian(const Interval& x1) {
     return { { { (1.0 / (x1 & Interval(0,oo))) } } };
  }

  inline void LogOp::bwd(const Interval& y, Interval& x1)
  {
    x1 &= exp(y);
  }
}
