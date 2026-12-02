/** 
 *  \file codac2_acos.h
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
  struct AcosOp : public GenericFwdOp<AcosOp>
  {
    template<typename X1>
    static std::string str(const X1& x1)
    {
      return "acos(" + x1->str() + ")";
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
  acos(const ScalarExpr& x1)
  {
    return { std::make_shared<AnalyticOperationExpr<AcosOp,ScalarType,ScalarType>>(x1) };
  }
  
  // Inline functions

  inline Interval AcosOp::fwd(const Interval& x1)
  {
    return acos(x1);
  }

  inline bool AcosOp::defined(const Interval& x1) {
    return x1.is_subset({-1,1}) // def domain of acos
      && !x1.contains(1.); // def domain of the derivative of acos
  }
  inline std::tuple<IntervalMatrix> 
        AcosOp::fwd_Jacobian(const Interval& x1) {
     return { { { -1.0/sqrt(1.-sqr(x1)) } } };
  }

  inline void AcosOp::bwd(const Interval& y, Interval& x1)
  {
    x1 &= cos(y);
  }

}
