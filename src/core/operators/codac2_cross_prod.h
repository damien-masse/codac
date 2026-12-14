/** 
 *  \file codac2_cross_prod.h
 * ----------------------------------------------------------------------------
 *  \date       2025
 *  \author     Simon Rohou, Damien Massé
 *  \copyright  Copyright 2025 Codac Team
 *  \license    GNU Lesser General Public License (LGPL)
 */

#pragma once

#include "codac2_Interval.h"
#include "codac2_AnalyticType.h"
#include "codac2_AnalyticExprWrapper.h"

namespace codac2
{
  struct CrossProdOp : public GenericFwdOp<CrossProdOp>
  {
    template<typename X1,typename X2>
    static std::string str(const X1& x1, const X2& x2)
    {
      return x1->str(!x1->is_str_leaf()) + "×" + x2->str(!x2->is_str_leaf());
    }

    template<typename X1, typename X2>
    static std::pair<Index,Index> output_shape([[maybe_unused]] const X1& s1, [[maybe_unused]] const X2& s2)
    {
      return {3,1};
    }

    static IntervalVector fwd(const IntervalVector& x1, const IntervalVector& x2);
    static bool defined(const IntervalVector& x1, const IntervalVector& x2);
    static std::tuple<IntervalMatrix,IntervalMatrix> 
	fwd_Jacobian(const IntervalVector& x1, const IntervalVector& x2);
    static void bwd(const IntervalVector& y, IntervalVector& x1, IntervalVector& x2);
  };

  // Analytic operator
  // The following function can be used to build analytic expressions.

  inline VectorExpr
  cross_prod(const VectorExpr& x1, const VectorExpr& x2)
  {
    return { std::make_shared<AnalyticOperationExpr<CrossProdOp,VectorType,VectorType,VectorType>>(x1,x2) };
  }
  
  // Inline functions

  inline IntervalVector CrossProdOp::fwd(const IntervalVector& x1, const IntervalVector& x2)
  {
    assert_release(x1.size() == 3 && x2.size() == 3);
    return {
      x1[1]*x2[2] - x1[2]*x2[1],
      x1[2]*x2[0] - x1[0]*x2[2],
      x1[0]*x2[1] - x1[1]*x2[0]
    };
  }

  inline bool CrossProdOp::defined([[maybe_unused]] const IntervalVector& x1, [[maybe_unused]] const IntervalVector& x2)
  {
    return true;
  }

  inline std::tuple<IntervalMatrix,IntervalMatrix> CrossProdOp::fwd_Jacobian
		(const IntervalVector& x1, const IntervalVector& x2)
  {
    return {
              { {    0.0,  x2[2], -x2[1] },
	        { -x2[2],    0.0,  x2[0] },
	        {  x2[1], -x2[0],    0.0 } },
              { {    0.0, -x1[2],  x1[1] },
	        {  x1[2],    0.0, -x1[0] },
	        { -x1[1],  x1[0],    0.0 } }
           };
  }

  inline void CrossProdOp::bwd(const IntervalVector& y, IntervalVector& x1, IntervalVector& x2)
  {
    assert_release(y.size() == 3 && x1.size() == 3 && x2.size() == 3);
    // code from DetOp::bwd, applied three times
    for (Index i=0;i<3;i++) 
    {
      Index a=(i+1)%3, b=(i+2)%3;
      Interval z1 = x1[a]*x2[b], z2 = x2[a]*x1[b];
      SubOp::bwd(y[i], z1, z2);
      MulOp::bwd(z1, x1[a], x2[b]);
      MulOp::bwd(z2, x2[a], x1[b]);
      if (x1.is_empty() || x2.is_empty()) return;
    }
  }
}
