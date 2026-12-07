/** 
 *  \file codac2_arith_div.h
 * ----------------------------------------------------------------------------
 *  \date       2026
 *  \author     Simon Rohou, Damien Massé
 *  \copyright  Copyright 2026 Codac Team
 *  \license    GNU Lesser General Public License (LGPL)
 */

#pragma once

#include "codac2_Interval.h"
#include "codac2_IntervalVector.h"
#include "codac2_IntervalMatrix.h"
#include "codac2_generic_op.h"
#include "codac2_AnalyticType.h"
#include "codac2_AnalyticExprWrapper.h"
#include "codac2_arith_mul.h"
#include <iostream>

namespace codac2
{
  struct DivOp : GenericFwdOp<DivOp>
  {
    template<typename X1,typename X2>
    static std::string str(const X1& x1, const X2& x2)
    {
      return x1->str(!x1->is_str_leaf()) + "/" + x2->str(!x2->is_str_leaf());
    }

    template<typename X1,typename X2>
    static std::pair<Index,Index> output_shape(const X1& s1, [[maybe_unused]] const X2& s2)
    {
      [[maybe_unused]] auto shape2 = s2->output_shape();
      assert(shape2.first == 1 && shape2.second == 1);
      return s1->output_shape();
    }

    template <typename X>
    static X fwd(const X& x1, const Interval& x2);
    template <typename X>
    static bool defined(const X& x1, const Interval& x2);
    template <typename X>
    static IntervalMatrix fwd_Jacobian_with_args(
	const std::tuple<const IntervalMatrix&,const IntervalMatrix&> &da,
		const X& x1, const Interval& x2); /* overload */
    static void bwd(const Interval& y, Interval& x1, Interval& x2);

    static void bwd(const IntervalVector& y, IntervalVector& x1, Interval& x2);

    static void bwd(const IntervalMatrix& y, IntervalMatrix& x1, Interval& x2);
  };

  // operator/
  // The following functions can be used to build analytic expressions.
    
  inline ScalarExpr
  operator/(const ScalarExpr& x1, const ScalarExpr& x2)
  {
    return { std::make_shared<AnalyticOperationExpr<DivOp,ScalarType,ScalarType,ScalarType>>(x1,x2) };
  }
  
  inline VectorExpr
  operator/(const VectorExpr& x1, const ScalarExpr& x2)
  {
    return { std::make_shared<AnalyticOperationExpr<DivOp,VectorType,VectorType,ScalarType>>(x1,x2) };
  }
  
  inline MatrixExpr
  operator/(const MatrixExpr& x1, const ScalarExpr& x2)
  {
    return { std::make_shared<AnalyticOperationExpr<DivOp,MatrixType,MatrixType,ScalarType>>(x1,x2) };
  }

  // Inline functions

  template <typename X>
  inline X DivOp::fwd(const X& x1, const Interval& x2)
  {
    return x1 / x2;
  }
  template <typename X>
  inline bool DivOp::defined([[maybe_unused]] const X& x1, const Interval& x2)
  {
    return !x2.contains(0.0);
  }

  /* here we use fwd_Jacobian_with_args, to "finish" with /sqr(x2) 
   * (otherwise the peibos test does not work due to wrapping effect) */
  template <typename X>
  IntervalMatrix DivOp::fwd_Jacobian_with_args(
	const std::tuple<const IntervalMatrix&,const IntervalMatrix&> &da,
		const X& x1, const Interval& x2) {
     /* d(x1/x2)/dy = (x2 dx1/dy - dx2/dy x1)/ sqr(x2) */
     IntervalMatrix r = (x2*std::get<0>(da));
     if constexpr(std::is_same_v<X,Interval>) {
        r -= x1*std::get<1>(da);
     }  else {
        r -= x1.template reshaped<Eigen::ColMajor>(x1.size(),1)*std::get<1>(da);
     }
     r /= sqr(x2);
     return r;
  }

#if 0     // classical fwd_Jacobian, which fails the peibos test
  inline std::tuple<IntervalMatrix,IntervalMatrix> 
		DivOp::fwd_Jacobian(const X& x1, const Interval& x2)
  {
    IntervalMatrix d0 = IntervalMatrix::Identity(x1.size(),x1.size());
    d0 /= x2;
    if constexpr(std::is_same_v<X,Interval>) {
         IntervalMatrix d1 { { -x1/sqr(x2) }};
	 return { d0,d1 };
    } else {
         IntervalMatrix d1 = 
	 x1.template reshaped<Eigen::ColMajor>(x1.size(),1);
         d1 /=  -sqr(x2);
         return { d0,d1 };
    }
  }
#endif

  inline void DivOp::bwd(const Interval& y, Interval& x1, Interval& x2)
  {
    if((x1 &= y*x2).is_empty())
      x2.set_empty();

    else
    {
      Interval tmp = y;
      MulOp::bwd(x1, tmp, x2);
      if(x2.is_empty())
        x1.set_empty();
    }
  }


  inline void DivOp::bwd(const IntervalVector& y, IntervalVector& x1, Interval& x2)
  {
    assert(x1.size() == y.size());
    for(Index i = 0 ; i < x1.size() ; i++)
      DivOp::bwd(y[i], x1[i], x2);
  }


  inline void DivOp::bwd(const IntervalMatrix& y, IntervalMatrix& x1, Interval& x2)
  {
    assert(x1.cols() == y.cols() && x1.rows() == y.rows());
    for(Index j = 0 ; j < x1.cols() ; j++)
      for(Index i = 0 ; i < x1.rows() ; i++)
        DivOp::bwd(y(i,j), x1(i,j), x2);
  }
}
