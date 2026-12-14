/** 
 *  \file codac2_chi.h
 * ----------------------------------------------------------------------------
 *  \date       2024
 *  \author     Simon Rohou, Gilles Chabert, Damien Massé
 *  \copyright  Copyright 2024 Codac Team
 *  \license    GNU Lesser General Public License (LGPL)
 */

#pragma once

#include "codac2_Interval.h"
#include "codac2_AnalyticType.h"
#include "codac2_AnalyticExprWrapper.h"
#include "codac2_analytic_variables.h"

namespace codac2
{
  // chi([x1],[x2],[x3]) = [x2] if (x1^+)<=0, [x3] if (x1^-)>0, hull([x2],[x3]) else

  struct ChiOp : GenericFwdOp<ChiOp>
  {
    template<typename X1,typename X2,typename X3>
    static std::string str(const X1& x1, const X2& x2, const X3& x3)
    {
      return "χ(" + x1->str() + "," + x2->str() + "," + x3->str() + ")";
    }

    template<typename X1, typename X2, typename X3>
    static std::pair<Index,Index> output_shape([[maybe_unused]] const X1& s1, const X2& s2, [[maybe_unused]] const X3& s3)
    {
      auto shape2 = s2->output_shape();
      assert(shape2 == s3->output_shape());
      return shape2;
    }

    template<typename T>
    static inline T fwd(const Interval& x1, const T& x2, const T& x3)
    {
      if constexpr(std::is_same_v<T,Interval>)
        return chi(x1,x2,x3);

      else if(x1.is_empty())
      {
        auto y = x2;
        y.set_empty();
        return y;
      }

      else if(x1.ub() <= 0)
        return x2;
      else if(x1.lb() > 0)
        return x3;
      else
        return x2 | x3; 
    }

    template<typename T>
    static inline bool defined_with_args(
		 const std::tuple<const bool&,const bool&,const bool&> &df,
		 const Interval& x1, 
		[[maybe_unused]] const T& x2, [[maybe_unused]] const T& x3)
    {
      return (std::get<0>(df)
            && ((x1.ub() <= 0. && std::get<1>(df))
            || (x1.lb() > 0. && std::get<2>(df))));
      // A change of branch may introduce a discontinuity.
    }

    template<typename T>
    static inline IntervalMatrix fwd_Jacobian_with_args(
	 const std::tuple<const IntervalMatrix&,
	 	const IntervalMatrix&,const IntervalMatrix&> &da,
		 const Interval& x1, 
	[[maybe_unused]] const T& x2, [[maybe_unused]] const T& x3)
    {
      return (x1.lb()>0.0 ? std::get<1>(da) : 
	      (x1.ub()<=0.0 ? std::get<2>(da) : 
	         (std::get<1>(da)|std::get<2>(da))));
    }

    template<typename T>
    static inline void bwd(const T& y, Interval& x1, T& x2, T& x3)
    {
      // The content of this function comes from the IBEX library.
      // See ibex::Interval (IBEX lib, main author: Gilles Chabert)
      //   https://ibex-lib.readthedocs.io
      // Some updates have been proposed by Damien Massé.

      if(x1.ub() <= 0)
      {
        if((x2 &= y).is_empty())
        {
          x1.set_empty();
          x3.set_empty();
        }
      }

      else if(x1.lb() > 0)
      {
        if((x3 &= y).is_empty())
        {
          x1.set_empty();
          x2.set_empty();
        }
      }

      if(y.is_disjoint(x2))
      {
        if((x1 &= Interval(0,oo)).is_empty())
        {
          x2.set_empty();
          x3.set_empty();
        }
  
        if((x3 &= y).is_empty())
        {
          x1.set_empty();
          x2.set_empty();
        }
      }

      if(y.is_disjoint(x3))
      {
        if((x1 &= Interval(-oo,0)).is_empty())
        {
          x2.set_empty();
          x3.set_empty();
        }

        if((x2 &= y).is_empty())
        {
          x1.set_empty();
          x3.set_empty();
        }
      }
    }
  };

  // Analytic operator
  // The following function can be used to build analytic expressions.

  template<typename T2,typename T3,typename T=ExprType<T2>::Type>
  inline AnalyticExprWrapper<T>
  chi(const ScalarExpr& x1, const T2& x2, const T3& x3)
  {
    return { std::make_shared<AnalyticOperationExpr<ChiOp,T,ScalarType,T,T>>(
      x1,(AnalyticExprWrapper<T>)x2,(AnalyticExprWrapper<T>)x3) };
  }
  
}
