/** 
 *  \file codac2_pow.h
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
#include "codac2_sqr.h"
#include "codac2_generic_op.h"

namespace codac2
{
  struct PowOp : public GenericFwdOp<PowOp>
  {
    template<typename X1,typename X2>
    static std::string str(const X1& x1, const X2& x2)
    {
      return "(" + x1->str(!x1->is_str_leaf()) + ")^(" + x2->str(!x2->is_str_leaf()) + ")";
    }

    template<typename X1, typename X2>
    static std::pair<Index,Index> output_shape([[maybe_unused]] const X1& s1, [[maybe_unused]] const X2& s2)
    {
      return {1,1};
    }
    
    static Interval fwd(const Interval& x1, const Interval& x2);
    static bool defined(const Interval& x1, const Interval& x2);
    static std::tuple<IntervalMatrix,IntervalMatrix>
		fwd_Jacobian(const Interval& x1, const Interval& x2);
    static void bwd(const Interval& y, Interval& x1, int x2);
    static void bwd(const Interval& y, Interval& x1, Interval& x2);
  };

  // Analytic operator
  // The following function can be used to build analytic expressions.

  inline ScalarExpr
  pow(const ScalarExpr& x1, const ScalarExpr& x2)
  {
    auto x2_as_const_value = std::dynamic_pointer_cast<ConstValueExpr<ScalarType>>(x2->copy());
    if(x2_as_const_value && x2_as_const_value->value() == 2.)
    {
      // SqrOp may be better than the generic PowOp with a simple power of 2
      return { std::make_shared<AnalyticOperationExpr<SqrOp,ScalarType,ScalarType>>(x1) };
    }

    return { std::make_shared<AnalyticOperationExpr<PowOp,ScalarType,ScalarType,ScalarType>>(x1,x2) };
  }

  inline ScalarExpr
  operator^(const ScalarExpr& x1, const ScalarExpr& x2)
  {
    std::cout
      << "Operator '^' is discouraged in Codac. Use pow(x,y), or sqr(x) instead."
      << std::endl;
    return pow(x1,x2);
  }

  // Inline functions

  inline Interval PowOp::fwd(const Interval& x1, const Interval& x2)
  {
    return pow(x1,x2);
  }

  inline bool PowOp::defined(const Interval& x1, const Interval& x2) {
     bool x2isint = x2.is_integer();
     bool x2positive = x2.lb()>=0.0;
     return (x2isint || x1.lb()>=0.0) 
        && (x2positive || !x1.contains(0.0));
  }

  inline std::tuple<IntervalMatrix,IntervalMatrix> 
		PowOp::fwd_Jacobian(const Interval& x1, const Interval& x2) {
     if (x2.is_degenerated()) {
      // To avoid calling log(x1), as it would return emptyset if x1<=0
        return { { { x2 * pow(x1, x2-1.) } }, { { 0 } } };
     } else {
      // todo : when x1 contains 0 and x2 > 0, it does not work well
        return { { { x2 * pow(x1, x2-1.) } }, { { log(x1)*pow(x1,x2) } } };
     }
  }

  inline void PowOp::bwd(const Interval& y, Interval& x1, int x2)
  {
    // The content of this function comes from the IBEX library.
    // See ibex::Interval (IBEX lib, main author: Gilles Chabert)
    //   https://ibex-lib.readthedocs.io

    if(x2 % 2 == 0)
    {
      Interval proj = root(y, x2);
      Interval pos_proj = proj & x1;
      Interval neg_proj = (-proj) & x1;
      x1 = pos_proj | neg_proj;
    }

    else
      x1 &= root(y, x2);
  }

  inline void PowOp::bwd(const Interval& y, Interval& x1, Interval& x2)
  {
    if (x2.is_degenerated() && x2 == (int)(x2.mid())) {
       if (x2.mid()==0.0) {
         if (y.contains(1.0)) return;
         x1.set_empty(); x2.set_empty();
         return;
       }
       PowOp::bwd(y, x1, (int)(x2.mid()));
       if (x1.is_empty()) x2.set_empty();
    } else {
       assert_release(x1.lb()>0.0 && "PowOp::bwd(y,x1,x2) (with x1 not positive and x2 interval) not implemented yet with Gaol");
       Interval ly = log(y);
       Interval lx = log(x1);
       Interval x2p = x2 & (ly / (lx & Interval(-oo,0.0)));
       Interval x1p = (x2p.is_empty() ? Interval::empty() :
			(x1 & exp(ly/x2p)));
       Interval x2n = x2 & (ly / (lx & Interval(0.0,+oo)));
       Interval x1n = (x2n.is_empty() ? Interval::empty() :
			(x1 & exp(ly/x2n)));
       x2 = x2p | x2n;
       x1 = x1p | x1n;
    }         
  }
}
