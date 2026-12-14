/** 
 *  \file codac2_flatten.h
 * ----------------------------------------------------------------------------
 *  \date       2024
 *  \author     Damien Massé
 *  \copyright  Copyright 2024 Codac Team
 *  \license    GNU Lesser General Public License (LGPL)
 */

#pragma once

#include "codac2_Interval.h"
#include "codac2_IntervalVector.h"
#include "codac2_IntervalMatrix.h"
#include "codac2_AnalyticType.h"
#include "codac2_generic_op.h"

namespace codac2
{
  struct FlattenOp : GenericFwdOp<FlattenOp>
  {
    template<typename X1>
    static std::string str(const X1& x1)
    {
      return "flatten(" + x1->str() + ")";
    }

    template<typename X1>
    static std::pair<Index,Index> output_shape(const X1& s1)
    {
      auto shape1 = s1->output_shape();
      return { shape1.second*shape1.first, 1 };
    }

    static IntervalVector fwd(const IntervalMatrix& x1);
    static bool defined(const IntervalMatrix& x1);
    static IntervalMatrix fwd_Jacobian_with_args(
	const std::tuple<const IntervalMatrix&> &da, const IntervalMatrix& x1);
    static void bwd(const IntervalVector& y, IntervalMatrix& x1);
  };

  // Analytic operator
  // The following functions can be used to build analytic expressions.

  inline VectorExpr
  flatten(const MatrixExpr &x1) 
  {
     return { std::make_shared<AnalyticOperationExpr<FlattenOp,VectorType,MatrixType>>(x1) };
  }

  // Inline functions

    inline IntervalVector FlattenOp::fwd(const IntervalMatrix& x1)
    {
      return x1.reshaped();
    }

    inline bool FlattenOp::defined([[maybe_unused]] const IntervalMatrix& x1) {
       return true;
    }

    inline IntervalMatrix FlattenOp::fwd_Jacobian_with_args(
	const std::tuple<const IntervalMatrix&> &da, [[maybe_unused]] const IntervalMatrix& x1) {
        return std::get<0>(da);
    }

    inline void FlattenOp::bwd(const IntervalVector& y, IntervalMatrix& x1)
    {
      x1 &= y.reshaped(x1.rows(),x1.cols());
    }

}
