/** 
 *  \file codac2_transpose.h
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
  struct TransposeOp : public GenericFwdOp<TransposeOp>
  {
    template<typename X1>
    static std::string str(const X1& x1)
    {
      return "transpose(" + x1->str() + ")";
    }

    template<typename X1>
    static std::pair<Index,Index> output_shape(const X1& s1)
    {
      auto shape1 = s1->output_shape();
      return { shape1.second, shape1.first };
    }

    static IntervalMatrix fwd(const IntervalMatrix& x1);
    static bool defined(const IntervalMatrix& x1);
    static IntervalMatrix fwd_Jacobian_with_args(
	const std::tuple<const IntervalMatrix&> &da, const IntervalMatrix& x1);
    static void bwd(const IntervalMatrix& y, IntervalMatrix& x1);
  };

  // Analytic operator
  // The following functions can be used to build analytic expressions.

  inline MatrixExpr
  transpose(const MatrixExpr &x1) 
  {
     return { std::make_shared<AnalyticOperationExpr<TransposeOp,MatrixType,MatrixType>>(x1) };
  }

  // Inline functions

    inline IntervalMatrix TransposeOp::fwd(const IntervalMatrix& x1)
    {
      return x1.transpose();
    }

    inline bool TransposeOp::defined([[maybe_unused]] const IntervalMatrix& x1)
    {
      return true;
    }

    inline IntervalMatrix TransposeOp::fwd_Jacobian_with_args(
          const std::tuple<const IntervalMatrix&> &da,
 	  const IntervalMatrix& x1)
    {
      const IntervalMatrix& dax = std::get<0>(da);
      IntervalMatrix d(dax.rows(),dax.cols());
      for (Index i=0; i<x1.rows(); i++)
        for (Index j=0;j<x1.cols(); j++) {
            /* x2.a(j,i) = x1.a(i,j) */
         d.row(j+i*x1.cols()) = dax.row(i+j*x1.rows());
      }
      return d;
    }

    inline void TransposeOp::bwd(const IntervalMatrix& y, IntervalMatrix& x1)
    {
      x1 &= y.transpose();
    }

}
