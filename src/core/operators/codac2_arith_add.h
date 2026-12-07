/** 
 *  \file codac2_arith_add.h
 * ----------------------------------------------------------------------------
 *  \date       2024
 *  \author     Simon Rohou, Damien Massé
 *  \copyright  Copyright 2024 Codac Team
 *  \license    GNU Lesser General Public License (LGPL)
 */

#pragma once

#include "codac2_generic_op.h"
#include "codac2_Interval.h"
#include "codac2_IntervalVector.h"
#include "codac2_IntervalMatrix.h"
#include "codac2_AnalyticType.h"
#include "codac2_AnalyticExprWrapper.h"

namespace codac2
{
  struct AddOp : GenericFwdOp<AddOp>
  {
    // Unary operations

    template<typename X1>
    static std::string str(const X1& x1)
    {
      return x1->str();
    }

    template<typename X1>
    static std::pair<Index,Index> output_shape(const X1& s1) {
      return s1->output_shape();
    }

    template <typename X>
    static X fwd(const X& x1);
    template <typename X>
    static bool defined(const X& x1);
    template <typename X>
    static IntervalMatrix fwd_Jacobian_with_args(const std::tuple<const IntervalMatrix&> &da, const X& x1);
    static void bwd(const Interval& y, Interval& x1);
    static void bwd(const IntervalVector& y, IntervalVector& x1);
    static void bwd(const IntervalMatrix& y, IntervalMatrix& x1);

    static std::pair<Index,Index> output_shape(const std::pair<Index,Index> &s1);

    // Binary operations

    template<typename X1,typename X2>
    static std::string str(const X1& x1, const X2& x2)
    {
      return x1->str() + "+" + x2->str();
    }

    template<typename X1, typename X2>
    static std::pair<Index,Index> output_shape(const X1& s1, [[maybe_unused]] const X2& s2)
    {
      auto shape1 = s1->output_shape();
      assert(shape1 == s2->output_shape());
      return shape1;
    }

    template <typename X>
    static X fwd(const X& x1, const X& x2);
    template <typename X>
    static bool defined(const X& x1, const X& x2);
    template <typename X>
    static IntervalMatrix fwd_Jacobian_with_args(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da, const X& x1,const X&x2);
    static void bwd(const Interval& y, Interval& x1, Interval& x2);
    static void bwd(const IntervalVector& y, IntervalVector& x1, IntervalVector& x2);
    static void bwd(const IntervalMatrix& y, IntervalMatrix& x1, IntervalMatrix& x2);
  };

  // operator+ (unary case)
  // The following functions can be used to build analytic expressions.
  
  inline ScalarExpr
  operator+(const ScalarExpr& x1)
  {
    return { std::make_shared<AnalyticOperationExpr<AddOp,ScalarType,ScalarType>>(x1) };
  }

  inline VectorExpr
  operator+(const VectorExpr& x1)
  {
    return { std::make_shared<AnalyticOperationExpr<AddOp,VectorType,VectorType>>(x1) };
  }

  inline MatrixExpr
  operator+(const MatrixExpr& x1)
  {
    return { std::make_shared<AnalyticOperationExpr<AddOp,MatrixType,MatrixType>>(x1) };
  }


  // operator+
  // The following functions can be used to build analytic expressions.
  
  inline ScalarExpr
  operator+(ScalarExpr x1, ScalarExpr x2)
  {
    return { std::make_shared<AnalyticOperationExpr<AddOp,ScalarType,ScalarType,ScalarType>>(x1,x2) };
  }

  inline VectorExpr
  operator+(VectorExpr x1, VectorExpr x2)
  {
    return { std::make_shared<AnalyticOperationExpr<AddOp,VectorType,VectorType,VectorType>>(x1,x2) };
  }

  inline MatrixExpr
  operator+(MatrixExpr x1, MatrixExpr x2)
  {
    return { std::make_shared<AnalyticOperationExpr<AddOp,MatrixType,MatrixType,MatrixType>>(x1,x2) };
  }

  // Inline functions

  template <typename X>
  inline X AddOp::fwd(const X& x1)
  {
    return x1;
  }

  template <typename X>
  inline bool AddOp::defined([[maybe_unused]] const X& x1)
  {
    return true;
  }

  template <typename X>
  inline IntervalMatrix AddOp::fwd_Jacobian_with_args(const 
		std::tuple<const IntervalMatrix&> &da, [[maybe_unused]] const X& x1)
  {
    return std::get<0>(da);
  }

  inline void AddOp::bwd([[maybe_unused]] const Interval& y, [[maybe_unused]] Interval& x1)
  { }

  inline std::pair<Index,Index> AddOp::output_shape([[maybe_unused]] const std::pair<Index,Index>& s1)
  {
    return s1;
  }

  inline void AddOp::bwd([[maybe_unused]] const IntervalVector& y, [[maybe_unused]] IntervalVector& x1)
  {
    assert(y.size() == x1.size());
  }


  inline void AddOp::bwd([[maybe_unused]] const IntervalMatrix& y, [[maybe_unused]] IntervalMatrix& x1)
  {
    assert(y.size() == x1.size());
  }

  template <typename X>
  inline X AddOp::fwd(const X& x1, const X& x2)
  {
    assert (x1.size()==x2.size());
    return x1 + x2;
  }

  template <typename X>
  inline bool AddOp::defined([[maybe_unused]] const X& x1, [[maybe_unused]] const X& x2)
  {
    return true;
  }

  template <typename X>
  inline IntervalMatrix AddOp::fwd_Jacobian_with_args(const 
	std::tuple<const IntervalMatrix&,const IntervalMatrix&> &da,
	 [[maybe_unused]] const X& x1, [[maybe_unused]] const X& x2)
  {
    return std::get<0>(da)+std::get<1>(da);
  }

  inline void AddOp::bwd(const Interval& y, Interval& x1, Interval& x2)
  {
    if((x1 &= y-x2).is_empty())
      x2.set_empty();

    else if((x2 &= y-x1).is_empty())
      x1.set_empty();
  }

  inline void AddOp::bwd(const IntervalVector& y, IntervalVector& x1, IntervalVector& x2)
  {
    assert(y.size() == x1.size() && y.size() == x2.size());
    for(Index i = 0 ; i < y.size() ; i++)
      AddOp::bwd(y[i], x1[i], x2[i]);
  }

  inline void AddOp::bwd(const IntervalMatrix& y, IntervalMatrix& x1, IntervalMatrix& x2)
  {
    assert(y.cols() == x1.cols() && y.rows() == x1.rows()
	   && y.cols() == x2.cols() && y.rows() == x2.rows());
    for(Index i = 0 ; i < y.size() ; i++)
      AddOp::bwd(*(y.data()+i), *(x1.data()+i), *(x2.data()+i));
  }
}
