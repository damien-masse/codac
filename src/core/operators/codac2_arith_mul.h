/** 
 *  \file codac2_arith_mul.h
 * ----------------------------------------------------------------------------
 *  \date       2024
 *  \author     Simon Rohou, Damien Massé
 *  \copyright  Copyright 2024 Codac Team
 *  \license    GNU Lesser General Public License (LGPL)
 */

#pragma once

#include "codac2_Interval.h"
#include "codac2_IntervalVector.h"
#include "codac2_IntervalRow.h"
#include "codac2_IntervalMatrix.h"
#include "codac2_AnalyticType.h"
#include "codac2_AnalyticExprWrapper.h"
#include "codac2_arith_add.h"

#include "codac2_linear_ctc.h"
#include "codac2_GaussJordan.h"
#include "codac2_IntvFullPivLU.h"

namespace codac2
{
  struct MulOp : GenericFwdOp<MulOp>
  {
    template<typename X1,typename X2>
    static std::string str(const X1& x1, const X2& x2)
    {
      return x1->str(!x1->is_str_leaf()) + "*" + x2->str(!x2->is_str_leaf());
    }
    
    template<typename X1, typename X2>
    static std::pair<Index,Index> output_shape(const X1& s1, const X2& s2)
    {
      auto shape1 = s1->output_shape();
      auto shape2 = s2->output_shape();

      if(shape1.first == 1 && shape1.second == 1)
        return shape2;
      
      else if(shape2.first == 1 && shape2.second == 1)
        return shape1;
      
      else
      {
        assert(shape1.second == shape2.first);
        return { shape1.first, shape2.second };
      }
    }

    /* note : defined is always true */
    template <typename X1, typename X2>
    static bool defined([[maybe_unused]] const X1& x1, 
		[[maybe_unused]] const X2& x2) { return true; }

    /* group Interval * Interval, 
	     Interval * IntervalVector,
             ( Interval * IntervalRow ),
	     Interval * IntervalMatrix */
    template <typename X>
    static X fwd(const Interval& x1, const X& x2);
    template <typename X>
    static IntervalMatrix fwd_Jacobian_with_args
	(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
	 const Interval& x1, const X& x2);

    static void bwd(const Interval& y, Interval& x1, Interval& x2);
    static void bwd(const IntervalVector& y, Interval& x1, IntervalVector& x2);
    static void bwd(const IntervalRow& y, Interval& x1, IntervalRow& x2);
    static void bwd(const IntervalMatrix& y, Interval& x1, IntervalMatrix& x2);

    /* IntervalVector * Interval */
    static IntervalVector fwd(const IntervalVector& x1, const Interval& x2);
    static IntervalMatrix fwd_Jacobian_with_args
	(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
         const IntervalVector& x1, const Interval &x2);
    static void bwd(const IntervalVector& y, IntervalVector& x1, Interval& x2);

    /* RowType does not exist, but we can define the functions as if... */
    /* IntervalRow * Interval */
    static IntervalRow fwd(const IntervalRow& x1, const Interval& x2);
    static IntervalMatrix fwd_Jacobian_with_args
	(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
         const IntervalRow& x1, const Interval &x2);
    static void bwd(const IntervalRow& y, IntervalRow& x1, Interval& x2);

    /* IntervalMatrix * Interval */
    static IntervalMatrix fwd(const IntervalMatrix& x1, const Interval& x2);
    static IntervalMatrix fwd_Jacobian_with_args
	(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
         const IntervalMatrix& x1, const Interval &x2);
    static void bwd(const IntervalMatrix& y, IntervalMatrix& x1, Interval& x2);

    /* IntervalRow * IntervalVector */
    static Interval fwd(const IntervalRow& x1, const IntervalVector& x2);
    static IntervalMatrix fwd_Jacobian_with_args
	(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
         const IntervalRow& x1, const IntervalVector &x2);
    static void bwd(const Interval& y, IntervalRow& x1, IntervalVector& x2);

    /* IntervalMatrix * IntervalVector */
    static IntervalVector fwd(const IntervalMatrix& x1, const IntervalVector& x2);
    static IntervalMatrix fwd_Jacobian_with_args
	(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
         const IntervalMatrix& x1, const IntervalVector &x2);
    static void bwd(const IntervalVector& y, IntervalMatrix& x1, IntervalVector& x2);

    /* IntervalRow * IntervalMatrix */
    static IntervalRow fwd(const IntervalRow& x1, const IntervalMatrix& x2);
    static IntervalMatrix fwd_Jacobian_with_args
	(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
         const IntervalRow& x1, const IntervalMatrix &x2);
    static void bwd(const IntervalRow& y, IntervalRow& x1, IntervalMatrix& x2);

    /* IntervalMatrix * IntervalMatrix */
    static IntervalMatrix fwd(const IntervalMatrix& x1, const IntervalMatrix& x2);
    static IntervalMatrix fwd_Jacobian_with_args
	(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
         const IntervalMatrix& x1, const IntervalMatrix &x2);
    static void bwd(const IntervalMatrix& y, IntervalMatrix& x1, IntervalMatrix& x2);
  };

  // operator*
  // The following functions can be used to build analytic expressions.
  // No version with RowExpr for now...
  
  inline ScalarExpr
  operator*(const ScalarExpr& x1, const ScalarExpr& x2)
  {
    return { std::make_shared<AnalyticOperationExpr<MulOp,ScalarType,ScalarType,ScalarType>>(x1,x2) };
  }
  
  inline VectorExpr
  operator*(const ScalarExpr& x1, const VectorExpr& x2)
  {
    return { std::make_shared<AnalyticOperationExpr<MulOp,VectorType,ScalarType,VectorType>>(x1,x2) };
  }
  
  inline VectorExpr
  operator*(const VectorExpr& x1, const ScalarExpr& x2)
  {
    return { std::make_shared<AnalyticOperationExpr<MulOp,VectorType,VectorType,ScalarType>>(x1,x2) };
  }

  inline MatrixExpr
  operator*(const ScalarExpr& x1, const MatrixExpr& x2)
  {
    return { std::make_shared<AnalyticOperationExpr<MulOp,MatrixType,ScalarType,MatrixType>>(x1,x2) };
  }

  inline VectorExpr
  operator*(const MatrixExpr& x1, const VectorExpr& x2)
  {
    return { std::make_shared<AnalyticOperationExpr<MulOp,VectorType,MatrixType,VectorType>>(x1,x2) };
  }

  inline MatrixExpr
  operator*(const MatrixExpr& x1, const MatrixExpr& x2)
  {
    return { std::make_shared<AnalyticOperationExpr<MulOp,MatrixType,MatrixType,MatrixType>>(x1,x2) };
  }

  // Inline functions

  /* Interval * X */
  template <typename X>
  inline X MulOp::fwd(const Interval& x1, const X& x2)
  {
    return x1 * x2;
  }
  template <typename X>
  inline IntervalMatrix MulOp::fwd_Jacobian_with_args
	(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
         const Interval& x1, const X& x2)
  {
     if constexpr(std::is_same_v<X,Interval>) {
         return x2 * std::get<0>(da) + x1 * std::get<1>(da);
     } else {
         return  
    (x2.template reshaped<Eigen::ColMajor>(x2.size(),1))*std::get<0>(da) ,
	+  x1*std::get<1>(da);
     }
  }

  inline void MulOp::bwd(const Interval& y, Interval& x1, Interval& x2)
  {
    x1 = gaol::div_rel(y, x2, x1);
    x2 = gaol::div_rel(y, x1, x2);
  }

  inline void MulOp::bwd(const IntervalVector& y, Interval& x1, IntervalVector& x2)
  {
    assert(y.size() == x2.size());
    for(Index i = 0 ; i < x2.size() ; i++) {
      MulOp::bwd(y[i], x1, x2[i]);
      if (x1.is_empty()) { x2.set_empty(); return; }
    }
  }

  inline void MulOp::bwd(const IntervalRow& y, Interval& x1, IntervalRow& x2)
  {
    assert(y.size() == x2.size());
    for(Index i = 0 ; i < x2.size() ; i++) {
      MulOp::bwd(y[i], x1, x2[i]);
      if (x1.is_empty()) { x2.set_empty(); return; }
    }
  }

  inline void MulOp::bwd(const IntervalMatrix& y, Interval& x1, IntervalMatrix& x2)
  {
    assert(y.cols() == x2.cols());
    assert(y.rows() == x2.rows());
    for(Index j = 0 ; j < x2.cols() ; j++)
      for(Index i = 0 ; i < x2.rows() ; i++) {
        MulOp::bwd(y(i,j), x1, x2(i,j));
        if (x1.is_empty()) { x2.set_empty(); return; }
      }
  }

  /* IntervalVector * Interval */
  inline IntervalVector MulOp::fwd(const IntervalVector& x1, const Interval& x2)
  {
    return MulOp::fwd(x2,x1);
  }

  inline IntervalMatrix MulOp::fwd_Jacobian_with_args
	(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
         const IntervalVector& x1, const Interval& x2) {
     return MulOp::fwd_Jacobian_with_args
		( std::tie(std::get<1>(da), std::get<0>(da)),
		  x2, x1);
  }

  inline void MulOp::bwd(const IntervalVector& y, IntervalVector& x1, Interval& x2)
  {
    MulOp::bwd(y, x2, x1);
  }

  /* IntervalRow * Interval */
  inline IntervalRow MulOp::fwd(const IntervalRow& x1, const Interval& x2)
  {
    return MulOp::fwd(x2,x1);
  }

  inline IntervalMatrix MulOp::fwd_Jacobian_with_args
	(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
         const IntervalRow& x1, const Interval& x2) {
     return MulOp::fwd_Jacobian_with_args
		( std::tie(std::get<1>(da), std::get<0>(da)),
		  x2, x1);
  }

  inline void MulOp::bwd(const IntervalRow& y, IntervalRow& x1, Interval& x2)
  {
    MulOp::bwd(y, x2, x1);
  }

  /* IntervalMatrix * Interval */
  inline IntervalMatrix MulOp::fwd(const IntervalMatrix& x1, const Interval& x2)
  {
    return MulOp::fwd(x2,x1);
  }

  inline IntervalMatrix MulOp::fwd_Jacobian_with_args
	(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
         const IntervalMatrix& x1, const Interval& x2) {
     return MulOp::fwd_Jacobian_with_args
		( std::tie(std::get<1>(da), std::get<0>(da)),
		  x2, x1);
  }

  inline void MulOp::bwd(const IntervalMatrix& y, IntervalMatrix& x1, Interval& x2)
  {
    MulOp::bwd(y, x2, x1);
  }

  /* IntervalRow * IntervalVector */
  inline Interval MulOp::fwd(const IntervalRow& x1, const IntervalVector& x2)
  {
    assert(x1.size() == x2.size());
    Interval s(0.);
    for(Index i = 0 ; i < x1.size() ; i++)
      s += x1[i]*x2[i];
    return s;
  }
  inline IntervalMatrix MulOp::fwd_Jacobian_with_args
	(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
         const IntervalRow& x1, const IntervalVector& x2) 
  {
    assert(x1.size() == x2.size());
    return x2.transpose()*std::get<0>(da)
	  + x1*std::get<1>(da);
  }
  /* bwd is in codac2_arith_mul.cpp */

  /* IntervalMatrix * IntervalVector */ 
  inline IntervalVector MulOp::fwd(const IntervalMatrix& x1, const IntervalVector& x2)
  {
    assert(x1.cols() == x2.size());
    return x1 * x2;
  }

  inline IntervalMatrix MulOp::fwd_Jacobian_with_args
	(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
         const IntervalMatrix& x1, const IntervalVector& x2) 
  {
    IntervalMatrix r = x1*std::get<1>(da);
    for (Index j=0; j<x1.cols(); j++) 
        r += x2[j]*std::get<0>(da).middleRows(j*x1.rows(),x1.rows());
    return r;
  }
  /* bwd is in codac2_arith_mul.cpp */


  /* IntervalRow * IntervalMatrix */ 
  inline IntervalRow MulOp::fwd(const IntervalRow& x1, const IntervalMatrix& x2)
  {
    assert(x1.size() == x2.rows());
    return x1 * x2;
  }

  inline IntervalMatrix MulOp::fwd_Jacobian_with_args
	(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
         const IntervalRow& x1, const IntervalMatrix& x2) 
  {
    IntervalMatrix r = x2.transpose()*std::get<0>(da);
    for (Index j=0; j<x2.cols(); j++) {
       r.row(j) += x1*std::get<1>(da).middleRows(j*x1.cols(),x1.cols());
    }
    return r;
  }
  inline void MulOp::bwd(const IntervalRow& y, IntervalRow& x1, IntervalMatrix& x2)
  {
    assert(x1.size() == x2.rows());
    assert(y.size() == x2.cols());

    IntervalVector tx1 = x1.transpose();
    IntervalMatrix tx2 = x2.transpose();
    MulOp::bwd(y.transpose(), tx2, tx1);
    x1 &= tx1.transpose();
    x2 &= tx2.transpose();
  }

  /* IntervalMatrix * IntervalMatrix */
  inline IntervalMatrix MulOp::fwd(const IntervalMatrix& x1, const IntervalMatrix& x2)
  {
    assert(x1.cols() == x2.rows());
    return x1 * x2;
  }

  inline IntervalMatrix MulOp::fwd_Jacobian_with_args
	(const std::tuple<const IntervalMatrix&, const IntervalMatrix&> &da,
         const IntervalMatrix& x1, const IntervalMatrix& x2) 
  {
    assert(x1.cols() == x2.rows());
    Index nsize = x1.rows()*x2.cols();
    IntervalMatrix r(nsize,std::get<0>(da).cols());
    for (Index j=0; j<x2.cols(); j++) {
       r.middleRows(j*x1.rows(),x1.rows()) = 
	       x1*std::get<1>(da).middleRows(j*x2.rows(),x2.rows());
       for (Index k=0; k<x1.cols(); k++)
          r.middleRows(j*x1.rows(),x1.rows())
                += x2(k,j)*std::get<0>(da).middleRows(k*x1.rows(),x1.rows());
    }
    return r;
  }

  inline void MulOp::bwd(const IntervalMatrix& y, IntervalMatrix& x1, IntervalMatrix& x2)
  {
    assert(x1.rows() == x2.cols());
    assert(y.rows() == x1.rows() && y.cols() == x2.cols());

    IntvFullPivLU LUdec(x1);
    LUdec.solve(y,x2);
    if (x2.is_empty()) { x1.set_empty(); return; }
    IntvFullPivLU LUdec2(IntervalMatrix(x2.transpose()));
    IntervalMatrix tX1 = x1.transpose();
    LUdec2.solve(y.transpose(),tX1);
    x1 = tX1.transpose();
    if (x1.is_empty()) { x2.set_empty(); return; }
  }
}
