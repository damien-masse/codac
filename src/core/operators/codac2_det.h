/** 
 *  \file codac2_det.h
 * ----------------------------------------------------------------------------
 *  \date       2024
 *  \author     Simon Rohou, Damien Massé
 *  \copyright  Copyright 2024 Codac Team
 *  \license    GNU Lesser General Public License (LGPL)
 */

#pragma once

#include "codac2_Interval.h"
#include "codac2_IntervalVector.h"
#include "codac2_IntervalMatrix.h"
#include "codac2_AnalyticType.h"
#include "codac2_AnalyticExprWrapper.h"
#include "codac2_arith_sub.h"
#include "codac2_arith_mul.h"
#include "codac2_cross_prod.h"
#include "codac2_inversion.h"

namespace codac2
{
  struct DetOp : public GenericFwdOp<DetOp>
  {
    template<typename X1>
    static std::string str(const X1& x1)
    {
      return "det(" + x1->str() + ")";
    }

    template<typename X1,typename X2>
    static std::string str(const X1& x1, const X2& x2)
    {
      return "det(" + x1->str() + "," + x2->str() + ")";
    }

    template<typename X1,typename X2,typename X3>
    static std::string str(const X1& x1, const X2& x2, const X3& x3)
    {
      return "det(" + x1->str() + "," + x2->str() + "," + x3->str() + ")";
    }

    // For matrices
    template<typename X1>
    static std::pair<Index,Index> output_shape([[maybe_unused]] const X1& s1)
    {
      return {1,1};
    }

    static Interval fwd(const IntervalMatrix& x);
    static bool defined(const IntervalMatrix& x);
    static std::tuple<IntervalMatrix> fwd_Jacobian(const IntervalMatrix& x);
    static void bwd(const Interval& y, IntervalMatrix& x);

    // For two vectors (merged into a 2×2 matrix)
    template<typename X1, typename X2>
    static std::pair<Index,Index> output_shape([[maybe_unused]] const X1& s1, [[maybe_unused]] const X2& s2)
    {
      return {1,1};
    }

    static Interval fwd(const IntervalVector& x1, const IntervalVector& x2);
    static bool defined(const IntervalVector& x1, const IntervalVector& x2);
    static std::tuple<IntervalMatrix,IntervalMatrix> fwd_Jacobian(
		const IntervalVector& x1, const IntervalVector& x2);
    static void bwd(const Interval& y, IntervalVector& x1, IntervalVector& x2);

    // For three vectors (merged into a 3×3 matrix)
    template<typename X1, typename X2, typename X3>
    static std::pair<Index,Index> output_shape([[maybe_unused]] const X1& s1, [[maybe_unused]] const X2& s2, [[maybe_unused]] const X3& s3)
    {
      return {1,1};
    }
    
    static Interval fwd(const IntervalVector& x1, const IntervalVector& x2, const IntervalVector& x3);
    static bool defined(const IntervalVector& x1, const IntervalVector& x2,
		const IntervalVector& x3);
    static std::tuple<IntervalMatrix,IntervalMatrix,IntervalMatrix>
	 fwd_Jacobian(const IntervalVector& x1,
		 const IntervalVector& x2, const IntervalVector& x3);
    static void bwd(const Interval& y, IntervalVector& x1, IntervalVector& x2, IntervalVector& x3);
  };

  // Analytic operator
  // The following functions can be used to build analytic expressions.

  inline ScalarExpr
  det(const MatrixExpr& x1)
  {
    return { std::make_shared<AnalyticOperationExpr<DetOp,ScalarType,MatrixType>>(x1) };
  }

  inline ScalarExpr
  det(const VectorExpr& x1, const VectorExpr& x2)
  {
    return { std::make_shared<AnalyticOperationExpr<DetOp,ScalarType,VectorType,VectorType>>(x1,x2) };
  }

  inline ScalarExpr
  det(const VectorExpr& x1, const VectorExpr& x2, const VectorExpr& x3)
  {
    return { std::make_shared<AnalyticOperationExpr<DetOp,ScalarType,VectorType,VectorType,VectorType>>(x1,x2,x3) };
  }
  
  // Inline functions

  inline Interval DetOp::fwd(const IntervalMatrix& x)
  {
    assert_release(x.is_squared() && "can only compute determinants for a square matrix");
//    assert_release((x.rows() == 1 || x.rows() == 2) && "determinant not yet computable for n×n matrices, n>2");

    if(x.rows() == 1) // 1×1 matrix
      return x(0,0);

    else if(x.rows() == 2) // 2×2 matrix
      return DetOp::fwd(x.col(0),x.col(1)); 

    else if(x.rows() == 3) // 3x3 matrix
      return DetOp::fwd(x.col(0),x.col(1),x.col(2)); 

    else  {
      auto ret = cofactor_matrix_enclosure(x);
      return ret.second;
    }
  }

  inline bool DetOp::defined([[maybe_unused]] const IntervalMatrix& x)
  {
     return true;
  }

  inline std::tuple<IntervalMatrix> DetOp::fwd_Jacobian(const IntervalMatrix& x){
     if (x.rows()==1) return { { { 1 } } };
     if (x.rows()==2) {
         return { { { x(1,1), -x(0,1), -x(1,0), x(0,0) } } };
     }
     auto ret1 = cofactor_matrix_enclosure(x);
     return { ret1.first.reshaped<Eigen::ColMajor>(1,x.size()) };
  }


  inline void DetOp::bwd(const Interval& y, IntervalMatrix& x)
  {
    assert_release(x.is_squared() && "can only compute determinants for a square matrix");
//    assert_release((x.rows() == 1 || x.rows() == 2) && "determinant not yet computable for n×n matrices, n>2");

    if(x.rows() == 1) // 1×1 matrix
      x(0,0) &= y;

    else if(x.rows() == 2) // 2×2 matrix
    {
        IntervalVector x1=x.col(0);
        IntervalVector x2=x.col(1);
        DetOp::bwd(y,x1,x2);
        IntervalMatrix m(2,2);
        m.col(0)=x1; 
        m.col(1)=x2;
        x &= m;
    }

    else if(x.rows() == 3) // 3×3 matrix
    {
        IntervalVector x1=x.col(0);
        IntervalVector x2=x.col(1);
        IntervalVector x3=x.col(2);
        DetOp::bwd(y,x1,x2,x3);
        IntervalMatrix m(3,3);
        m.col(0)=x1; 
        m.col(1)=x2;
        m.col(2)=x3;
        x &= m;
    }

    else /* we only check that the determinant intersects y */
    {
      auto ret = cofactor_matrix_enclosure(x);
      if (ret.second.is_disjoint(y)) x.set_empty();
      // otherwise, do nothing 
    }
  }

  inline Interval DetOp::fwd(const IntervalVector& x1, const IntervalVector& x2)
  {
    assert_release(x1.size() == 2 && x2.size() == 2 && "determinant only computable for pairs of 2d vectors");
    return x1[0]*x2[1]-x1[1]*x2[0];
  }

  inline bool DetOp::defined([[maybe_unused]] const IntervalVector& x1, [[maybe_unused]] const IntervalVector& x2)
  {
     return true;
  }

  inline std::tuple<IntervalMatrix,IntervalMatrix> DetOp::fwd_Jacobian(const IntervalVector& x1, const IntervalVector& x2){
     return { { { x2[1], -x2[0] } }, { { -x1[1], x1[0] } } };
  }

  inline void DetOp::bwd(const Interval& y, IntervalVector& x1, IntervalVector& x2)
  {
    assert_release(x1.size() == 2 && x2.size() == 2 && "determinant only computable for pairs of 2d vectors");
    Interval z1 = x1[0]*x2[1], z2 = x2[0]*x1[1];
    SubOp::bwd(y, z1, z2);
    MulOp::bwd(z1, x1[0], x2[1]);
    MulOp::bwd(z2, x2[0], x1[1]);
  }

  inline Interval DetOp::fwd(const IntervalVector& x1, const IntervalVector& x2, const IntervalVector& x3)
  {
    assert_release(x1.size() == 3 && x2.size() == 3 && x3.size() == 3 && "determinant only computable for triplet of 3d vectors");
    return x1.dot(CrossProdOp::fwd(x2,x3));
  }

  inline bool DetOp::defined([[maybe_unused]] const IntervalVector& x1, [[maybe_unused]] const IntervalVector& x2, [[maybe_unused]] const IntervalVector& x3)
  {
     return true;
  }

  inline std::tuple<IntervalMatrix,IntervalMatrix,IntervalMatrix> 
	DetOp::fwd_Jacobian(const IntervalVector& x1, 
		const IntervalVector& x2, const IntervalVector& x3){
    return {
             CrossProdOp::fwd(x2,x3).transpose(),
             CrossProdOp::fwd(x3,x1).transpose(),
             CrossProdOp::fwd(x1,x2).transpose()
           };
  }


  inline void DetOp::bwd(const Interval& y, IntervalVector& x1, IntervalVector& x2, IntervalVector& x3)
  {
    assert_release(x1.size() == 3 && x2.size() == 3 && x3.size() == 3 && "determinant only computable for triplet of 3d vectors");
    
    IntervalRow z = CrossProdOp::fwd(x1,x2).transpose();
    MulOp::bwd(y,z,x3);
    CrossProdOp::bwd(z.transpose(), x1, x2);
  }
}
