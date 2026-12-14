/** 
 *  \file codac2_generic_op.h
 * ----------------------------------------------------------------------------
 *  \date       2026
 *  \author     Damien Massé
 *  \copyright  Copyright 2026 Codac Team
 *  \license    GNU Lesser General Public License (LGPL)
 */

#pragma once

#include "codac2_Scalar.h"
#include "codac2_Interval.h"
#include "codac2_AnalyticExpr.h"
#include "codac2_AnalyticExprWrapper.h"


namespace codac2
{
  /* generic forward operator , with CRTP-based static polymorphism */
  template <typename Derived>
  struct GenericFwdOp
  {
    /* define string */
    /* define output_shape */

    /* define fwd */
    /* define jacobian_shape */
    /* define fwd_Jacobian or fwd_Jacobian_with_args */
    /* define fwd_defined or fwd_defined_with_args */

    template <typename X1, typename... X>
    static inline auto fwd_natural(const X1& x1, const X&... x) {
       auto a = Derived::fwd(x1.a, x.a...);
       bool defined = 
           Derived::defined_with_args(std::tie(x1.def_domain,x.def_domain...),
                           x1.a,x.a...);
       return AnalyticType<typename Scalar<decltype(a)>::Type,decltype(a)>(
          a,
	  defined
       );
    }
    template <typename X1, typename... X>
    static inline auto fwd_centered(const X1& x1, const X&... x) {
       if (centered_form_not_available_for_args(x1,x...))
          return fwd_natural(x1,x...);

       bool defined = 
	   Derived::defined_with_args(std::tie(x1.def_domain,x.def_domain...),
			   x1.a,x.a...);
       auto a = Derived::fwd(x1.a, x.a...);
       /* for mixed differentiation, we will have to iterate
          the computation of d by columns (or by blocks?), but for classical 
          differentiation, it is not needed */
       IntervalMatrix d = 
	   Derived::fwd_Jacobian_with_args(
		std::tie(x1.da,x.da...),x1.a,x.a...);
#if 0     /* version column by column */
       IntervalMatrix d(a.size(),x1.da.cols()); /* FIXME : check size */
       for (Index c=0;c<x1.da.cols();c++) { 
           d.col(c) =
		Derived::fwd_Jacobian_with_args(
			std::tie(x1.da.col(c),x.da.col(c)...), x1.a, x.a...);
       }
#endif

       return AnalyticType<typename Scalar<decltype(a)>::Type,decltype(a)>(
          Derived::fwd(x1.m, x.m...),
          a,
          d,
          defined
       );
    }

    protected:
    /* fwd_Jacobian can exists in two versions, one directly with
       the jacobian matrices (or columns) of the argument, the other
       without the matrices.
       this function helps using the latter if the former is not available */
      template <typename TP1, typename TP2, std::size_t... Is>
      static inline void sum_product(IntervalMatrix &M,
  			const TP1 &tp1, const TP2 &tp2,
			std::index_sequence<Is...>) {
          ((M+=std::get<Is+1>(tp1)*std::get<Is+1>(tp2)),...);
      }

      template <typename TP, typename XVal1, typename... XVal>
      static inline IntervalMatrix fwd_Jacobian_with_args
		(const TP &da, const XVal1& x1, const XVal&... x) {
         auto v = Derived::fwd_Jacobian(x1,x...);
	 if (std::get<0>(v).size()==0) /* no Jacobian available */
		return std::get<0>(v);
         IntervalMatrix r = std::get<0>(v)*std::get<0>(da);
         sum_product(r,v,da,std::make_index_sequence<std::tuple_size_v<TP>-1>{});
         return r;
      }

    /* same thing with defined and defined_with_args */
      template <typename TP, std::size_t... Is>
      static inline void and_tuple(bool &b,
  			const TP &tp1,
			std::index_sequence<Is...>) {
          ((b = b && std::get<Is>(tp1)),...);
      }

      template <typename TP, typename XVal1, typename... XVal>
      static inline bool defined_with_args
		(const TP &df, const XVal1& x1, const XVal&... x) {
	 bool b=true;
	 and_tuple(b,df,std::make_index_sequence<std::tuple_size_v<TP>>{});
         return b && Derived::defined(x1,x...);
      }
    
  };
}
