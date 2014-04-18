#ifndef _SBL_GT_UNION_OF_BALLS_VOLUME_3_DETERMINANT_TWO_ROOTS_HPP_
#define _SBL_GT_UNION_OF_BALLS_VOLUME_3_DETERMINANT_TWO_ROOTS_HPP_

/** \file Union_of_balls_volume_3_determinant_two_roots.hpp
    \brief Computation of the determinant of a 3X3 matrix with two lines of roots.
    \author Tom Dreyfus and Sebastien Loriot
    \details 
    <b>Namespace</b>: GT\n

    <b>Dependency level</b>: 0\n
 
    <b>External Dependency list</b> : 

    \li CGAL

    \li boost  
    
*/

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

#ifndef _CGAL_SQRT_EXTENSION_H_
#define _CGAL_SQRT_EXTENSION_H_
#include <CGAL/Sqrt_extension.h>
#endif

#ifndef _CGAL_SQRT_EXTENSION_H_
#define _CGAL_SQRT_EXTENSION_H_
#include <boost/tuple/tuple.hpp>
#endif

namespace SBL
{

  namespace GT
  {
    
    //List of classes
    struct Union_of_balls_volume_3_determinant_two_roots;

    /**
       \addPackageInternalComponent{Union_of_balls_surface_volume_3,
       \class Union_of_balls_volume_3_determinant_two_roots

       \brief Functor computing the determinant of a 3X3 matrix with two lines of roots.
       }
     */
    struct Union_of_balls_volume_3_determinant_two_roots
    {

    public:
    
      template <class Point3>
      inline CGAL::Sign operator()(const Point3& p, 
				   const Point3& q,
				   const Point3& r,
				   const Point3& s)const;
    
      template <class Point3, class CircularArcPoint3>
      inline CGAL::Sign operator()(const Point3& p, 
				   const CircularArcPoint3& q,
				   const Point3& r,
				   const Point3& s)const;
    
      template <class Point3, class CircularArcPoint3>
      inline CGAL::Sign operator()(const Point3& p, 
				   const Point3& q,
				   const CircularArcPoint3& r,
				   const Point3& s)const;
    
      template <class Point3, class CircularArcPoint3>
      inline CGAL::Sign operator()(const Point3& p, 
				   const CircularArcPoint3& q,
				   const CircularArcPoint3& r,
				   const Point3& s)const;
    
      template <class FT>
      CGAL::Sign
      operator()(const FT& a00, const FT& a01, const FT& a02,
		 const FT& a10, const FT& a11, const FT& a12,
		 const FT& a20, const FT& a21, const FT& a22)const;
    
      template <class FT1, class FT2>
      inline CGAL::Sign operator()(const FT1& a00, const FT1& a01, const FT2& a02,
				   const FT1& a10, const FT1& a11, const FT2& a12,
				   const FT1& a20, const FT1& a21, const FT2& a22)const;
    
      template <class FT1, class FT2>
      inline CGAL::Sign operator()(const FT1& a00, const FT2& a01, const FT2& a02,
				   const FT1& a10, const FT2& a11, const FT2& a12,
				   const FT1& a20, const FT2& a21, const FT2& a22)const;
    
      template <class FT1, class FT2>
      inline CGAL::Sign operator()(const FT2& a00, const FT1& a01, const FT2& a02,
				   const FT2& a10, const FT1& a11, const FT2& a12,
				   const FT2& a20, const FT1& a21, const FT2& a22)const;
    
      template <class FT1, class FT2>
      inline CGAL::Sign operator()(const FT1& a00, 
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a01,
				   const FT1& a02,
				   const FT1& a10, 
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a11,
				   const FT1& a12,
				   const FT1& a20, 
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a21,
				   const FT1& a22)const;
    
      template <class FT1, class FT2>
      inline CGAL::Sign operator()(const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a00, 
				   const FT1& a01,
				   const FT1& a02,
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a10, 
				   const FT1& a11,
				   const FT1& a12,
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a20, 
				   const FT1& a21,
				   const FT1& a22)const;
    
      template <class FT1, class FT2>
      inline CGAL::Sign operator()(const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a00, 
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a01,
				   const FT1& a02,
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a10, 
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a11,
				   const FT1& a12,
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a20, 
				   const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a21,
				   const FT1& a22)const;

    private:

      template <class FT, class SqrtExtension>
      inline boost::tuple<FT, FT, FT, FT> multiply_sqrt_extensions(const SqrtExtension& x, 
								   const SqrtExtension& y)const;

      template <class SqrtExtension>
      inline SqrtExtension a_minus_b_squared(const SqrtExtension& x, 
					     const SqrtExtension& y)const;

      template <class SqrtExtension>
      inline CGAL::Sign determine_sign(const SqrtExtension& x, 
				       const SqrtExtension& y, 
				       const SqrtExtension& z,
				       const CGAL::Sign& sign)const;

    
    
    };//end struct Union_of_balls_volume_3_determinant_two_roots
  
    
    template <class Point3>
    CGAL::Sign
    Union_of_balls_volume_3_determinant_two_roots::
    operator()(const Point3& p, 
	       const Point3& q,
	       const Point3& r,
	       const Point3& s)const
    {
      return (*this)(q.x() - p.x(), r.x() - p.x(), s.x() - p.x(),
		     q.y() - p.y(), r.y() - p.y(), s.y() - p.y(),
		     q.z() - p.z(), r.z() - p.z(), s.z() - p.z());
    }
    
    template <class Point3, class CircularArcPoint3>
    CGAL::Sign
    Union_of_balls_volume_3_determinant_two_roots::
    operator()(const Point3& p, 
	       const CircularArcPoint3& q,
	       const Point3& r,
	       const Point3& s)const
    {
      return (*this)(q.x() - p.x(), r.x() - p.x(), s.x() - p.x(),
		     q.y() - p.y(), r.y() - p.y(), s.y() - p.y(),
		     q.z() - p.z(), r.z() - p.z(), s.z() - p.z());
    }
    
    template <class Point3, class CircularArcPoint3>
    CGAL::Sign
    Union_of_balls_volume_3_determinant_two_roots::
    operator()(const Point3& p, 
	       const Point3& q,
	       const CircularArcPoint3& r,
	       const Point3& s)const
    {
      return (*this)(q.x() - p.x(), r.x() - p.x(), s.x() - p.x(),
		     q.y() - p.y(), r.y() - p.y(), s.y() - p.y(),
		     q.z() - p.z(), r.z() - p.z(), s.z() - p.z());
    }

    
    template <class Point3, class CircularArcPoint3>
    CGAL::Sign
    Union_of_balls_volume_3_determinant_two_roots::
    operator()(const Point3& p, 
	       const CircularArcPoint3& q,
	       const CircularArcPoint3& r,
	       const Point3& s)const
    {
      return (*this)(q.x() - p.x(), r.x() - p.x(), s.x() - p.x(),
		     q.y() - p.y(), r.y() - p.y(), s.y() - p.y(),
		     q.z() - p.z(), r.z() - p.z(), s.z() - p.z());
    }

    template <class FT1, class FT2>
    CGAL::Sign
    Union_of_balls_volume_3_determinant_two_roots::
    operator()(const FT1& a00, const FT1& a01, const FT2& a02,
	       const FT1& a10, const FT1& a11, const FT2& a12,
	       const FT1& a20, const FT1& a21, const FT2& a22)const
    {
      return CGAL::sign(a00*(a11*a22 - a12*a21) - a10*(a01*a22 - a02*a21) + a20*(a01*a12 - a02*a11));
    }

    template <class FT1, class FT2>
    CGAL::Sign
    Union_of_balls_volume_3_determinant_two_roots::
    operator()(const FT1& a00, const FT2& a01, const FT2& a02,
	       const FT1& a10, const FT2& a11, const FT2& a12,
	       const FT1& a20, const FT2& a21, const FT2& a22)const
    {
      return CGAL::sign(a00*(a11*a22 - a12*a21) - a10*(a01*a22 - a02*a21) + a20*(a01*a12 - a02*a11));
    }

    template <class FT1, class FT2>
    CGAL::Sign
    Union_of_balls_volume_3_determinant_two_roots::
    operator()(const FT2& a00, const FT1& a01, const FT2& a02,
	       const FT2& a10, const FT1& a11, const FT2& a12,
	       const FT2& a20, const FT1& a21, const FT2& a22)const
    {
      return CGAL::sign(a00*(a11*a22 - a12*a21) - a10*(a01*a22 - a02*a21) + a20*(a01*a12 - a02*a11));
    }

    template <class FT>
    CGAL::Sign
    Union_of_balls_volume_3_determinant_two_roots::
    operator()(const FT& a00, const FT& a01, const FT& a02,
	       const FT& a10, const FT& a11, const FT& a12,
	       const FT& a20, const FT& a21, const FT& a22)const
    {
      return CGAL::sign(a00*(a11*a22 - a12*a21) - a10*(a01*a22 - a02*a21) + a20*(a01*a12 - a02*a11));
    }

    template <class FT1, class FT2>
    CGAL::Sign
    Union_of_balls_volume_3_determinant_two_roots::
    operator()(const FT1& a00, 
	       const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a01, const FT1& a02,
	       const FT1& a10, 
	       const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a11, const FT1& a12,
	       const FT1& a20, 
	       const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a21, const FT1& a22)const
    {
      return (*this)(CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >(a00), a01, a02,
		     CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >(a10), a11, a12,
		     CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >(a20), a21, a22);
    }

    template <class FT1, class FT2>
    CGAL::Sign
    Union_of_balls_volume_3_determinant_two_roots::
    operator()(const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a00, 
	       const FT1& a01, const FT1& a02,
	       const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a10, 
	       const FT1& a11, const FT1& a12,
	       const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a20, 
	       const FT1& a21, const FT1& a22)const
    {
      return (*this)(a00, CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >(a01), a02,
		     a10, CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >(a11), a12,
		     a20, CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >(a21), a22);
    }

    template <class FT1, class FT2>
    CGAL::Sign
    Union_of_balls_volume_3_determinant_two_roots::
    operator()(const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a00, 
	       const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a01,
	       const FT1& a02,
	       const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a10, 
	       const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a11,
	       const FT1& a12,
	       const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a20, 
	       const CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> >& a21,
	       const FT1& a22)const
    {
      typedef CGAL::Sqrt_extension<FT2, FT2, CGAL::Boolean_tag<true>, CGAL::Boolean_tag<true> > Sqrt_extension;
      assert((a00.root() == a10.root() || !a00.is_extended() || !a10.is_extended()) &&
	     (a00.root() == a20.root() || !a00.is_extended() || !a20.is_extended()) &&
	     (a10.root() == a20.root() || !a10.is_extended() || !a20.is_extended()));
      assert((a01.root() == a11.root() || !a01.is_extended() || !a11.is_extended()) &&
	     (a01.root() == a21.root() || !a01.is_extended() || !a21.is_extended()) &&
	     (a11.root() == a21.root() || !a11.is_extended() || !a21.is_extended()));
    
      Sqrt_extension m0 = a11*a22 - a21*a12;
      Sqrt_extension m1 = a01*a22 - a02*a21;
      Sqrt_extension m2 = a01*a12 - a02*a11;

      boost::tuple<FT2,FT2,FT2,FT2> t0 = this->template multiply_sqrt_extensions<FT2>(a00, m0);
      boost::tuple<FT2,FT2,FT2,FT2> t1 = this->template multiply_sqrt_extensions<FT2>(a10, m1);
      boost::tuple<FT2,FT2,FT2,FT2> t2 = this->template multiply_sqrt_extensions<FT2>(a20, m2);
    
      FT2 a = t0.get<0>() - t1.get<0>() + t2.get<0>();
      FT2 b = t0.get<1>() - t1.get<1>() + t2.get<1>();
      FT2 c = t0.get<2>() - t1.get<2>() + t2.get<2>();
      FT2 d = t0.get<3>() - t1.get<3>() + t2.get<3>();

      Sqrt_extension pr1(FT2(0), b, a00.root());
      Sqrt_extension pr2(FT2(0), c, m0.root());
      Sqrt_extension pr12(FT2(0), d, a00.root()*m0.root());
  
      CGAL::Sign sign_of_a = CGAL::sign(a);
      CGAL::Sign sign_of_b = CGAL::sign(b);
      CGAL::Sign sign_of_c = CGAL::sign(c);
      CGAL::Sign sign_of_d = CGAL::sign(d);
  
      unsigned nb_plus=
	(sign_of_a == CGAL::POSITIVE ? 1 : 0) +
	(sign_of_b == CGAL::POSITIVE ? 1 : 0) +
	(sign_of_c == CGAL::POSITIVE ? 1 : 0) +
	(sign_of_d == CGAL::POSITIVE ? 1 : 0);  
    
      unsigned nb_zero=
	(sign_of_a == CGAL::ZERO ? 1 : 0) +
	(sign_of_b == CGAL::ZERO ? 1 : 0) +
	(sign_of_c == CGAL::ZERO ? 1 : 0) +
	(sign_of_d == CGAL::ZERO ? 1 : 0);
    
      switch(nb_zero)
	{
	case 4:
	  return CGAL::ZERO;
	case 3:
	  return nb_plus == 0 ? CGAL::NEGATIVE : CGAL::POSITIVE;
	case 2:
	  switch(nb_plus)
	    {
	    case 0:
	      return CGAL::NEGATIVE;
	    case 1:
	      {
		CGAL::Sign current_sign = CGAL::POSITIVE;
		if (sign_of_a == CGAL::ZERO) {sign_of_a=current_sign; current_sign=CGAL::NEGATIVE;}
		if (sign_of_b == CGAL::ZERO) {sign_of_b=current_sign; current_sign=CGAL::NEGATIVE;}
		if (sign_of_c == CGAL::ZERO) {sign_of_c=current_sign; current_sign=CGAL::NEGATIVE;}
		if (sign_of_d == CGAL::ZERO) {sign_of_d=current_sign; assert(current_sign==CGAL::NEGATIVE);}
		nb_plus=2;
	      }
	      break;
	    case 2:
	      return CGAL::POSITIVE;
	    default: assert(false);
	    }
	  break;
	case 1:
	  switch(nb_plus){
	  case 0:
	    return CGAL::NEGATIVE;
	  case 1:
	    nb_plus=2;
	    if (sign_of_a==CGAL::ZERO) {sign_of_a=CGAL::POSITIVE; break;}
	    if (sign_of_b==CGAL::ZERO) {sign_of_b=CGAL::POSITIVE; break;}
	    if (sign_of_c==CGAL::ZERO) {sign_of_c=CGAL::POSITIVE; break;}
	    CGAL_precondition(sign_of_d==CGAL::ZERO);
	    sign_of_d=CGAL::POSITIVE; 
	    break;
	  case 2:
	    if (sign_of_a==CGAL::ZERO) {sign_of_a=CGAL::NEGATIVE; break;}
	    if (sign_of_b==CGAL::ZERO) {sign_of_b=CGAL::NEGATIVE; break;}
	    if (sign_of_c==CGAL::ZERO) {sign_of_c=CGAL::NEGATIVE; break;}
	    CGAL_precondition(sign_of_d==CGAL::ZERO);
	    sign_of_d=CGAL::NEGATIVE; 
	    break;
	  default:
	    CGAL_precondition(nb_plus==3);
	    return CGAL::POSITIVE;
	  }
	  break;
	default:
	  CGAL_precondition(nb_zero==0);
	}

      if (nb_plus == 4 || nb_plus == 0)
	return nb_plus == 0 ? CGAL::NEGATIVE : CGAL::POSITIVE;
    
      if (nb_plus == 2)
	{
	  if(sign_of_a == sign_of_b)
	    return sign_of_a *
	      CGAL::compare(Sqrt_extension(a*a+b*b*a00.root(),2*a*b,a00.root()), 
			    Sqrt_extension(c*c*m0.root()+d*d*a00.root()*m0.root(),2*c*d*m0.root(),a00.root())
			    );
	  if ( sign_of_a==sign_of_c )
	    return sign_of_a *
	      CGAL::compare(Sqrt_extension(a*a+c*c*m0.root(),2*a*c-2*b*d*a00.root(),m0.root()), 
			    Sqrt_extension(b*b*a00.root(),d*d,a00.root()*m0.root())
			    );
	  CGAL_precondition( sign_of_a==sign_of_d );
	  return sign_of_a*
	    CGAL::compare(Sqrt_extension(a*a+d*d+a00.root()*m0.root(),2*a*d,a00.root()*m0.root()),
			  Sqrt_extension(b*b*a00.root()+c*c*m0.root(),2*b*c,a00.root()*m0.root())
			  );
	}
    
      CGAL_precondition(nb_plus==3 || nb_plus==1);
      CGAL_precondition(nb_zero==0);
    
      if (sign_of_a==sign_of_b && sign_of_a==sign_of_c){
	Sqrt_extension exp1(d*d*a00.root()*m0.root()-a*a-b*b*a00.root()-c*c*m0.root(),
			    -2*b*c,
			    a00.root()*m0.root());
	Sqrt_extension exp21(FT2(0),2*a*b,a00.root());
	Sqrt_extension exp22(FT2(0),-2*a*c,m0.root());
      
	CGAL::Sign sign_of_exp1 = CGAL::sign(exp1);
	CGAL::Sign sign_of_exp21_22 = CGAL::compare(exp21,exp22);
	if(sign_of_exp1 != sign_of_exp21_22)
	  return sign_of_d*sign_of_exp1;
	Sqrt_extension sq_exp2=a_minus_b_squared(exp21,exp22);
	CGAL::Sign sign_of_sexp1_sexp2 = CGAL::compare(CGAL::square(exp1),sq_exp2);
	return sign_of_d*sign_of_exp1*sign_of_sexp1_sexp2;
      }
      if (sign_of_a==sign_of_b && sign_of_a==sign_of_d){
	Sqrt_extension exp1(c*c*m0.root()-a*a-b*b*a00.root()-d*d*a00.root()*m0.root(),
			    -2*a*d,
			    a00.root()*m0.root());
	Sqrt_extension exp21(FT2(0),2*a*b,a00.root());
	Sqrt_extension exp22(FT2(0),-2*b*d*a00.root(),m0.root());
      
	return this->determine_sign(exp1, exp21, exp22, sign_of_c);   
      }
      if (sign_of_a==sign_of_c && sign_of_a==sign_of_d){
	Sqrt_extension exp1(b*b*a00.root()-a*a-c*c*m0.root()-d*d*a00.root()*m0.root(),
			    -2*a*d,
			    a00.root()*m0.root());
	Sqrt_extension exp21(FT2(0),2*a*c,m0.root());
	Sqrt_extension exp22(FT2(0),-2*c*d*m0.root(),a00.root());
      
	return this->determine_sign(exp1, exp21, exp22, sign_of_b);   
      }
      assert(sign_of_b==sign_of_c && sign_of_b==sign_of_d);
    
      Sqrt_extension exp1(a*a-b*b*a00.root()-c*c*m0.root()-d*d*a00.root()*m0.root(),
			  -2*b*c,
			  a00.root()*m0.root());
      Sqrt_extension exp21(FT2(0), 2*b*d*a00.root(), m0.root());
      Sqrt_extension exp22(FT2(0), -2*c*d*m0.root(), a00.root());
    
      return this->determine_sign(exp1, exp21, exp22, sign_of_a);   
    }

    template <class FT, class SqrtExtension>
    boost::tuple<FT, FT, FT, FT> 
    Union_of_balls_volume_3_determinant_two_roots::
    multiply_sqrt_extensions(const SqrtExtension& x, const SqrtExtension& y)const
    {
      return boost::make_tuple(x.a0()*y.a0(),
			       x.a1()*y.a0(),
			       x.a0()*y.a1(),
			       x.a1()*y.a1());
    }

    template <class SqrtExtension>
    SqrtExtension
    Union_of_balls_volume_3_determinant_two_roots::
    a_minus_b_squared(const SqrtExtension& x, const SqrtExtension& y)const
    {
      assert(x.a0()==0 && y.a0()==0);
  
      return SqrtExtension(x.a1()*x.a1()*x.root()+y.a1()*y.a1()*y.root(),
			   -2*x.a1()*y.a1(),
			   x.root()*y.root());
    }

    template <class SqrtExtension>
    CGAL::Sign
    Union_of_balls_volume_3_determinant_two_roots::
    determine_sign(const SqrtExtension& x, const SqrtExtension& y, const SqrtExtension& z,
		   const CGAL::Sign& sign)const
    {
      CGAL::Sign sign_of_x = CGAL::sign(x);
      CGAL::Sign sign_of_yz = CGAL::compare(y, z);
      if(sign_of_x != sign_of_yz)
	return sign*sign_of_x;
      SqrtExtension sq_yz = a_minus_b_squared(y, z);
      CGAL::Sign sign_of_syz = CGAL::compare(CGAL::square(x), sq_yz);
      return sign * sign_of_x * sign_of_syz; 
    }

  }//end namespace GT

}//end namespace SBL


#endif


