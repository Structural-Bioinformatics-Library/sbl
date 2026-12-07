// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
#ifndef _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_BOOST_HPP_
#define _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_BOOST_HPP_

/** \file Trigonometric_interval_kernel_boost.hpp
    \brief Kernel defining trigonometric operations over number types.
    \author Sebastien Loriot
    \details 
    <b>Namespace</b>: GT\n

    <b>Dependency level</b>: 0\n
 
    <b>External Dependency list</b> :\n

    \li CGAL

    \li boost
*/

#ifndef _MPFR_H_
#define _MPFR_H_
#include <mpfr.h>
#endif

#ifndef _CGAL_INTERVAL_NT_H_
#define _CGAL_INTERVAL_NT_H_
#include <CGAL/Interval_nt.h>
#endif

#ifndef _BOOST_NUMERIC_INTERVAL_HPP_
#define _BOOST_NUMERIC_INTERVAL_HPP_
#include <boost/numeric/interval.hpp>
#endif

//#ifndef _CGAL_GMPFR_H_
//#define _CGAL_GMPFR_H_
#include <CGAL/Gmpfr.h>
//#endif

namespace SBL
{

  namespace GT
  {

    //List of classes
    class Trigonometric_interval_kernel;

    /**
     */
    class Trigonometric_interval_kernel
    {

      //Public Types

    public:

      typedef Trigonometric_interval_kernel  Self;

      typedef CGAL::Interval_nt<false>       Interval;

    private:

      //From Boost example transc.cpp for using MPFR
      class full_rounding : public boost::numeric::interval_lib::rounded_transc_exact<double>
      {
      private:
	typedef int mpfr_func(mpfr_t, const __mpfr_struct*, mp_rnd_t);
	double invoke_mpfr(double x, mpfr_func f, mp_rnd_t r) {
	  mpfr_t xx;
	  mpfr_init_set_d(xx, x, GMP_RNDN);
	  f(xx, xx, r);
	  double res = mpfr_get_d(xx, r);
	  mpfr_clear(xx);
	  return res;
	}
      public:
# define GENR_FUNC(name)						\
	double name##_down(double x) { return invoke_mpfr(x, mpfr_##name, GMP_RNDD); } \
	double name##_up  (double x) { return invoke_mpfr(x, mpfr_##name, GMP_RNDU); }
	GENR_FUNC(exp)
	GENR_FUNC(log)
	GENR_FUNC(sin)
	GENR_FUNC(cos)
	GENR_FUNC(tan)
	GENR_FUNC(asin)
	GENR_FUNC(acos)
	GENR_FUNC(atan)
	GENR_FUNC(sinh)
	GENR_FUNC(cosh)
	GENR_FUNC(tanh)
	GENR_FUNC(asinh)
	GENR_FUNC(acosh)
	GENR_FUNC(atanh)
      };

      //Constructions

    public:

      class Get_intersection_with_R_plus;

      class Multiply_by_pi;

      class Get_arc_cosinus;

      class Get_cosine;

      class Get_sinus;

    };//end class Trigonometric_interval_kernel;

    class Trigonometric_interval_kernel::Get_intersection_with_R_plus
    {

      //Functors
    
    public:

      inline Interval operator()(const Interval& value)const
      {
      
	assert(value.sup() >= 0);
	if(value.inf() > 0)
	  return value;
	else
	  return Interval(0, value.sup());
      }

      template <class NT>
      inline const NT& operator()(const NT& value)const
      {
	return value;
      }

    };//end class Multiply_by_pi

    class Trigonometric_interval_kernel::Multiply_by_pi
    {

      //Functors
    
    public:

      template <class NT>
      inline double operator()(const NT& value)const
      {

	CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);

	boost::numeric::interval<double> v = boost::numeric::interval<double>(CGAL::to_double(value))* boost::numeric::interval<double>(CGAL_PI);
	
	return boost::numeric::median<double>(v);
      }

      template <bool PROTECTED>
      inline CGAL::Interval_nt<PROTECTED> operator()(const CGAL::Interval_nt<PROTECTED>& value)const
      {      
	CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);
	boost::numeric::interval<double> v(value.inf(), value.sup());
	v = v* boost::numeric::interval<double>(CGAL_PI);
	return CGAL::Interval_nt<PROTECTED>(boost::numeric::lower<double>(v), boost::numeric::upper<double>(v));
      }

    };//end class Multiply_by_pi

    class Trigonometric_interval_kernel::Get_arc_cosinus
    {

      //Functors
    
    public:

    inline double operator()(double x)const  {
        //Possible imprecision, we set it.
        if(x < -1)
            x = -1;
        if(x > 1)
            x = 1;
        assert(x >= -1 && x <= 1);
        return std::acos(x);
    }

    template <bool PROTECTED>
    inline CGAL::Interval_nt<PROTECTED> operator()(const CGAL::Interval_nt<PROTECTED>& value)const {     
        assert(value.sup() >= -1 && value.inf() <= 1);

        CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);
        boost::numeric::interval<double, boost::numeric::interval_lib::policies<boost::numeric::interval_lib::save_state<full_rounding>,
                                        boost::numeric::interval_lib::checking_strict<double> > >
            v(value.inf(), value.sup());
        if(value.inf() >= 1)
            return CGAL::Interval_nt<PROTECTED>(std::acos(1), std::acos(1));
        if(value.sup() <= -1)
            return CGAL::Interval_nt<PROTECTED>(std::acos(-1), std::acos(-1));
        v = boost::numeric::acos(v);
        return CGAL::Interval_nt<PROTECTED>(boost::numeric::lower(v), boost::numeric::upper(v));
    }

    inline CGAL::Gmpfr operator()(const CGAL::Gmpfr& value)const {     
        CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);
        boost::numeric::interval<double, boost::numeric::interval_lib::policies<boost::numeric::interval_lib::save_state<full_rounding>,
                                        boost::numeric::interval_lib::checking_strict<double> > >
            v(value.to_interval().first, value.to_interval().second);
        if(value.to_interval().first >= 1)
            return CGAL::Gmpfr(0);
        if(value.to_interval().second <= -1)
            return CGAL::Gmpfr(std::acos(-1));
        v = boost::numeric::acos(v);
        return CGAL::Gmpfr(0.5*(boost::numeric::lower(v) + boost::numeric::upper(v)));
    }

    };//end class Get_arc_cosinus

    class Trigonometric_interval_kernel::Get_cosine
    {

      //Functors
    
    public:

    inline double operator()(double angle)const {   return std::cos(angle); }

    template <bool PROTECTED>
    inline CGAL::Interval_nt<PROTECTED> operator()(const CGAL::Interval_nt<PROTECTED>& angle)const {           
        CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);
        boost::numeric::interval<double, boost::numeric::interval_lib::policies<boost::numeric::interval_lib::save_state<full_rounding>,
                                            boost::numeric::interval_lib::checking_strict<double> > >
        v(angle.inf(), angle.sup());
        v = boost::numeric::cos(v);
        return CGAL::Interval_nt<PROTECTED>(boost::numeric::lower(v), boost::numeric::upper(v));
    }

    CGAL::Gmpfr operator()(const CGAL::Gmpfr& angle) const{
        CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);
        boost::numeric::interval<double, boost::numeric::interval_lib::policies<boost::numeric::interval_lib::save_state<full_rounding>,
                                            boost::numeric::interval_lib::checking_strict<double> > >
                                v(angle.to_interval().first, angle.to_interval().second);
        v = boost::numeric::cos(v);
        return CGAL::Gmpfr(0.5*(boost::numeric::lower(v) + boost::numeric::upper(v)));
    }

    };//end class Get_cosine

    class Trigonometric_interval_kernel::Get_sinus
    {

      //Functors
    
public:

    inline double operator()(double angle)const  {  return std::sin(angle);   }

    template <bool PROTECTED>
    inline CGAL::Interval_nt<PROTECTED> operator()(const CGAL::Interval_nt<PROTECTED>& angle)const {           
        CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);
        boost::numeric::interval<double, boost::numeric::interval_lib::policies<boost::numeric::interval_lib::save_state<full_rounding>,
                                            boost::numeric::interval_lib::checking_strict<double> > >
        v(angle.inf(), angle.sup());
        v = boost::numeric::sin(v);
        return CGAL::Interval_nt<PROTECTED>(boost::numeric::lower(v), boost::numeric::upper(v));
    }

    CGAL::Gmpfr operator()(const CGAL::Gmpfr& angle) const{
        CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);
        boost::numeric::interval<double, boost::numeric::interval_lib::policies<boost::numeric::interval_lib::save_state<full_rounding>,
                                            boost::numeric::interval_lib::checking_strict<double> > >
                                v(angle.to_interval().first, angle.to_interval().second);
        v = boost::numeric::sin(v);
        return CGAL::Gmpfr(0.5*(boost::numeric::lower(v) + boost::numeric::upper(v)));
    }

    };//end class Get_sinus

  }//end namespace GT

}//end namespace SBL


#endif 
