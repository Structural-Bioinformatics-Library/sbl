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
#ifndef _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_MPFI_HPP_
#define _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_MPFI_HPP_

/** \file Trigonometric_interval_kernel_mpfi.hpp
    \brief Kernel defining trigonometric operations over number types.
    \author Sebastien Loriot
    \details
    <b>Namespace</b>: GT\n

    <b>Dependency level</b>: 0\n

    <b>External Dependency list</b> :\n

    \li CGAL

    \li crlibm
*/

#ifndef _CGAL_INTERVAL_NT_H_
#define _CGAL_INTERVAL_NT_H_
#include <CGAL/Interval_nt.h>
#endif
#include <CGAL/Gmpfr.h>

#ifndef _MPFI_H_
#define _MPFI_H_
#include <mpfi.h>
#endif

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

      //Constructions

    public:

      class Get_intersection_with_R_plus;

      class Multiply_by_pi;

      class Get_arc_cosinus;

      class Get_cosine;

      class Get_sinus;

      class Get_arc_tangent_2;

      class Get_tangent;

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

        mpfi_t v, pi;
        mpfi_init2(v, 200);
        mpfi_init2(pi, 200);
        mpfi_set_d(v, CGAL::to_double(value));
        mpfi_const_pi(pi);
        mpfi_mul(v, pi, v);

        double output = mpfi_get_d(v);

        mpfi_clear(v);
        mpfi_clear(pi);

        return output;
      }

      template <bool PROTECTED>
      inline CGAL::Interval_nt<PROTECTED> operator()(const CGAL::Interval_nt<PROTECTED>& value)const
      {
        CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);

        mpfi_t l, u, pi;
        mpfi_init2(l, 200);
        mpfi_init2(u, 200);
        mpfi_init2(pi, 200);
        mpfi_set_d(l, value.inf());
        mpfi_set_d(u, value.sup());
        mpfi_const_pi(pi);
        mpfi_mul(l, pi, l);
        mpfi_mul(u, pi, u);

        int cmp = mpfi_cmp(l, u);
        CGAL::Interval_nt<PROTECTED> output
          (cmp <= 0 ? mpfi_get_d(l) : mpfi_get_d(u),
           cmp <= 0 ? mpfi_get_d(u) : mpfi_get_d(l));

        mpfi_clear(l);
        mpfi_clear(u);
        mpfi_clear(pi);

        return output;
      }

    };//end class Multiply_by_pi

    class Trigonometric_interval_kernel::Get_arc_cosinus
    {

      //Functors

    public:

      inline double operator()(double angle)const
      {
        assert(angle >= -1 && angle <= 1);

        return std::acos(angle);
      }

      template <bool PROTECTED>
      inline CGAL::Interval_nt<PROTECTED> operator()(const CGAL::Interval_nt<PROTECTED>& value)const
      {
        assert(value.sup() >= -1 && value.inf() <= 1);

        CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);

        mpfi_t l, u;
        mpfi_init_set_d(l, value.inf());
        mpfi_init_set_d(u, value.sup());

        if(value.inf() <= -1)
          mpfi_const_pi(l);
        else
          mpfi_acos(l, l);

        if(value.sup() >= 1)
          mpfi_set_d(u, 0);
        else
          mpfi_acos(u, u);

        int cmp = mpfi_cmp(l, u);
        if(cmp == 0)
          {
            CGAL::Interval_nt<PROTECTED> output(mpfi_get_d(l));
            mpfi_clear(l);
            mpfi_clear(u);
            return output;
          }
        else
          {
            CGAL::Interval_nt<PROTECTED> output
              (cmp < 0 ? mpfi_get_d(l) : mpfi_get_d(u),
               cmp < 0 ? mpfi_get_d(u) : mpfi_get_d(l));
            mpfi_clear(l);
            mpfi_clear(u);
            return output;
          }

      }
      inline CGAL::Gmpfr operator()(CGAL::Gmpfr value)const
      {
        assert(value >= -1 && value <= 1);
        CGAL::Gmpfr acos;
        mpfr_acos(acos.fr(),value.fr(),MPFR_RNDN);
        return acos;
      }

    };//end class Get_arc_cosinus

    class Trigonometric_interval_kernel::Get_cosine
    {

      //Functors

    public:

      inline double operator()(double angle)const
      {
        return std::cos(angle);
      }

      template <bool PROTECTED>
      inline CGAL::Interval_nt<PROTECTED> operator()(const CGAL::Interval_nt<PROTECTED>& angle)const
      {
        CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);

        mpfi_t l, u;
        mpfi_init_set_d(l, angle.inf());
        mpfi_init_set_d(u, angle.sup());

        mpfi_cos(l, l);

        mpfi_cos(u, u);

        int cmp = mpfi_cmp(l, u);
        if(cmp == 0)
          {
            CGAL::Interval_nt<PROTECTED> output(mpfi_get_d(l));
            mpfi_clear(l);
            mpfi_clear(u);
            return output;
          }
        else
          {
            CGAL::Interval_nt<PROTECTED> output
              (cmp < 0 ? mpfi_get_d(l) : mpfi_get_d(u),
               cmp < 0 ? mpfi_get_d(u) : mpfi_get_d(l));
            mpfi_clear(l);
            mpfi_clear(u);
            return output;
          }

      }
      inline CGAL::Gmpfr operator()(CGAL::Gmpfr value)const
      {
        CGAL::Gmpfr cos;
        mpfr_cos(cos.fr(),value.fr(),MPFR_RNDN);
        return cos;
      }

    };//end class Get_cosine

    class Trigonometric_interval_kernel::Get_sinus
    {

      //Functors

    public:

      inline double operator()(double angle)const
      {
        return std::sin(angle);
      }

      template <bool PROTECTED>
      inline CGAL::Interval_nt<PROTECTED> operator()(const CGAL::Interval_nt<PROTECTED>& angle)const
      {
        CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);

        mpfi_t l, u;
        mpfi_init_set_d(l, angle.inf());
        mpfi_init_set_d(u, angle.sup());

        mpfi_sin(l, l);

        mpfi_sin(u, u);

        int cmp = mpfi_cmp(l, u);
        if(cmp == 0)
          {
            CGAL::Interval_nt<PROTECTED> output(mpfi_get_d(l));
            mpfi_clear(l);
            mpfi_clear(u);
            return output;
          }
        else
          {
            CGAL::Interval_nt<PROTECTED> output
              (cmp < 0 ? mpfi_get_d(l) : mpfi_get_d(u),
               cmp < 0 ? mpfi_get_d(u) : mpfi_get_d(l));
            mpfi_clear(l);
            mpfi_clear(u);
            return output;
          }

      }
      inline CGAL::Gmpfr operator()(CGAL::Gmpfr value)const
      {
        CGAL::Gmpfr sin;
        mpfr_sin(sin.fr(),value.fr(),MPFR_RNDN);
        return sin;
      }

    };//end class Get_sinus

    class Trigonometric_interval_kernel::Get_tangent
    {

      //Functors

    public:

      inline double operator()(double angle)const
      {
        return std::tan(angle);
      }

      inline CGAL::Gmpfr operator()(CGAL::Gmpfr value)const
      {
        CGAL::Gmpfr tan;
        mpfr_tan(tan.fr(),value.fr(),MPFR_RNDN);
        return tan;
      }

    };//end class Get_tangent

    class Trigonometric_interval_kernel::Get_arc_tangent_2
    {

      //Functors

    public:

      inline double operator()(double angle1,double angle2)const
      {
        return std::atan2(angle1,angle2);
      }

      inline CGAL::Gmpfr operator()(CGAL::Gmpfr value1,CGAL::Gmpfr value2)const
      {
        CGAL::Gmpfr atan;
        mpfr_atan2(atan.fr(),value1.fr(),value2.fr(),MPFR_RNDN);
        return atan;
      }

    };//end class Get_tangent

  }//end namespace GT

}//end namespace SBL


#endif
