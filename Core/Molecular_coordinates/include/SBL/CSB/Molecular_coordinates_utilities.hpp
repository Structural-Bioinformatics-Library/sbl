#ifndef _MOLECULAR_COORDINATES_UTILITIES_HPP_
#define _MOLECULAR_COORDINATES_UTILITIES_HPP_
#include <CGAL/Point_3.h>
#include <CGAL/Vector_3.h>
#define CGAL_USE_MPFI
#include <CGAL/Gmpfi.h>
#include <SBL/GT/Trigonometric_interval_kernel.hpp>
#include <CGAL/Cartesian.h>

/** \file Molecular_coordinates_utilities.hpp
    \brief Low level class with static methods for internal coordinates computations.
    \author Timothée O'Donnell
    \details
        <b>Namespace</b>: CSB

        <b>Dependency level</b>: 0\n

        <b>Dependency list</b> :None\n
        <b>External Dependency list</b> :
        \li CGAL
*/
namespace SBL
{

  namespace CSB
  {
  /**
  \sbl_add_package_main_class{Molecular_coordinates, Molecular_coordinates_utilities, class with static methods for internal coordinates computations.,
      \details   class with static methods for internal coordinates computations.
  }
  */
  class Molecular_coordinates_utilities;
        class Molecular_coordinates_utilities{
        public:
            typedef CGAL::Gmpfr Gmpfr;
            typedef CGAL::Point_3<CGAL::Cartesian<Gmpfr>> Point;
            typedef CGAL::Vector_3<CGAL::Cartesian<Gmpfr>> Vector;
            typedef CGAL::Point_3<CGAL::Cartesian<double>> Point_d;
            typedef CGAL::Vector_3<CGAL::Cartesian<double>> Vector_d;


            //! \name Static functions
            //! @{
            //!
            //! \fn static Gmpfr get_bond_angle(Vector b1,Vector b2)
            //! \brief Computes bondle angle using two vectors
            static Gmpfr get_bond_angle(Vector b1,Vector b2);//todo remove
            //! \fn static Gmpfr get_torsion_angle(Vector b1,Vector b2,Vector b3)
            //! \brief Computes torsion around midle vector given three
            static Gmpfr get_torsion_angle(Vector b1,Vector b2,Vector b3);
            //! \fn static void set_coordinates_n(NT r,NT theta,NT psi,CGAL::Point_3<CGAL::Cartesian<NT>> P1,CGAL::Point_3<CGAL::Cartesian<NT>> P2,CGAL::Point_3<CGAL::Cartesian<NT>> P3,CGAL::Point_3<CGAL::Cartesian<NT>>& P5)
            //! \brief Sets the coordinate of a fourth  point given three others and necessary internal coordinates
            //! \tparam number type
            template<class NT>
            static void set_coordinates_n(NT r,NT theta,NT psi,CGAL::Point_3<CGAL::Cartesian<NT>> P1,CGAL::Point_3<CGAL::Cartesian<NT>> P2,CGAL::Point_3<CGAL::Cartesian<NT>> P3,CGAL::Point_3<CGAL::Cartesian<NT>>& P5);
            //! \fn static double get_dihedral_angle(Vector_d u,Vector_d v,Vector_d w)
            //! \brief Computes torsion around midle vector given three
            static double get_dihedral_angle(Vector_d u,Vector_d v,Vector_d w);
            //! \fn static double get_bond_angle(Vector_d u,Vector_d v)
            //! \brief Computes bondle angle using two vectors
            static double get_bond_angle(Vector_d u,Vector_d v);
            //! \fn static Gmpfr get_bond_angle_ordered_vectors(Vector u,Vector v)
            //! \brief Computes bondle angle using two vectors
            static Gmpfr get_bond_angle_ordered_vectors(Vector u,Vector v);
            //! \fn static Gmpfr sign(Gmpfr a, Gmpfr b);
            //! \brief Returns a with sign of b
            static Gmpfr sign(Gmpfr a, Gmpfr b);


        };

        Molecular_coordinates_utilities::Gmpfr
        Molecular_coordinates_utilities::sign(Gmpfr a, Gmpfr b)
        {
         if (b>=0.)
           return a.abs();
         else
           return -a.abs();
        }
        double Molecular_coordinates_utilities::get_dihedral_angle(Vector_d u,Vector_d v,Vector_d w)
        {
            Vector_d uv,vw;
            double squared_cosine;
            uv=CGAL::cross_product(u,v);
            vw=CGAL::cross_product(v,w);
            squared_cosine=CGAL::sign(uv*vw)*std::pow(uv*vw,2)/((uv*uv)*(vw*vw));
            CGAL::Sign sign = CGAL::sign(squared_cosine);
            double double_angle_cosine = 2*CGAL::abs(squared_cosine) - 1;
            double angle = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(double_angle_cosine)/2;
            if(sign == CGAL::NEGATIVE)
                angle = CGAL_PI - angle;
            double dummy= w.x()*(-u.y()*v.z()+v.y()*u.z())+w.y()*(-v.x()*u.z()+u.x()*v.z())+w.z()*(-u.x()*v.y()+v.x()*u.y());
            return -CGAL::sign(dummy)*angle;
        }
        double Molecular_coordinates_utilities::get_bond_angle(Vector_d u,Vector_d v)
        {
            double sscosine,bangle;
            sscosine=u*v;
            sscosine=-CGAL::sign(sscosine)*sscosine*sscosine/((u*u)*(v*v));
            CGAL::Sign sign = CGAL::sign(sscosine);
            double double_angle_cosine = 2*CGAL::abs(sscosine) - 1;
            bangle = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(double_angle_cosine)/2;
            if(sign == CGAL::NEGATIVE)
              bangle = M_PI - bangle;
            return bangle;
        }


        template<class NT>
        void Molecular_coordinates_utilities::set_coordinates_n(NT r,NT theta,NT psi,CGAL::Point_3<CGAL::Cartesian<NT>> P1,CGAL::Point_3<CGAL::Cartesian<NT>> P2,CGAL::Point_3<CGAL::Cartesian<NT>> P3,CGAL::Point_3<CGAL::Cartesian<NT>>& P5)
        {

          NT BClength = CGAL::sqrt((P3-P2).squared_length());
          NT ABlength = CGAL::sqrt((P2-P1).squared_length());

          NT D21 = -r*SBL::GT::Trigonometric_interval_kernel::Get_cosine()(-theta);
          NT D22 = r*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(theta)*SBL::GT::Trigonometric_interval_kernel::Get_cosine()(psi);
          NT D23 = r*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(theta)*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(psi);


          NT AB1 = (P2.x()-P1.x())/ABlength;
          NT AB2 = (P2.y()-P1.y())/ABlength;
          NT AB3 = (P2.z()-P1.z())/ABlength;
          NT BC1 = (P3.x()-P2.x())/BClength;
          NT BC2 = (P3.y()-P2.y())/BClength;
          NT BC3 = (P3.z()-P2.z())/BClength;

          NT N1 = AB2*BC3 - BC2*AB3;
          NT N2 = BC1*AB3 - AB1*BC3;
          NT N3 = AB1*BC2 - BC1*AB2;
          NT DN = CGAL::sqrt(N1*N1 + N2*N2 + N3*N3);
          N1 /= DN; N2 /= DN; N3 /= DN;
          NT M11 = BC1;
          NT M21 = BC2;
          NT M31 = BC3;
          NT M12 = N2*BC3 - BC2*N3;
          NT M22 = BC1*N3 - N1*BC3;
          NT M32 = N1*BC2 - BC1*N2;
          NT M13 = N1;
          NT M23 = N2;
          NT M33 = N3;
          NT D1 = M11*D21 + M12*D22 + M13*D23;
          NT D2 = M21*D21 + M22*D22 + M23*D23;
          NT D3 = M31*D21 + M32*D22 + M33*D23;

          P5 =CGAL::Point_3<CGAL::Cartesian<NT>>(P3.x()+D1,P3.y()+D2,P3.z()+D3);
        }
        Molecular_coordinates_utilities::Gmpfr Molecular_coordinates_utilities::get_bond_angle_ordered_vectors(Vector u,Vector v)
        {
            CGAL::Gmpfr Pi,two,one;
            mpfr_const_pi(Pi.fr(),MPFR_RNDN);
            mpfr_set_str(two.fr(),"2",10,MPFR_RNDN);
            mpfr_set_str(one.fr(),"1",10,MPFR_RNDN);
            CGAL::Gmpfr sscosine,bangle;
            sscosine=u*v;
            sscosine=-CGAL::sign(sscosine)*sscosine*sscosine/((u*u)*(v*v));
            CGAL::Sign sign = CGAL::sign(sscosine);
            CGAL::Gmpfr double_angle_cosine = two*CGAL::abs(sscosine) - one;
            bangle = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(double_angle_cosine)/2;
            if(sign == CGAL::NEGATIVE)
              bangle = Pi - bangle;
            return bangle;
        }

        Molecular_coordinates_utilities::Gmpfr Molecular_coordinates_utilities::get_bond_angle(Vector b1,Vector b2)
        {
            Gmpfr one;
            mpfr_set_str(one.fr(),"1",10,MPFR_RNDN);
            Gmpfr arg;
            arg=b1*b2;
            arg=sign(std::min(arg.abs(),one),arg);
        //todo rename and make function
            Gmpfr angle=SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(arg);
            return angle;
        }
        Molecular_coordinates_utilities::Gmpfr Molecular_coordinates_utilities::get_torsion_angle(Vector b1,Vector b2,Vector b3)
        {
            Gmpfr one,two;
            mpfr_set_str(one.fr(),"1",10,MPFR_RNDN);
            mpfr_set_str(two.fr(),"2",10,MPFR_RNDN);
            Vector u,v,s;
            Gmpfr arg;
            u=CGAL::cross_product(b1,b2);
            v=CGAL::cross_product(b2,b3);
            s=CGAL::cross_product(b3,b1);
            arg=u*v/((u*u)*(v*v)).sqrt(CGAL::Gmpfr::get_default_precision());
            arg=sign(std::min(arg.abs(),one),arg);
            CGAL::Gmpfi test=SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(arg);
            Gmpfr angle=sign((test.inf()+test.sup())/two,s*b2);
            return angle;
        }
  }
}






#endif
