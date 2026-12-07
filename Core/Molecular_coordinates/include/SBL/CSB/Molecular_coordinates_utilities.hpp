#ifndef _MOLECULAR_COORDINATES_UTILITIES_HPP_
#define _MOLECULAR_COORDINATES_UTILITIES_HPP_
#include <algorithm>
#include <cctype>
#include <cmath>
#include <optional>
#include <string>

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
            typedef Point_d Point_3d;
            typedef CGAL::Vector_3<CGAL::Cartesian<double>> Vector_d;
            typedef SBL::GT::Trigonometric_interval_kernel::Get_cosine cos;
            typedef SBL::GT::Trigonometric_interval_kernel::Get_sinus sin;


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
            template<class NT>
            static CGAL::Point_3<CGAL::Cartesian<NT>> embedd_Cbeta(CGAL::Point_3<CGAL::Cartesian<NT>> N,CGAL::Point_3<CGAL::Cartesian<NT>> Ca, CGAL::Point_3<CGAL::Cartesian<NT>> C, NT CaCb_len, NT NCaCb_ang, NT CbCaC_ang, NT NCaC_ang);
            template<class NT>
            static CGAL::Point_3<CGAL::Cartesian<NT>> embedd_Cbeta(CGAL::Point_3<CGAL::Cartesian<NT>> N,CGAL::Point_3<CGAL::Cartesian<NT>> Ca, CGAL::Point_3<CGAL::Cartesian<NT>> C, NT CaCb_len, NT NCaCb_ang, NT CbCaC_ang);
            static bool residue_has_Cbeta(const std::string& residue_name);
            static std::optional<Point_3d> reconstruct_Cbeta(Point_3d N, Point_3d Ca, Point_3d C, double CaCb_len, double NCaCb_ang, double CbCaC_ang);
            static std::optional<Point_3d> reconstruct_carbonyl_O(Point_3d N, Point_3d Ca, Point_3d C, double C_O_len, double Ca_C_O_ang);
            static std::optional<Point_3d> reconstruct_carbonyl_O_from_next_N(Point_3d Ca, Point_3d C, Point_3d next_N, double C_O_len, double Ca_C_O_ang);
            static std::optional<Point_3d> reconstruct_terminal_OXT(Point_3d Ca, Point_3d C, Point_3d O, double C_OXT_len, double Ca_C_OXT_ang);

        private:
            static Vector_d scale_vector(Vector_d v, double factor);
            static double dot_vector(Vector_d first, Vector_d second);
            static Vector_d cross_vector(Vector_d first, Vector_d second);
            static double norm_vector(Vector_d v);
            static bool finite_point(Point_3d point);
            static bool valid_length(double length);
            static bool valid_angle(double angle);
            static bool unit_vector(Vector_d v, Vector_d& result);
            static Vector_d fallback_perpendicular(Vector_d axis);
            static std::optional<Point_3d> reconstruct_planar(Point_3d Ca, Point_3d C, Point_3d selector, double length, double angle);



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
            squared_cosine=double(CGAL::sign(uv*vw))*std::pow(uv*vw,2)/((uv*uv)*(vw*vw));// xfc cast double()
            CGAL::Sign sign = CGAL::sign(squared_cosine);
            double double_angle_cosine = 2*CGAL::abs(squared_cosine) - 1;
            if(double_angle_cosine>1)
                double_angle_cosine=1;
            double angle = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(double_angle_cosine)/2;
            if(sign == CGAL::NEGATIVE)
                angle = CGAL_PI - angle;
            double dummy= w.x()*(-u.y()*v.z()+v.y()*u.z())+w.y()*(-v.x()*u.z()+u.x()*v.z())+w.z()*(-u.x()*v.y()+v.x()*u.y());
            return -double(CGAL::sign(dummy))*angle;// xfc  cast double()
        }
        double Molecular_coordinates_utilities::get_bond_angle(Vector_d u,Vector_d v)
        {
            double sscosine,bangle;
            sscosine=u*v;
            sscosine=-double(CGAL::sign(sscosine))*sscosine*sscosine/((u*u)*(v*v)); //xfc cast double()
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

        Molecular_coordinates_utilities::Vector_d
        Molecular_coordinates_utilities::scale_vector(Vector_d v, double factor)
        {
            return Vector_d(v.x() * factor, v.y() * factor, v.z() * factor);
        }

        double Molecular_coordinates_utilities::dot_vector(Vector_d first, Vector_d second)
        {
            return first.x() * second.x() +
                   first.y() * second.y() +
                   first.z() * second.z();
        }

        Molecular_coordinates_utilities::Vector_d
        Molecular_coordinates_utilities::cross_vector(Vector_d first, Vector_d second)
        {
            return CGAL::cross_product(first, second);
        }

        double Molecular_coordinates_utilities::norm_vector(Vector_d v)
        {
            return std::sqrt(dot_vector(v, v));
        }

        bool Molecular_coordinates_utilities::finite_point(Point_3d point)
        {
            return std::isfinite(point.x()) &&
                   std::isfinite(point.y()) &&
                   std::isfinite(point.z());
        }

        bool Molecular_coordinates_utilities::valid_length(double length)
        {
            return std::isfinite(length) && length > 0.0;
        }

        bool Molecular_coordinates_utilities::valid_angle(double angle)
        {
            const double pi = std::acos(-1.0);
            return std::isfinite(angle) && angle > 0.0 && angle < pi;
        }

        bool Molecular_coordinates_utilities::unit_vector(Vector_d v, Vector_d& result)
        {
            const double length = norm_vector(v);
            if(!std::isfinite(length) || length <= 1e-12)
                return false;
            result = scale_vector(v, 1.0 / length);
            return true;
        }

        Molecular_coordinates_utilities::Vector_d
        Molecular_coordinates_utilities::fallback_perpendicular(Vector_d axis)
        {
            Vector_d unit_axis;
            if(!unit_vector(axis, unit_axis))
                unit_axis = Vector_d(1.0, 0.0, 0.0);

            const Vector_d reference =
                std::fabs(unit_axis.x()) < 0.8 ? Vector_d(1.0, 0.0, 0.0) : Vector_d(0.0, 1.0, 0.0);
            Vector_d perpendicular;
            if(unit_vector(cross_vector(unit_axis, reference), perpendicular))
                return perpendicular;
            return Vector_d(0.0, 0.0, 1.0);
        }

        std::optional<Molecular_coordinates_utilities::Point_3d>
        Molecular_coordinates_utilities::reconstruct_planar(Point_3d Ca,
                                                             Point_3d C,
                                                             Point_3d selector,
                                                             double length,
                                                             double angle)
        {
            if(!finite_point(Ca) || !finite_point(C) || !finite_point(selector) ||
               !valid_length(length) || !valid_angle(angle))
                return std::nullopt;

            Vector_d ca_dir;
            if(!unit_vector(Ca - C, ca_dir))
                ca_dir = Vector_d(1.0, 0.0, 0.0);

            Vector_d selector_dir;
            if(!unit_vector(selector - C, selector_dir))
                selector_dir = fallback_perpendicular(ca_dir);

            const Vector_d selector_plane =
                selector_dir - scale_vector(ca_dir, dot_vector(selector_dir, ca_dir));
            Vector_d toward_selector;
            if(!unit_vector(selector_plane, toward_selector))
                toward_selector = fallback_perpendicular(ca_dir);

            Vector_d target_dir = scale_vector(ca_dir, std::cos(angle)) -
                                  scale_vector(toward_selector, std::sin(angle));
            if(!unit_vector(target_dir, target_dir))
                return std::nullopt;

            const Point_3d result = C + scale_vector(target_dir, length);
            if(!finite_point(result))
                return std::nullopt;
            return result;
        }

        bool Molecular_coordinates_utilities::residue_has_Cbeta(const std::string& residue_name)
        {
            std::string name = residue_name;
            std::transform(name.begin(), name.end(), name.begin(),
                           [](unsigned char c){ return static_cast<char>(std::toupper(c)); });
            return name != "GLY";
        }

        std::optional<Molecular_coordinates_utilities::Point_3d>
        Molecular_coordinates_utilities::reconstruct_Cbeta(Point_3d N,
                                                            Point_3d Ca,
                                                            Point_3d C,
                                                            double CaCb_len,
                                                            double NCaCb_ang,
                                                            double CbCaC_ang)
        {
            if(!finite_point(N) || !finite_point(Ca) || !finite_point(C) ||
               !valid_length(CaCb_len) ||
               !valid_angle(NCaCb_ang) || !valid_angle(CbCaC_ang))
                return std::nullopt;

            Vector_d n_dir;
            Vector_d c_dir;
            if(!unit_vector(N - Ca, n_dir) || !unit_vector(C - Ca, c_dir))
            {
                Vector_d fallback_axis;
                double fallback_angle = NCaCb_ang;
                if(!unit_vector(N - Ca, fallback_axis))
                {
                    fallback_angle = CbCaC_ang;
                    if(!unit_vector(C - Ca, fallback_axis))
                    {
                        const Point_3d fallback =
                            Ca + Vector_d(0.0, 0.0, CaCb_len);
                        if(!finite_point(fallback))
                            return std::nullopt;
                        return fallback;
                    }
                }
                const Vector_d perpendicular = fallback_perpendicular(fallback_axis);
                Vector_d fallback_direction =
                    scale_vector(fallback_axis, std::cos(fallback_angle)) +
                    scale_vector(perpendicular, std::sin(fallback_angle));
                if(!unit_vector(fallback_direction, fallback_direction))
                    return std::nullopt;
                const Point_3d fallback =
                    Ca + scale_vector(fallback_direction, CaCb_len);
                if(!finite_point(fallback))
                    return std::nullopt;
                return fallback;
            }

            const double axes_cosine =
                std::max(-1.0, std::min(1.0, dot_vector(n_dir, c_dir)));
            const Vector_d cross_axes = cross_vector(n_dir, c_dir);
            const double axes_sine = norm_vector(cross_axes);
            if(!std::isfinite(axes_sine))
                return std::nullopt;
            if(axes_sine <= 1e-12)
            {
                const Vector_d perpendicular = fallback_perpendicular(n_dir);
                Vector_d fallback_direction =
                    scale_vector(n_dir, std::cos(NCaCb_ang)) +
                    scale_vector(perpendicular, std::sin(NCaCb_ang));
                if(!unit_vector(fallback_direction, fallback_direction))
                    return std::nullopt;
                const Point_3d fallback =
                    Ca + scale_vector(fallback_direction, CaCb_len);
                if(!finite_point(fallback))
                    return std::nullopt;
                return fallback;
            }
            const Vector_d normal = scale_vector(cross_axes, 1.0 / axes_sine);
            const Vector_d in_plane_perpendicular =
                cross_vector(normal, n_dir);

            const double n_cosine = std::cos(NCaCb_ang);
            const double c_cosine = std::cos(CbCaC_ang);
            const double perpendicular_factor =
                (c_cosine - axes_cosine * n_cosine) / axes_sine;
            const Vector_d planar =
                scale_vector(n_dir, n_cosine) +
                scale_vector(in_plane_perpendicular, perpendicular_factor);
            double normal_squared = 1.0 - dot_vector(planar, planar);
            if(!std::isfinite(normal_squared) || normal_squared < -1e-12)
                return std::nullopt;
            normal_squared = std::max(0.0, normal_squared);
            if(normal_squared <= 1e-12)
                return std::nullopt;

            Vector_d cb_dir = planar + scale_vector(normal, std::sqrt(normal_squared));
            if(!unit_vector(cb_dir, cb_dir))
                return std::nullopt;

            const Point_3d result = Ca + scale_vector(cb_dir, CaCb_len);
            if(!finite_point(result))
                return std::nullopt;
            return result;
        }

        std::optional<Molecular_coordinates_utilities::Point_3d>
        Molecular_coordinates_utilities::reconstruct_carbonyl_O(Point_3d N,
                                                                 Point_3d Ca,
                                                                 Point_3d C,
                                                                 double C_O_len,
                                                                 double Ca_C_O_ang)
        {
            return reconstruct_planar(Ca, C, N, C_O_len, Ca_C_O_ang);
        }

        std::optional<Molecular_coordinates_utilities::Point_3d>
        Molecular_coordinates_utilities::reconstruct_carbonyl_O_from_next_N(Point_3d Ca,
                                                                            Point_3d C,
                                                                            Point_3d next_N,
                                                                            double C_O_len,
                                                                            double Ca_C_O_ang)
        {
            return reconstruct_planar(Ca, C, next_N, C_O_len, Ca_C_O_ang);
        }

        std::optional<Molecular_coordinates_utilities::Point_3d>
        Molecular_coordinates_utilities::reconstruct_terminal_OXT(Point_3d Ca,
                                                                   Point_3d C,
                                                                   Point_3d O,
                                                                   double C_OXT_len,
                                                                   double Ca_C_OXT_ang)
        {
            return reconstruct_planar(Ca, C, O, C_OXT_len, Ca_C_OXT_ang);
        }
        template<class NT>
        CGAL::Point_3<CGAL::Cartesian<NT>> Molecular_coordinates_utilities::embedd_Cbeta(CGAL::Point_3<CGAL::Cartesian<NT> > N, CGAL::Point_3<CGAL::Cartesian<NT> > Ca, CGAL::Point_3<CGAL::Cartesian<NT> > C, NT CaCb_len, NT NCaCb_ang, NT CbCaC_ang, NT NCaC_ang)
        {
            //define constants
            NT x,y,z,t,costhetaN,costhetaC,costhetap,sinthetap,sintheta,t2,CaN_len,CaC_len;
            costhetaN=cos()(NCaCb_ang);
            costhetaC=cos()(CbCaC_ang);
            costhetap=cos()(NCaC_ang/2);
            sinthetap=sin()(NCaC_ang/2);
            sintheta=sin()(NCaC_ang);
            CaN_len=CGAL::sqrt((Ca-N).squared_length());
            CaC_len=CGAL::sqrt((Ca-C).squared_length());

            //solve degree 2 polynomial to place Cbeta in tmp refference frame
            t2=4*costhetap*costhetap*costhetaN*costhetaC
                    -4*sinthetap*sinthetap*sinthetap*sinthetap
                    -4*costhetap*costhetap
                    -costhetaN*costhetaN
                    -2*costhetaN*costhetaC
                    -costhetaC*costhetaC
                    +4;
            t=CGAL::sqrt(t2);
            y=-CaCb_len*(costhetaN-costhetaC)/(2*sinthetap);
            z=-CaCb_len*(costhetaN+costhetaC)/(2*costhetap);
            x=-CaCb_len*t/sintheta;

            // Create temporary refference frame and place Cbeta
            CGAL::Point_3<CGAL::Cartesian<NT>> Ntmp(0, -CaN_len*sinthetap,-CaN_len*costhetap);
            CGAL::Point_3<CGAL::Cartesian<NT>> Ctmp(0, CaC_len*sinthetap,-CaC_len*costhetap);
            CGAL::Point_3<CGAL::Cartesian<NT>> Catmp(0,0,0);
            CGAL::Point_3<CGAL::Cartesian<NT>> Cb(x,y,z);
            if(CGAL::orientation(Ntmp,Ctmp,Catmp,Cb)==CGAL::NEGATIVE){
                x=CaCb_len*t/sintheta;
                Cb=CGAL::Point_3<CGAL::Cartesian<NT>>(x,y,z);
            }
            // Put Cbeta in final refference frame
            set_coordinates_n(CaCb_len,CbCaC_ang,get_dihedral_angle(Ctmp-Ntmp,Catmp-Ctmp,Cb-Catmp),N,C,Ca,Cb);
            return Cb;
        }
        template<class NT>
        CGAL::Point_3<CGAL::Cartesian<NT>> Molecular_coordinates_utilities::embedd_Cbeta(CGAL::Point_3<CGAL::Cartesian<NT> > N, CGAL::Point_3<CGAL::Cartesian<NT> > Ca, CGAL::Point_3<CGAL::Cartesian<NT> > C, NT CaCb_len, NT NCaCb_ang, NT CbCaC_ang)
        {
            const CGAL::Vector_3<CGAL::Cartesian<NT>> NCa = N-Ca;
            const CGAL::Vector_3<CGAL::Cartesian<NT>> CCa = C-Ca;
            NT cosine = (NCa*CCa)/(CGAL::sqrt(NCa.squared_length())*CGAL::sqrt(CCa.squared_length()));
            cosine = std::max(NT(-1),std::min(NT(1),cosine));
            const NT NCaC_ang = std::acos(cosine);
            return embedd_Cbeta(N,Ca,C,CaCb_len,NCaCb_ang,CbCaC_ang,NCaC_ang);
        }
  }
}






#endif
