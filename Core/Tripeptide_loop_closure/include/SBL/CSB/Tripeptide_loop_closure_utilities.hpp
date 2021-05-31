#ifndef _TRIPEPTIDE_LOOP_CLOSURE_UTILITIES_HPP_
#define _TRIPEPTIDE_LOOP_CLOSURE_UTILITIES_HPP_
#include <CGAL/Point_3.h>
#include <CGAL/Vector_3.h>
#define CGAL_USE_MPFI
#include <CGAL/Gmpfi.h>
#include <SBL/GT/Trigonometric_interval_kernel.hpp>
#include <CGAL/Cartesian.h>
#include <Eigen/Geometry>

/** \file Tripeptide_loop_closure_utilities.hpp
    \brief Low level classes and static methods used in the Tripeptide loop closure.
    \author Timothée O'Donnell
    \details
        <b>Namespace</b>: CSB

        <b>Dependency level</b>: 0\n

        <b>Dependency list</b> :None\n
        <b>External Dependency list</b> :
        \li CGAL
*/


// Classes
//i===============================================================================


namespace SBL
{

  namespace CSB
  {

/**
\sbl_add_package_main_class{Tripeptide_loop_closure, T_Tripeptide_anchors,Anchor atoms around the moving atoms for the tripeptide loop closure.,
    \details Anchor atoms around the moving atoms for the tripeptide loop closure.
    \tparam Number type
}
*/
  template <class NT>
  class T_Tripeptide_anchors{
    public:
      typedef CGAL::Point_3<CGAL::Cartesian<NT>> Point;
    protected:
        Point N1;
        Point CA1;
        Point CA3;
        Point C3;
  public:
        //! @}
        //! \name Accessors
        //! @{
        void set_N1(Point n1){N1=n1;}
        void set_CA1(Point ca1){CA1=ca1;}
        void set_CA3(Point ca3){CA3=ca3;}
        void set_C3(Point c3){C3=c3;}
        const Point& get_N1_const()const{return N1;}
        const Point& get_CA1_const()const{return CA1;}
        const Point& get_CA3_const()const{return CA3;}
        const Point& get_C3_const()const{return C3;}
        //! @}

  };

/**
\sbl_add_package_main_class{Tripeptide_loop_closure, T_Tripeptide_constraints, Constraints used to solve the tripeptide loop closure.,
    \details  Constraints used to solve the tripeptide loop closure.
    \tparam Number type
}
*/
  template <class NT>
  class T_Tripeptide_constraints{

    protected:
        T_Tripeptide_anchors<NT> anchors;
        NT b_len[6];
        NT b_ang[7];
        NT t_ang[2];
     public:
        //! @}
        //! \name Accessors
        //! @{
        NT* get_b_len(){return b_len;}
        NT* get_b_ang(){return b_ang;}
        NT* get_t_ang(){return t_ang;}
        T_Tripeptide_anchors<NT>& get_anchors(){return anchors;}
        const NT* get_b_len_const()const{return b_len;}
        const NT* get_b_ang_const()const{return b_ang;}
        const NT* get_t_ang_const()const{return t_ang;}
        const T_Tripeptide_anchors<NT>& get_anchors_const()const{return anchors;}
        //! @}


  };

/**
\sbl_add_package_main_class{Tripeptide_loop_closure, Contants_for_embedding, Values obtained when converting constraints to polynomial coefficients and used once more to convert roots to cartesian embeddings of solution in tripeptide loop closure.,
    \details  Values obtained when converting constraints to polynomial coefficients and used once more to convert roots to cartesian embeddings of solution in tripeptide loop closure.
    \tparam Number type
}
*/
        //Contants computed in step1,  reused in step 3 to produce the embedding
        template <class NT>
        class  Contants_for_embedding{
            typedef CGAL::Point_3<CGAL::Cartesian<CGAL::Gmpfr>> Point;
            typedef CGAL::Vector_3<CGAL::Cartesian<CGAL::Gmpfr>> Vector;
          public:
            //length and vectors
                Vector unit_ca1ca3,ca1n1;
                NT len_na[3], len_ac[3], len_aa[3];
                //matrix constants
                NT C0[3][3], C1[3][3], C2[3][3];
                NT Q[5][17], R[3][17];
                NT p[4], Us[3][3];
                // angles
                NT delta[4], xi[3], eta[3], alpha[3], theta[3];
                NT cos_alpha[3], sin_alpha[3], cos_theta[3];
                NT cos_delta[4], sin_delta[4];
                NT cos_xi[3], cos_eta[3], sin_xi[3], sin_eta[3];

        };


        /**
        \sbl_add_package_main_class{Tripeptide_loop_closure, Tripeptide_loop_closure_utilities, Low level angle computation and matrix manipulation methods used in tripeptide loop closure.,
            \details   Low level angle computation and matrix manipulation methods used in tripeptide loop closure.
        }
        */
        // Functions
        //i===============================================================================

        class Tripeptide_loop_closure_utilities{
         public:
            typedef CGAL::Gmpfr Gmpfr;
            typedef CGAL::Point_3<CGAL::Cartesian<Gmpfr>> Point;
            typedef CGAL::Vector_3<CGAL::Cartesian<Gmpfr>> Vector;
            typedef CGAL::Point_3<CGAL::Cartesian<double>> Point_d;
            typedef CGAL::Vector_3<CGAL::Cartesian<double>> Vector_d;

            //! @}
            //! \name static methods
            //! @{

          public://matrix related methods
            //! \fn static void quaternion(Vector axis, Gmpfr quarter_ang, Gmpfr (&p)[4])
            //! \brief
            //! \param
            static void quaternion(Vector axis, Gmpfr quarter_ang, Gmpfr (&p)[4]);
            //! \fn static void quaternion(Vector_d axis, double quarter_ang, double (&p)[4])
            //! \brief
            //! \param
            static void quaternion(Vector_d axis, double quarter_ang, double (&p)[4]);
            //! \fn static void rotation_matrix(Gmpfr q[4], Gmpfr (&U)[3][3])
            //! \brief
            //! \param
            static void rotation_matrix(Gmpfr q[4], Gmpfr (&U)[3][3]);
            //! \fn static void rotation_matrix(double q[4], double (&U)[3][3])
            //! \brief
            //! \param
            static void rotation_matrix(double q[4], double (&U)[3][3]);
            //! \fn static void matmul(NT ma[3][3], CGAL::Vector_3<CGAL::Cartesian<NT>> mb, CGAL::Vector_3<CGAL::Cartesian<NT>> &mc)
            //! \brief
            //! \tparam NT number type
            //! \param
            template<class NT>
            static void matmul(NT ma[3][3], CGAL::Vector_3<CGAL::Cartesian<NT>> mb, CGAL::Vector_3<CGAL::Cartesian<NT>> &mc);

            //! \fn static void poly_mul1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3)
            //! \brief
            //! \tparam NT number type
            //! \param
            template<class NT>
            static void poly_mul1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3);
            //! \fn static void poly_sub1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3)
            //! \brief
            //! \tparam NT number type
            //! \param
            template<class NT>
            static void poly_sub1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3);
            //! \fn static void poly_mul_sub1(NT u1[17], NT u2[17], NT u3[17], NT u4[17], int p1, int p2, int p3, int p4, NT (&u5)[17], int &p5)
            //! \brief
            //! \tparam NT number type
            //! \param
            template<class NT>
            static void poly_mul_sub1(NT u1[17], NT u2[17], NT u3[17], NT u4[17], int p1, int p2, int p3, int p4, NT (&u5)[17], int &p5);
            //! \fn static void poly_mul_sub2(NT u1[5][5], NT u2[5][5], NT u3[5][5], NT u4[5][5], int p1[2], int p2[2], int p3[2], int p4[2], NT (&u5)[5][5], int (&p5)[2])
            //! \brief
            //! \tparam NT number type
            //! \param
            template<class NT>
            static void poly_mul_sub2(NT u1[5][5], NT u2[5][5], NT u3[5][5], NT u4[5][5], int p1[2], int p2[2], int p3[2], int p4[2], NT (&u5)[5][5], int (&p5)[2]);
            //! \fn static void poly_mul2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2])
            //! \brief
            //! \tparam NT number type
            //! \param
            template<class NT>
            static void poly_mul2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2]);
            //! \fn static void poly_sub2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2])
            //! \brief
            //! \tparam NT number type
            //! \param
            template<class NT>
            static void poly_sub2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2]);
            //! \fn static NT calc_t1(NT t0, NT t2,NT C0[3][3],NT C1[3][3],NT C2[3][3])
            //! \brief
            //! \tparam NT number type
            //! \param
            template<class NT>
            static NT calc_t1(NT t0, NT t2,NT C0[3][3],NT C1[3][3],NT C2[3][3]);
            //! \fn static NT calc_t2(NT t0,NT Q[5][17],NT R[3][17])
            //! \brief
            //! \tparam NT number type
            //! \param
            template<class NT>
            static NT calc_t2(NT t0,NT Q[5][17],NT R[3][17]);
            //! \fn static Gmpfr sign(Gmpfr a, Gmpfr b)
            //! \brief
            //! \param
            static Gmpfr sign(Gmpfr a, Gmpfr b);
            //! \fn static double sign(double a, double b)
            //! \brief
            //! \param
            static double sign(double a, double b);

          //angle computation from vectors
            static Gmpfr get_bond_angle(Vector b1,Vector b2);//todo remove
            //! \fn static Gmpfr get_torsion_angle(Vector b1,Vector b2,Vector b3)
            //! \brief
            //! \param
            static Gmpfr get_torsion_angle(Vector b1,Vector b2,Vector b3);


            //double utilities
            //! \fn static void set_coordinates_n(NT r,NT theta,NT psi,CGAL::Point_3<CGAL::Cartesian<NT>> P1,CGAL::Point_3<CGAL::Cartesian<NT>> P2,CGAL::Point_3<CGAL::Cartesian<NT>> P3,Point_d& P5)
            //! \brief
            //! \tparam  NT Number type
            //! \param
            template<class NT>
            static void set_coordinates_n(NT r,NT theta,NT psi,CGAL::Point_3<CGAL::Cartesian<NT>> P1,CGAL::Point_3<CGAL::Cartesian<NT>> P2,CGAL::Point_3<CGAL::Cartesian<NT>> P3,CGAL::Point_3<CGAL::Cartesian<NT>>& P5);
            //! \fn static double get_dihedral_angle(Vector_d u,Vector_d v,Vector_d w)
            //! \brief
            //! \param
            static double get_dihedral_angle(Vector_d u,Vector_d v,Vector_d w);
            //! \fn static double get_bond_angle(Vector_d u,Vector_d v)
            //! \brief
            //! \param
            static double get_bond_angle(Vector_d u,Vector_d v);
            //! \fn static Gmpfr get_bond_angle_ordered_vectors(Vector u,Vector v)
            //! \brief
            //! \param
            static Gmpfr get_bond_angle_ordered_vectors(Vector u,Vector v);
            //! @}


        };
        double Tripeptide_loop_closure_utilities::get_dihedral_angle(Vector_d u,Vector_d v,Vector_d w)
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
        double Tripeptide_loop_closure_utilities::get_bond_angle(Vector_d u,Vector_d v)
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
        Tripeptide_loop_closure_utilities::Gmpfr Tripeptide_loop_closure_utilities::get_bond_angle_ordered_vectors(Vector u,Vector v)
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




        template<class NT>
        void Tripeptide_loop_closure_utilities::set_coordinates_n(NT r,NT theta,NT psi,CGAL::Point_3<CGAL::Cartesian<NT>> P1,CGAL::Point_3<CGAL::Cartesian<NT>> P2,CGAL::Point_3<CGAL::Cartesian<NT>> P3,CGAL::Point_3<CGAL::Cartesian<NT>>& P5)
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
        template<class NT>
        NT Tripeptide_loop_closure_utilities::calc_t1(NT t0, NT t2,NT C0[3][3],NT C1[3][3],NT C2[3][3])
         {
          NT tmp_value;
          NT U11, U12, U13, U31, U32, U33;
          NT t0_2, t2_2;

          t0_2 = t0*t0;
          t2_2 = t2*t2;

          U11 = C0[0][0] + C0[0][1]*t0 + C0[0][2]*t0_2;
          U12 = C1[0][0] + C1[0][1]*t0 + C1[0][2]*t0_2;
          U13 = C2[0][0] + C2[0][1]*t0 + C2[0][2]*t0_2;
          U31 = C0[1][0] + C0[1][1]*t2 + C0[1][2]*t2_2;
          U32 = C1[1][0] + C1[1][1]*t2 + C1[1][2]*t2_2;
          U33 = C2[1][0] + C2[1][1]*t2 + C2[1][2]*t2_2;
          tmp_value = (U31*U13-U11*U33)/(U12*U33-U13*U32);

          return tmp_value;
         }
        template <class NT>
        NT Tripeptide_loop_closure_utilities::calc_t2(NT t0,NT Q[5][17],NT R[3][17])
         {
          NT tmp_value;
          NT B0, B1, B2, A0, A1, A2, A3, A4, B2_2, B2_3;
          NT K0, K1, K2, K3, t0_2, t0_3, t0_4;

          t0_2 = t0*t0;
          t0_3 = t0_2*t0;
          t0_4 = t0_3*t0;

          A0 = Q[0][0] + Q[0][1]*t0 + Q[0][2]*t0_2 + Q[0][3]*t0_3 + Q[0][4]*t0_4;
          A1 = Q[1][0] + Q[1][1]*t0 + Q[1][2]*t0_2 + Q[1][3]*t0_3 + Q[1][4]*t0_4;
          A2 = Q[2][0] + Q[2][1]*t0 + Q[2][2]*t0_2 + Q[2][3]*t0_3 + Q[2][4]*t0_4;
          A3 = Q[3][0] + Q[3][1]*t0 + Q[3][2]*t0_2 + Q[3][3]*t0_3 + Q[3][4]*t0_4;
          A4 = Q[4][0] + Q[4][1]*t0 + Q[4][2]*t0_2 + Q[4][3]*t0_3 + Q[4][4]*t0_4;

          B0 = R[0][0] + R[0][1]*t0 + R[0][2]*t0_2;
          B1 = R[1][0] + R[1][1]*t0 + R[1][2]*t0_2;
          B2 = R[2][0] + R[2][1]*t0 + R[2][2]*t0_2;

          B2_2 = B2*B2;
          B2_3 = B2_2*B2;

          K0 = A2*B2 - A4*B0;
          K1 = A3*B2 - A4*B1;
          K2 = A1*B2_2 - K1*B0;
          K3 = K0*B2 - K1*B1;
          tmp_value = (K3*B0 - A0*B2_3)/(K2*B2 - K3*B1);

          return tmp_value;
         }
        template <class NT>
        void Tripeptide_loop_closure_utilities::poly_mul_sub2(NT u1[5][5], NT u2[5][5], NT u3[5][5], NT u4[5][5], int p1[2], int p2[2], int p3[2], int p4[2], NT (&u5)[5][5], int (&p5)[2])
         {
          NT d1[5][5], d2[5][5];
          int pd1[2], pd2[2];
          poly_mul2(u1, u2, p1, p2, d1, pd1);
          poly_mul2(u3, u4, p3, p4, d2, pd2);
          poly_sub2(d1, d2, pd1, pd2, u5, p5);
         }
        template <class NT>
        void Tripeptide_loop_closure_utilities::poly_mul2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2])
         {
          int i1, j1, i2, j2, i3, j3, p11, p12, p21, p22;
          int i, j;
          NT u1ij;

          for(i=0;i<2;i++)
            p3[i] = p1[i] + p2[i];
          for(i=0;i<5;i++)
            for(j=0;j<5;j++)
              u3[i][j] = 0.0e0;

          p11 = p1[0];
          p12 = p1[1];
          p21 = p2[0];
          p22 = p2[1];

          for(i1=0;i1<=p12;i1++)
           {
             for(j1=0;j1<=p11;j1++)
              {
                u1ij = u1[i1][j1];
                for(i2=0;i2<=p22;i2++)
                 {
                   i3 = i1 + i2;
                   for (j2=0;j2<=p21;j2++)
                    {
                      j3 = j1 + j2;
                      u3[i3][j3] = u3[i3][j3] + u1ij*u2[i2][j2];
                    }
                 }
              }
           }

         }
        template <class NT>
        void Tripeptide_loop_closure_utilities::poly_sub2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2])
         {
          int i, j, p11, p12, p21, p22;
          int i1_ok, i2_ok;

          p11 = p1[0];
          p12 = p1[1];
          p21 = p2[0];
          p22 = p2[1];
          p3[0] = std::max(p11,p21);
          p3[1] = std::max(p12,p22);

          for(i=0;i<=p3[1];i++)
           {
            i1_ok = (i > p12);
            i2_ok = (i > p22);
            for(j=0;j<=p3[0];j++)
             {
              if (i2_ok || (j > p21))
                u3[i][j] = u1[i][j];
              else if (i1_ok || (j > p11))
                u3[i][j] = -u2[i][j];
              else
                u3[i][j] = u1[i][j] - u2[i][j];
             }
           }

         }
        template <class NT>
        void Tripeptide_loop_closure_utilities::poly_mul_sub1(NT u1[17], NT u2[17], NT u3[17], NT u4[17], int p1, int p2, int p3, int p4, NT (&u5)[17], int &p5)
         {
          NT d1[17], d2[17];
          int pd1, pd2;

          poly_mul1(u1, u2, p1, p2, d1, pd1);
          poly_mul1(u3, u4, p3, p4, d2, pd2);
          poly_sub1(d1, d2, pd1, pd2, u5, p5);

         }
        template <class NT>
        void Tripeptide_loop_closure_utilities::poly_sub1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3)
         {
          int i;

          p3 = std::max(p1, p2);

          for(i=0;i<=p3;i++)
           {
            if (i > p2)
              u3[i] = u1[i];
            else if (i > p1)
              u3[i] = -u2[i];
            else
              u3[i] = u1[i] - u2[i];
           }

         }
        template <class NT>
        void Tripeptide_loop_closure_utilities::poly_mul1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3)
         {
          int i, i1, i2, i3;
          NT u1i;

          p3 = p1 + p2;
          for(i=0;i<17;i++)
            u3[i] = 0.;

          for(i1=0;i1<=p1;i1++)
           {
            u1i = u1[i1];
            for(i2=0;i2<=p2;i2++)
             {
                i3 = i1 + i2;
                u3[i3] = u3[i3] + u1i*u2[i2];
             }
           }

         }
        void Tripeptide_loop_closure_utilities::rotation_matrix(double q[4], double (&U)[3][3])
         {
          double q0,q1,q2,q3,b0,b1,b2,b3,q00,q01,q02,q03,q11,q12,q13,q22,q23,q33;
          double one=1,two=2;

          q0 = q[0];
          q1 = q[1];
          q2 = q[2];
          q3 = q[3];
          b0 = two*q0;
          b1 = two*q1;
          q00 = b0*q0-one;
          q02 = b0*q2;
          q03 = b0*q3;
          q11 = b1*q1;
          q12 = b1*q2;
          q13 = b1*q3;
          b2 = two*q2;
          b3 = two*q3;
          q01 = b0*q1;
          q22 = b2*q2;
          q23 = b2*q3;
          q33 = b3*q3;
          U[0][0] = q00+q11;
          U[0][1] = q12-q03;
          U[0][2] = q13+q02;
          U[1][0] = q12+q03;
          U[1][1] = q00+q22;
          U[1][2] = q23-q01;
          U[2][0] = q13-q02;
          U[2][1] = q23+q01;
          U[2][2] = q00+q33;
         }
        void Tripeptide_loop_closure_utilities::rotation_matrix(Gmpfr q[4], Gmpfr (&U)[3][3])
         {
          Gmpfr q0,q1,q2,q3,b0,b1,b2,b3,q00,q01,q02,q03,q11,q12,q13,q22,q23,q33;
          Gmpfr one=1,two=2;
          mpfr_set_str(one.fr(),"1",10,MPFR_RNDN);
          mpfr_set_str(two.fr(),"2",10,MPFR_RNDN);

          q0 = q[0];
          q1 = q[1];
          q2 = q[2];
          q3 = q[3];
          b0 = two*q0;
          b1 = two*q1;
          q00 = b0*q0-one;
          q02 = b0*q2;
          q03 = b0*q3;
          q11 = b1*q1;
          q12 = b1*q2;
          q13 = b1*q3;
          b2 = two*q2;
          b3 = two*q3;
          q01 = b0*q1;
          q22 = b2*q2;
          q23 = b2*q3;
          q33 = b3*q3;
          U[0][0] = q00+q11;
          U[0][1] = q12-q03;
          U[0][2] = q13+q02;
          U[1][0] = q12+q03;
          U[1][1] = q00+q22;
          U[1][2] = q23-q01;
          U[2][0] = q13-q02;
          U[2][1] = q23+q01;
          U[2][2] = q00+q33;
         }
        void Tripeptide_loop_closure_utilities::quaternion(Vector axis, Gmpfr quarter_ang, Gmpfr (&p)[4])
         {
          Gmpfr tan_w, tan_sqr, tan1, cosine, sine;
          Gmpfr one,two;
          mpfr_set_str(one.fr(),"1",10,MPFR_RNDN);
          mpfr_set_str(two.fr(),"2",10,MPFR_RNDN);

          tan_w = SBL::GT::Trigonometric_interval_kernel::Get_tangent()(quarter_ang);
          tan_sqr = tan_w * tan_w;
          tan1 = one + tan_sqr;
          cosine = (one- tan_sqr)/tan1;
          sine = two*tan_w/tan1;
          p[0] = cosine;
          p[1] = axis.x() * sine;
          p[2] = axis.y() * sine;
          p[3] = axis.z() * sine;
         }
        void Tripeptide_loop_closure_utilities::quaternion(Vector_d axis, double quarter_ang, double (&p)[4])
         {
          double tan_w, tan_sqr, tan1, cosine, sine;

          tan_w = SBL::GT::Trigonometric_interval_kernel::Get_tangent()(quarter_ang);
          tan_sqr = tan_w * tan_w;
          tan1 = 1 + tan_sqr;
          cosine = (1- tan_sqr)/tan1;
          sine = 2*tan_w/tan1;
          p[0] = cosine;
          p[1] = axis.x() * sine;
          p[2] = axis.y() * sine;
          p[3] = axis.z() * sine;
         }

        template <class NT>
        void Tripeptide_loop_closure_utilities::matmul(NT ma[3][3], CGAL::Vector_3<CGAL::Cartesian<NT>> mb, CGAL::Vector_3<CGAL::Cartesian<NT>> &mc)
         {
          int j;
            NT x=0.,y=0.,z=0.;
            for(j=0;j<3;j++)
              x = x+ma[0][j]*mb[j];
            for(j=0;j<3;j++)
              y = y+ma[1][j]*mb[j];
            for(j=0;j<3;j++)
              z = z+ma[2][j]*mb[j];
            mc=Vector(x,y,z);
         }
        Tripeptide_loop_closure_utilities::Gmpfr Tripeptide_loop_closure_utilities::sign(Gmpfr a, Gmpfr b)
         {
          if (b>=0.)
            return a.abs();
          else
            return -a.abs();
         }

        double Tripeptide_loop_closure_utilities::sign(double a, double b)
         {
          if (b>=0.)
            return std::abs(a);
          else
            return -std::abs(a);
         }

        Tripeptide_loop_closure_utilities::Gmpfr Tripeptide_loop_closure_utilities::get_bond_angle(Vector b1,Vector b2)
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
        Tripeptide_loop_closure_utilities::Gmpfr Tripeptide_loop_closure_utilities::get_torsion_angle(Vector b1,Vector b2,Vector b3)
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
        template <class Point_container_iterator,class Matrixtype,class NT>
        class Rigid_motions;
        template <class Point_container_iterator,class Matrixtype,class NT>
        class Rigid_motions{

            void Rigid_motions<Point_container_iterator,Matrixtype,NT>::Axis_rotation(Point_container_iterator& Points_to_rotate_begin,Point_container_iterator& Points_to_rotate_end,
                                                                                   Matrixtype Axis_of_rotation,NT angle,
                                                                                   Point_container_iterator& Rotated_points_begin,Point_container_iterator& Rotated_points_end);

            void Euler_angles_rotation(Point_container_iterator& Points_to_rotate_begin,Point_container_iterator& Points_to_rotate_end,
                                      Matrixtype Center_of_rotation, NT angle_x, NT angle_y, NT angle_z, Matrixtype x,Matrixtype y,Matrixtype z,
                                      Point_container_iterator& Rotated_points_begin,Point_container_iterator& Rotated_points_end);
            Eigen::Quaternion<NT> get_quaternion(NT angle,Matrixtype axis);
        };
        template <class Point_container_iterator,class Matrixtype,class NT>
        Eigen::Quaternion<NT> Rigid_motions<Point_container_iterator,Matrixtype,NT>::get_quaternion(NT angle,Matrixtype axis)
        {
            return Eigen::AngleAxis<NT>(angle, axis);
        }

        template <class Point_container_iterator,class Matrixtype,class NT>
        void Rigid_motions<Point_container_iterator,Matrixtype,NT>::Axis_rotation(Point_container_iterator& Points_to_rotate_begin,Point_container_iterator& Points_to_rotate_end,
                                                                               Matrixtype Axis_of_rotation,NT angle,
                                                                               Point_container_iterator& Rotated_points_begin,Point_container_iterator& Rotated_points_end)
        {
            Matrixtype R = get_quaternion(angle,Axis_of_rotation).normalized().toRotationMatrix();
            for(Points_to_rotate_begin;Points_to_rotate_begin!=Points_to_rotate_end;Rotated_points_begin++,Points_to_rotate_begin++)
            {
                *Rotated_points_begin=R*Points_to_rotate_begin;
            }
        }


        template <class Point_container_iterator,class Matrixtype,class NT>
        void Rigid_motions<Point_container_iterator,Matrixtype,NT>::Axis_rotation(Point_container_iterator& Points_to_rotate_begin,Point_container_iterator& Points_to_rotate_end,
                                                                               Matrixtype Center_of_rotation, Matrixtype Axis_of_rotation,NT angle,
                                                                               Point_container_iterator& Rotated_points_begin,Point_container_iterator& Rotated_points_end)
        {
            Matrixtype R = get_quaternion(angle,Axis_of_rotation).normalized().toRotationMatrix();
            for(Points_to_rotate_begin;Points_to_rotate_begin!=Points_to_rotate_end;Rotated_points_begin++,Points_to_rotate_begin++)
            {
                *Rotated_points_begin=R*(Points_to_rotate_begin-Center_of_rotation);
            }
        }
        template <class Point_container_iterator,class Matrixtype,class NT>
        void Rigid_motions<Point_container_iterator,Matrixtype,NT>::Euler_angles_rotation(Point_container_iterator& Points_to_rotate_begin,Point_container_iterator& Points_to_rotate_end,
                                                                                                Matrixtype Center_of_rotation, NT angle_x, NT angle_y, NT angle_z, Matrixtype x,Matrixtype y,Matrixtype z,
                                                                                                Point_container_iterator& Rotated_points_begin,Point_container_iterator& Rotated_points_end)
        {
            Matrixtype R;
            R = Eigen::AngleAxisf(angle_x, Eigen::Vector3f::UnitX())
              * Eigen::AngleAxisf(angle_y,  Eigen::Vector3f::UnitY())
              * Eigen::AngleAxisf(angle_z, Eigen::Vector3f::UnitZ());
            for(Points_to_rotate_begin;Points_to_rotate_begin!=Points_to_rotate_end;Rotated_points_begin++,Points_to_rotate_begin++)
            {
                *Rotated_points_begin=R*(Points_to_rotate_begin-Center_of_rotation);
            }
        }
        template <class Point_container_iterator,class Matrixtype,class NT>
        void Rigid_motions<Point_container_iterator,Matrixtype,NT>::Euler_angles_rotation(Point_container_iterator& Points_to_rotate_begin,Point_container_iterator& Points_to_rotate_end,
                                                                                                NT angle_x, NT angle_y, NT angle_z, Matrixtype x,Matrixtype y,Matrixtype z,
                                                                                                Point_container_iterator& Rotated_points_begin,Point_container_iterator& Rotated_points_end)
        {
            Matrixtype R;
            R = Eigen::AngleAxisf(angle_x, Eigen::Vector3f::UnitX())
              * Eigen::AngleAxisf(angle_y,  Eigen::Vector3f::UnitY())
              * Eigen::AngleAxisf(angle_z, Eigen::Vector3f::UnitZ());
        }
        for(Points_to_rotate_begin;Points_to_rotate_begin!=Points_to_rotate_end;Rotated_points_begin++,Points_to_rotate_begin++)
        {
            *Rotated_points_begin=R*(Points_to_rotate_begin-Center_of_rotation);
        }


  }
}


#endif

