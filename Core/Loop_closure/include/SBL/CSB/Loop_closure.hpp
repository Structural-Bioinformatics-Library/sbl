#include <CGAL/Algebraic_kernel_d_1.h>
#include <CGAL/Point_3.h>
#include <CGAL/Vector_3.h>
#include <CGAL/number_utils.h>
#include <CGAL/Kernel/global_functions_3.h>
#ifndef _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_HPP_
#include <SBL/GT/Trigonometric_interval_kernel.hpp>
#include <CGAL/Cartesian.h>
#include <CGAL/Sqrt_extension.h>
#endif

#define  pi 3.141592653589793238462643383279502884197e0
#define min(a,b) ((a) < (b))? (a) : (b)
#define max(a,b) ((a) > (b))? (a) : (b)

template<class Vector,class NT>
void quaternion(Vector axis[], NT quarter_ang, NT p[]);


template<class NT>
void rotation_matrix(NT q[], NT U[3][3]);
template<class NT,class Vector>
void matmul(NT ma[3][3], Vector mb, Vector mc);
template<class NT>
void poly_mul1(NT u1[17], NT u2[17], int p1, int p2, NT u3[17], int *p3);
template<class NT>
void poly_sub1(NT u1[17], NT u2[17], int p1, int p2, NT u3[17], int *p3);
template<class NT>
void poly_mul_sub1(NT u1[17], NT u2[17], NT u3[17], NT u4[17], int p1, int p2, int p3, int p4, NT u5[17], int *p5);
template<class NT>
void poly_mul_sub2(NT u1[5][5], NT u2[5][5], NT u3[5][5], NT u4[5][5], int p1[2], int p2[2], int p3[2], int p4[2], NT u5[5][5], int p5[2]);
template<class NT>
void poly_mul2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT u3[5][5], int p3[2]);
template<class NT>
void poly_sub2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT u3[5][5], int p3[2]);

template<class NT>
void poly_mul_sub2(NT u1[5][5], NT u2[5][5], NT u3[5][5], NT u4[5][5], int p1[2], int p2[2], int p3[2], int p4[2], NT u5[5][5], int p5[2])
 {
  double d1[5][5], d2[5][5];
  int pd1[2], pd2[2];
  poly_mul2(u1, u2, p1, p2, d1, pd1);
  poly_mul2(u3, u4, p3, p4, d2, pd2);
  poly_sub2(d1, d2, pd1, pd2, u5, p5);
 }

template<class NT>
void poly_mul2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT u3[5][5], int p3[2])
 {
  int i1, j1, i2, j2, i3, j3, p11, p12, p21, p22;
  int i, j;
  double u1ij;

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

template<class NT>
void poly_sub2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT u3[5][5], int p3[2])
 {
  int i, j, p11, p12, p21, p22;
  int i1_ok, i2_ok;

  p11 = p1[0];
  p12 = p1[1];
  p21 = p2[0];
  p22 = p2[1];
  p3[0] = max(p11,p21);
  p3[1] = max(p12,p22);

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

template<class NT>
void poly_mul_sub1(NT u1[17], NT u2[17], NT u3[17], NT u4[17], int p1, int p2, int p3, int p4, NT u5[17], int *p5)
 {
  NT d1[17], d2[17];
  int pd1, pd2;

  poly_mul1(u1, u2, p1, p2, d1, &pd1);
  poly_mul1(u3, u4, p3, p4, d2, &pd2);
  poly_sub1(d1, d2, pd1, pd2, u5, p5);

 }

template<class NT>
void poly_sub1(NT u1[17], NT u2[17], int p1, int p2, NT u3[17], int *p3)
 {
  int i;

  *p3 = max(p1, p2);

  for(i=0;i<=*p3;i++)
   {
    if (i > p2)
      u3[i] = u1[i];
    else if (i > p1)
      u3[i] = -u2[i];
    else
      u3[i] = u1[i] - u2[i];
   }

 }
template<class NT>
void poly_mul1(NT u1[17], NT u2[17], int p1, int p2, NT u3[17], int *p3)
 {
  int i, i1, i2, i3;
  double u1i;

  *p3 = p1 + p2;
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


template<class NT>
void rotation_matrix(NT q[4], NT U[3][3])
 {
  NT q0,q1,q2,q3,b0,b1,b2,b3,q00,q01,q02,q03,q11,q12,q13,q22,q23,q33;

  q0 = q[0];
  q1 = q[1];
  q2 = q[2];
  q3 = q[3];
  b0 = 2.0e0*q0;
  b1 = 2.0e0*q1;
  q00 = b0*q0-1.0e0;
  q02 = b0*q2;
  q03 = b0*q3;
  q11 = b1*q1;
  q12 = b1*q2;
  q13 = b1*q3;
  b2 = 2.0e0*q2;
  b3 = 2.0e0*q3;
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
template<class Vector,class NT>
void quaternion(Vector axis, NT quarter_ang, NT p[])
 {
  double tan_w, tan_sqr, tan1, cosine, sine;
  tan_w = std::tan(quarter_ang);
  tan_sqr = tan_w * tan_w;
  tan1 = 1.0e0 + tan_sqr;
  cosine = (1.0e0 - tan_sqr)/tan1;
  sine = 2.0e0*tan_w/tan1;
  p[0] = cosine;
  p[1] = axis.x() * sine;
  p[2] = axis.y() * sine;
  p[3] = axis.z() * sine;
 }

template<class NT,class Vector>
void matmul(NT ma[3][3], Vector mb, Vector mc)
 {
  int i, j;

  for(i=0;i<3;i++)
   {
    mc[i] = 0.;
    for(j=0;j<3;j++)
      mc[i] += ma[i][j]*mb[j];
   }
 }
template<class NT>
NT sign(NT a, NT b)
 {
  if (b>=0.)
    return CGAL::abs(a);
  else
    return -CGAL::abs(a);
 }
namespace SBL
{

  namespace CSB
  {
template<class Kernel=CGAL::Algebraic_kernel_d_1<CGAL::Gmpq>>   class T_tripeptide_loop_to_polynomial;
  template<class Kernel>
  class T_tripeptide_loop_to_polynomial
  {
  public:
      typedef Kernel  K;
      typedef T_tripeptide_loop_to_polynomial<K> self;
      typedef typename K::Polynomial_1 Polynomial;
      typedef typename K::Algebraic_real_1 Real;
      typedef typename K::Polynomial_1::NT NT;
      typedef CGAL::Point_3<CGAL::Cartesian<Real>> Point;
      typedef CGAL::Vector_3<CGAL::Cartesian<Real>> Vector;
      Real get_bond_angle(Vector b1,Vector b2);
      Real get_torsion_angle(Vector b1,Vector b2,Vector b3);
      Polynomial& operator()(Point N1,Point CA1,Point CA3,Point C3,Real b_len[6], Real b_ang[7], Real t_ang[2]);
  };
  template<class Kernel=CGAL::Algebraic_kernel_d_1<CGAL::Gmpq>>   class T_Polynomial_solver;
    template<class Kernel>
    class T_Polynomial_solver
    {
    public:
        typedef Kernel  K;
        typedef T_Polynomial_solver<K> self;
        typedef typename K::Polynomial_1 Polynomial;
        typedef typename K::Algebraic_real_1 Real;
        typedef typename K::Polynomial_1::NT NT;
        typedef CGAL::Point_3<CGAL::Cartesian<Real>> Point;
        typedef CGAL::Vector_3<CGAL::Cartesian<Real>> Vector;
        typedef std::vector<Real> Roots;
        Roots& operator()(Polynomial p);
    };
    template<class Kernel>
    typename T_Polynomial_solver<Kernel>::Roots&
    T_Polynomial_solver<Kernel>::operator()(Polynomial p)
    {
        K ak; // an object of
        typename K::Solve_1 solve = ak.solve_1_object();
        Roots roots;
        solve(p,true, std::back_inserter(roots));
        return roots;
    }
    template<class Kernel>
    typename T_tripeptide_loop_to_polynomial<Kernel>::Real
    T_tripeptide_loop_to_polynomial<Kernel>::get_bond_angle(Vector b1,Vector b2)
    {
        Real arg;
        arg=b1*b2;
        arg=sign(min(CGAL::abs(arg),1.0),arg);
        Real angle=
        SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(arg);
        return angle;
    }
    template<class Kernel>
    typename T_tripeptide_loop_to_polynomial<Kernel>::Real
    T_tripeptide_loop_to_polynomial<Kernel>::get_torsion_angle(Vector b1,Vector b2,Vector b3)
    {
        Vector u,v,s;
        Real arg;
        u=CGAL::cross_product(b1,b2);
        v=CGAL::cross_product(b2,b3);
        s=CGAL::cross_product(b3,b1);
        arg=u*v/CGAL::Sqrt_extension<Real,Real>((u*u)*(v*v)).root();
        arg=sign(min(CGAL::abs(arg),1.0),arg);
        Real angle=(
        SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(arg),s*b2);
        return angle;
    }
    template<class Kernel>
    typename T_tripeptide_loop_to_polynomial<Kernel>::Polynomial&
    T_tripeptide_loop_to_polynomial<Kernel>::operator()(Point N1,Point CA1,Point CA3,Point C3,Real b_len[6], Real b_ang[7], Real t_ang[2])
    {
        Polynomial p16;
        Real len0[6], b_ang0[7], t_ang0[2];
        Real aa13_min_sqr, aa13_max_sqr;
        Real delta[4], xi[3], eta[3], alpha[3], theta[3];
        Real cos_alpha[3], sin_alpha[3], cos_theta[3], sin_theta[3];
        Real cos_delta[4], sin_delta[4];
        Real cos_xi[3], cos_eta[3], sin_xi[3], sin_eta[3];
        Real len_na[3], len_ac[3], len_aa[3];
        Real C0[3][3], C1[3][3], C2[3][3];
        Real Q[5][17], R[3][17];
        Real dr_sqr;
        CGAL::Algebraic_kernel_d_1<CGAL::Gmpq>::Polynomial_1 t;
        Real len1, len2, a_min, a_max;
        Vector axis, rr_a1, rr_c1, rr_n2, rr_a2, rr_n2a2_ref, rr_c1a1;
        Vector rr_a1a2, dr, bb_c1a1, bb_a1a2, bb_a2n2;
        Real p[4], Us[3][3];
        Vector mulpro;
        Vector tmp_val;
        unsigned i, j;
        K ak;
        typename K::Construct_algebraic_real_1 construct_algreal_1 = ak.construct_algebraic_real_1_object();
        for(i=0;i<6;i++)
          len0[i] = b_len[i];
        for(i=0;i<7;i++)
          b_ang0[i] = b_ang[i];
        for(i=0;i<2;i++)
          t_ang0[i] = t_ang[i];
        rr_c1.x() <- 0.;
        rr_c1.y() <- 0.;
        rr_c1.z() <- 0.;
        axis.x() <- 1.;
        axis.y() <- 0.;
        axis.z() <- 0.;

        for(i=0;i<2;i++)
         {
           rr_a1.x() <- SBL::GT::Trigonometric_interval_kernel::Get_cosine()(CGAL::to_double(b_ang0[3*i+1]))*CGAL::to_double(len0[3*i]);
           rr_a1.y() <- SBL::GT::Trigonometric_interval_kernel::Get_sinus()(CGAL::to_double(b_ang0[3*i+1]))*CGAL::to_double(len0[3*i]);
           rr_a1.z() <- 0.0e0;
           rr_n2.x() <- len0[3*i+1];
           rr_n2.y() <- 0.0e0;
           rr_n2.z() <- 0.0e0;
           rr_c1a1= rr_a1 - rr_c1;
           rr_n2a2_ref.x() <- -SBL::GT::Trigonometric_interval_kernel::Get_cosine()(CGAL::to_double(b_ang0[3*i+2]))*CGAL::to_double(len0[3*i+2]);
           rr_n2a2_ref.y() <- SBL::GT::Trigonometric_interval_kernel::Get_sinus()(CGAL::to_double(b_ang0[3*i+2]))*CGAL::to_double(len0[3*i+2]);
           rr_n2a2_ref.z() <- 0.0e0;
           Real tmp=CGAL::to_double(t_ang0[i])*0.25e0;
           quaternion(axis,tmp , p);
           rotation_matrix(p, Us);
           matmul(Us, rr_n2a2_ref, mulpro);
           rr_a2 =  mulpro + rr_n2;
           rr_a1a2 = rr_a2 - rr_a1;
           dr = rr_a1a2;
           len2 = dr*dr;
           len1 = CGAL::Sqrt_extension<Real,Real>(len2).root();
           len_aa[i+1] = len1;

             bb_c1a1 = rr_c1a1/len0[3*i];
             bb_a1a2 = rr_a1a2/len1;
             bb_a2n2 = (rr_n2 - rr_a2)/len0[3*i+2];

             tmp_val = -bb_a1a2;
           xi[i+1]=get_bond_angle(tmp_val, bb_a2n2);

             tmp_val = -bb_c1a1;
           eta[i]=get_bond_angle(bb_a1a2, tmp_val);
           delta[i+1]=get_torsion_angle(bb_c1a1, bb_a1a2, bb_a2n2);
           delta[i+1] = pi - delta[i+1];
         }

        a_min = b_ang[3] - (xi[1] + eta[1]);
        a_max = min((b_ang[3] + (xi[1] + eta[1])), pi);

        aa13_min_sqr = len_aa[1]*len_aa[1] + len_aa[2]*len_aa[2] - 2.0e0*len_aa[1]*len_aa[2]*SBL::GT::Trigonometric_interval_kernel::Get_cosine()(a_min);
        aa13_max_sqr = len_aa[1]*len_aa[1] + len_aa[2]*len_aa[2] - 2.0e0*len_aa[1]*len_aa[2]*SBL::GT::Trigonometric_interval_kernel::Get_cosine()(a_max);

        Vector ca1ca3(CA1,CA3);
        dr_sqr=ca1ca3*ca1ca3;
        len_aa[0]=CGAL::Sqrt_extension<Real,Real>(dr_sqr).root();

        Vector ca1n1(CA1,N1);
        len_na[0] = CGAL::Sqrt_extension<Real,Real>(ca1n1*ca1n1).root();
        len_na[1] = len0[2];
        len_na[2] = len0[5];
        Vector ca3c3(CA3,C3);
        len_ac[0] = len0[0];
        len_ac[1] = len0[3];
        len_ac[2] = CGAL::Sqrt_extension<Real,Real>(ca3c3*ca3c3).root();

        Vector unit_ca1n1=ca1n1/len_na[0];
        Vector unit_ca3c3=ca3c3/len_na[2];
        Vector unit_ca1ca3=ca1ca3/len_aa[0];

        tmp_val = -unit_ca1n1;
        delta[3]=get_torsion_angle(tmp_val,unit_ca1ca3,unit_ca3c3);
        delta[0] = delta[3];


        xi[0]=get_bond_angle(tmp_val,unit_ca1n1);
        eta[2]=get_bond_angle(unit_ca1ca3,unit_ca3c3);

        for(i=0;i<3;i++)
         {
           cos_delta[i+1] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(CGAL::to_double(delta[i+1]));
           sin_delta[i+1] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(CGAL::to_double(delta[i+1]));
           cos_xi[i] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(CGAL::to_double(xi[i]));
           sin_xi[i] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(CGAL::to_double(xi[i]));
           sin_xi[i] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(CGAL::to_double(xi[i]));
           cos_eta[i] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(CGAL::to_double(eta[i]));
           cos_eta[i] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(CGAL::to_double(eta[i]));
           sin_eta[i] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(CGAL::to_double(eta[i]));
           sin_eta[i] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(CGAL::to_double(eta[i]));
         }
        cos_delta[0] = cos_delta[3];
        sin_delta[0] = sin_delta[3];
        theta[0] = b_ang0[0];
        theta[1] = b_ang0[3];
        theta[2] = b_ang0[6];
        for(i=0;i<3;i++)
          cos_theta[i] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(CGAL::to_double(theta[i]));

        cos_alpha[0] = -(CGAL::to_double(CGAL::ipower(len_aa[0],2)) + CGAL::to_double(CGAL::ipower(len_aa[1],2)) - CGAL::to_double(CGAL::ipower(len_aa[2],2)))/CGAL::to_double((2.0e0*len_aa[0]*len_aa[1]));
        alpha[0] = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(cos_alpha[0]);
        sin_alpha[0] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(alpha[0]);
        cos_alpha[1] = (CGAL::ipower(len_aa[1],2) + CGAL::ipower(len_aa[2],2) - CGAL::ipower(len_aa[0],2))/(2.0e0*len_aa[1]*len_aa[2]);
        alpha[1] = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(cos_alpha[1]);
        sin_alpha[1] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(alpha[1]);
        alpha[2] = pi - alpha[0] + alpha[1];
        cos_alpha[2] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(alpha[2]);
        sin_alpha[2] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(alpha[2]);


        Real A0, A1, A2, A3, A4, A21, A22, A31, A32, A41, A42;
        Real B0[3], B1[3], B2[3], B3[3], B4[3], B5[3], B6[3], B7[3], B8[3];
        Real u11[5][5], u12[5][5], u13[5][5], u31[5][5], u32[5][5], u33[5][5];
        Real um1[5][5], um2[5][5], um3[5][5], um4[5][5], um5[5][5], um6[5][5], q_tmp[5][5];
        Real p1 [2], p3[2], p_um1[2], p_um2[2], p_um3[2], p_um4[2], p_um5[2], p_um6[2], p_Q[2];
        int p2, p4, p_f1, p_f2, p_f3, p_f4, p_f5, p_f6, p_f7, p_f8, p_f9;
        int p_f10, p_f11, p_f12, p_f13, p_f14, p_f15, p_f16, p_f17, p_f18;
        int p_f19, p_f20, p_f21, p_f22, p_f23, p_f24, p_f25, p_f26;
        int p_final;
        Real f1[17], f2[17], f3[17], f4[17], f5[17], f6[17], f7[17], f8[17], f9[17];
        Real f10[17], f11[17], f12[17], f13[17], f14[17], f15[17], f16[17], f17[17], f18[17];
        Real f19[17], f20[17], f21[17], f22[17], f23[17], f24[17], f25[17], f26[17];


        for(i=0;i<3;i++)
         {
          A0 = cos_alpha[i]*cos_xi[i]*cos_eta[i] - cos_theta[i];
          A1 = -sin_alpha[i]*cos_xi[i]*sin_eta[i];
          A2 = sin_alpha[i]*sin_xi[i]*cos_eta[i];
          A3 = sin_xi[i]*sin_eta[i];
          A4 = A3*cos_alpha[i];
          j = i;
          A21 = A2*cos_delta[j];
          A22 = A2*sin_delta[j];
          A31 = A3*cos_delta[j];
          A32 = A3*sin_delta[j];
          A41 = A4*cos_delta[j];
          A42 = A4*sin_delta[j];
          B0[i] = A0 + A22 + A31;
          B1[i] = 2.0e0*(A1 + A42);
          B2[i] = 2.0e0*(A32 - A21);
          B3[i] = -4.0e0*A41;
          B4[i] = A0 + A22 - A31;
          B5[i] = A0 - A22 - A31;
          B6[i] = -2.0e0*(A21 + A32);
          B7[i] = 2.0e0*(A1 - A42);
          B8[i] = A0 - A22 + A31;
         }
        i = 0;
        C0[i][0] = B0[i];
        C0[i][1] = B2[i];
        C0[i][2] = B5[i];
        C1[i][0] = B1[i];
        C1[i][1] = B3[i];
        C1[i][2] = B7[i];
        C2[i][0] = B4[i];
        C2[i][1] = B6[i];
        C2[i][2] = B8[i];
        for(i=1;i<3;i++)
         {
          C0[i][0] = B0[i];
          C0[i][1] = B1[i];
          C0[i][2] = B4[i];
          C1[i][0] = B2[i];
          C1[i][1] = B3[i];
          C1[i][2] = B6[i];
          C2[i][0] = B5[i];
          C2[i][1] = B7[i];
          C2[i][2] = B8[i];
         }

        for(i=0;i<3;i++)
         {
           u11[0][i] = C0[0][i];
           u12[0][i] = C1[0][i];
           u13[0][i] = C2[0][i];
           u31[i][0] = C0[1][i];
           u32[i][0] = C1[1][i];
           u33[i][0] = C2[1][i];
         }
        p1[0] = 2;
        p1[1] = 0;
        p3[0] = 0;
        p3[1] = 2;

        poly_mul_sub2(u32, u32, u31, u33, p3, p3, p3, p3, um1, p_um1);
        poly_mul_sub2(u12, u32, u11, u33, p1, p3, p1, p3, um2, p_um2);
        poly_mul_sub2(u12, u33, u13, u32, p1, p3, p1, p3, um3, p_um3);
        poly_mul_sub2(u11, u33, u31, u13, p1, p3, p3, p1, um4, p_um4);
        poly_mul_sub2(u13, um1, u33, um2, p1, p_um1, p3, p_um2, um5, p_um5);
        poly_mul_sub2(u13, um4, u12, um3, p1, p_um4, p1, p_um3, um6, p_um6);
        poly_mul_sub2(u11, um5, u31, um6, p1, p_um5, p3, p_um6, q_tmp, p_Q);

        for(i=0;i<5;i++)
          for(j=0;j<5;j++)
            Q[i][j] = q_tmp[i][j];


        for(i=0;i<3;i++)
          for(j=0;j<17;j++)
            R[i][j] = 0.;
        for(i=0;i<3;i++)
         {
          R[0][i] = C0[2][i];
          R[1][i] = C1[2][i];
          R[2][i] = C2[2][i];
         }
        p2 = 2;
        p4 = 4;

        poly_mul_sub1(R[1], R[1], R[0], R[2], p2, p2, p2, p2, f1, &p_f1);
        poly_mul1(R[1], R[2], p2, p2, f2, &p_f2);
        poly_mul_sub1(R[1], f1, R[0], f2, p2, p_f1, p2, p_f2, f3, &p_f3);
        poly_mul1(R[2], f1, p2, p_f1, f4, &p_f4);
        poly_mul_sub1(R[1], f3, R[0], f4, p2, p_f3, p2, p_f4, f5, &p_f5);

        poly_mul_sub1(Q[1], R[1], Q[0], R[2], p4, p2, p4, p2, f6, &p_f6);
        poly_mul_sub1(Q[2], f1, R[2], f6, p4, p_f1, p2, p_f6, f7, &p_f7);
        poly_mul_sub1(Q[3], f3, R[2], f7, p4, p_f3, p2, p_f7, f8, &p_f8);
        poly_mul_sub1(Q[4], f5, R[2], f8, p4, p_f5, p2, p_f8, f9, &p_f9);

        poly_mul_sub1(Q[3], R[1], Q[4], R[0], p4, p2, p4, p2, f10, &p_f10);
        poly_mul_sub1(Q[2], f1, R[0], f10, p4, p_f1, p2, p_f10, f11, &p_f11);
        poly_mul_sub1(Q[1], f3, R[0], f11, p4, p_f3, p2, p_f11, f12, &p_f12);

        poly_mul_sub1(Q[2], R[1], Q[1], R[2], p4, p2, p4, p2, f13, &p_f13);
        poly_mul_sub1(Q[3], f1, R[2], f13, p4, p_f1, p2, p_f13, f14, &p_f14);
        poly_mul_sub1(Q[3], R[1], Q[2], R[2], p4, p2, p4, p2, f15, &p_f15);
        poly_mul_sub1(Q[4], f1, R[2], f15, p4, p_f1, p2, p_f15, f16, &p_f16);
        poly_mul_sub1(Q[1], f14, Q[0], f16, p4, p_f14, p4, p_f16, f17, &p_f17);

        poly_mul_sub1(Q[2], R[2], Q[3], R[1], p4, p2, p4, p2, f18, &p_f18);
        poly_mul_sub1(Q[1], R[2], Q[3], R[0], p4, p2, p4, p2, f19, &p_f19);
        poly_mul_sub1(Q[3], f19, Q[2], f18, p4, p_f19, p4, p_f18, f20, &p_f20);
        poly_mul_sub1(Q[1], R[1], Q[2], R[0], p4, p2, p4, p2, f21, &p_f21);
        poly_mul1(Q[4], f21, p4, p_f21, f22, &p_f22);
        poly_sub1(f20, f22, p_f20, p_f22, f23, &p_f23);
        poly_mul1(R[0], f23, p2, p_f23, f24, &p_f24);
        poly_sub1(f17, f24, p_f17, p_f24, f25, &p_f25);
        poly_mul_sub1(Q[4], f12, R[2], f25, p4, p_f12, p2, p_f25, f26, &p_f26);
        Real poly_coeff[17];
        poly_mul_sub1(Q[0], f9, R[0], f26, p4, p_f9, p2, p_f26, poly_coeff, &p_final);

        if (p_final != 16)
         {
          printf("Error. Degree of polynomial is not 16!\n");
          exit(1);
         }
        if (poly_coeff[16] < 0.0e0)
        {
            for(i=0;i<17;i++)
             poly_coeff[i] *= -1.0;
        }

          Polynomial x = CGAL::shift(Polynomial(1),1);
          Polynomial buffer;
          Polynomial Output = CGAL::shift(Polynomial(1),1)*poly_coeff[1]+poly_coeff[0];
          for(i=16;i>1;i--)
          {
              buffer=x;
              for(j=i+1;j<17;j++)
              {
                buffer*=x;
              }
              buffer*=poly_coeff[i];
              Output+=buffer;
          }
          return Output;
    }


  }
}
