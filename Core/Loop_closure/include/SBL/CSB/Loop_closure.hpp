#include <CGAL/Algebraic_kernel_d_1.h>
#include <CGAL/Point_3.h>
#include <CGAL/Vector_3.h>
#include <CGAL/number_utils.h>
#include <CGAL/Kernel/global_functions_3.h>
#ifndef _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_HPP_
#endif
#include <CGAL/Cartesian.h>
#include <CGAL/Sqrt_extension.h>
#include <cmath>
#define CGAL_USE_MPFI
#include <CGAL/Gmpfi.h>
#include <SBL/GT/Trigonometric_interval_kernel.hpp>
#define  pi_local 3.141592653589793238462643383279502884197e0
#define min_local(a,b) ((a) < (b))? (a) : (b)
#define max_local(a,b) ((a) > (b))? (a) : (b)
template<class Vector,class NT>
void quaternion(Vector axis, NT quarter_ang, NT (&p)[4]);


template<class NT>
void rotation_matrix(NT q[], NT (&U)[3][3]);
template<class NT,class Vector>
void matmul(NT ma[3][3], Vector mb, Vector &mc);
template<class NT>
void poly_mul1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3);
template<class NT>
void poly_sub1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3);
template<class NT>
void poly_mul_sub1(NT u1[17], NT u2[17], NT u3[17], NT u4[17], int p1, int p2, int p3, int p4, NT (&u5)[17], int &p5);
template<class NT>
void poly_mul_sub2(NT u1[5][5], NT u2[5][5], NT u3[5][5], NT u4[5][5], int p1[2], int p2[2], int p3[2], int p4[2], NT (&u5)[5][5], int (&p5)[2]);
template<class NT>
void poly_mul2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2]);
template<class NT>
void poly_sub2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2]);

template<class FT,class Vector>
FT get_bond_angle(Vector u,Vector v);
template<class FT,class Vector>
FT get_bond_angle(Vector u,Vector v)
{
    FT sscosine,bangle;
    mpfr_t pi;
    mpfr_init2(pi, u.x().get_precision());
    mpfr_const_pi(pi,MPFR_RNDN);
    FT Pi(pi);
    sscosine=u*v;
    sscosine=-CGAL::sign(sscosine)*sscosine*sscosine/((u*u)*(v*v));
    CGAL::Sign sign = CGAL::sign(sscosine);
    FT double_angle_cosine = 2*CGAL::abs(sscosine) - 1;
    bangle = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(double_angle_cosine)/2;
    if(sign == CGAL::NEGATIVE)
      bangle = Pi - bangle;
    return bangle;
}
template<class FT,class Vector>
FT get_dihedral_angle(Vector u,Vector v,Vector w);
template<class FT,class Vector>
FT get_dihedral_angle(Vector u,Vector v,Vector w)
{
    FT sscosine,dangle,signdummy;
    mpfr_t pi;
    mpfr_init2(pi, u.x().get_precision());
    mpfr_const_pi(pi,MPFR_RNDN);
    FT Pi(pi);
    sscosine=CGAL::cross_product(u,v)*CGAL::cross_product(v,w);
    sscosine=CGAL::sign(sscosine)*sscosine*sscosine/((CGAL::cross_product(u,v)*CGAL::cross_product(u,v))*(CGAL::cross_product(v,w)*CGAL::cross_product(v,w)));    CGAL::Sign sign = CGAL::sign(sscosine);
    FT double_angle_cosine = 2*CGAL::abs(sscosine) - 1;
    dangle = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(double_angle_cosine)/2;
    if(sign == CGAL::NEGATIVE)
      dangle = Pi - dangle;
    signdummy=w.x()*-u.y()*v.z()+v.y()*u.z()+w.y()*-v.x()*u.z()+u.x()*v.z()+w.z()*-u.x()*v.y()+v.x()*u.y();
    return -CGAL::sign(signdummy)*dangle;


}






template<class NT>
NT calc_t1(NT t0, NT t2,NT C0[3][3],NT C1[3][3],NT C2[3][3])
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
template<class NT>
NT calc_t2(NT t0,NT Q[5][17],NT R[3][17]);
template<class NT>
NT calc_t2(NT t0,NT Q[5][17],NT R[3][17])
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
template<class NT>
void poly_mul_sub2(NT u1[5][5], NT u2[5][5], NT u3[5][5], NT u4[5][5], int p1[2], int p2[2], int p3[2], int p4[2], NT (&u5)[5][5], int (&p5)[2])
 {
  NT d1[5][5], d2[5][5];
  int pd1[2], pd2[2];
  poly_mul2(u1, u2, p1, p2, d1, pd1);
  poly_mul2(u3, u4, p3, p4, d2, pd2);
  poly_sub2(d1, d2, pd1, pd2, u5, p5);
 }

template<class NT>
void poly_mul2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2])
 {
  int i1, j1, i2, j2, i3, j3, p11, p12, p21, p22;
  int i, j;
  NT u1ij;

  for(i=0;i<2;i++)
    p3[i] = p1[i] + p2[i];
  for(i=0;i<5;i++)
    for(j=0;j<5;j++)
      u3[i][j] = CGAL::Gmpfr(0.0e0);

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
void poly_sub2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2])
 {
  int i, j, p11, p12, p21, p22;
  int i1_ok, i2_ok;

  p11 = p1[0];
  p12 = p1[1];
  p21 = p2[0];
  p22 = p2[1];
  p3[0] = max_local(p11,p21);
  p3[1] = max_local(p12,p22);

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
void poly_mul_sub1(NT u1[17], NT u2[17], NT u3[17], NT u4[17], int p1, int p2, int p3, int p4, NT (&u5)[17], int &p5)
 {
  NT d1[17], d2[17];
  int pd1, pd2;

  poly_mul1(u1, u2, p1, p2, d1, pd1);
  poly_mul1(u3, u4, p3, p4, d2, pd2);
  poly_sub1(d1, d2, pd1, pd2, u5, p5);

 }

template<class NT>
void poly_sub1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3)
 {
  int i;

  p3 = max_local(p1, p2);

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
template<class NT>
void poly_mul1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3)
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


template<class NT>
void rotation_matrix(NT q[4], NT (&U)[3][3])
 {
  NT q0,q1,q2,q3,b0,b1,b2,b3,q00,q01,q02,q03,q11,q12,q13,q22,q23,q33;

  NT two,one;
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
template<class Vector,class NT>
void quaternion(Vector axis, NT quarter_ang, NT (&p)[4])
 {
  NT tan_w, tan_sqr, tan1, cosine, sine;

  NT two,one;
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

template<class NT,class Vector>
void matmul(NT ma[3][3], Vector mb, Vector &mc)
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
template<class NT>
NT sign(NT a, NT b)
 {
  if (b>=0.)
    return a.abs();
  else
    return -a.abs();
 }
namespace SBL
{

  namespace CSB
  {
template<class Kernel=CGAL::Algebraic_kernel_d_1<CGAL::Gmpq>>   class T_tripeptide_loop_to_polynomial;
  template<class Kernel=CGAL::Algebraic_kernel_d_1<CGAL::Gmpq>>   class T_Polynomial_solver;
  template<class Kernel=CGAL::Algebraic_kernel_d_1<CGAL::Gmpq>>   class T_TLC_roots_to_coordinates;
  template<class Kernel=CGAL::Algebraic_kernel_d_1<CGAL::Gmpq>>   class T_Tripeptide_loop_closure;
  template<class Kernel>
  class T_Tripeptide_loop_closure
  {
  public:
      typedef Kernel  K;
      typedef T_tripeptide_loop_to_polynomial<K> self;
      typedef typename K::Polynomial_1 Polynomial;
      typedef typename K::Algebraic_real_1 Real;
      typedef  CGAL::Gmpfr NT;
      typedef CGAL::Point_3<CGAL::Cartesian<NT>> Point;
      typedef CGAL::Vector_3<CGAL::Cartesian<NT>> Vector;
      typedef SBL::GT::Trigonometric_interval_kernel trigo;
      typedef trigo::Get_cosine cos;
      typedef trigo::Get_arc_tangent_2 arctan2;
      typedef trigo::Get_sinus sin;
      typedef trigo::Get_tangent tan;
      typedef trigo::Get_arc_cosinus arccos;
      typedef std::vector<Real> Roots;
      Polynomial m_p;
      Roots m_rts;
      void
      operator()(Point N1,Point CA1,Point CA3,Point C3,NT b_len[6], NT b_ang[7], NT t_ang[2], std::vector<std::array<NT,27>> &Coordinates);
  };
  template<class Kernel>
  void
  T_Tripeptide_loop_closure<Kernel>::operator()(Point N1,Point CA1,Point CA3,Point C3,NT b_len[6], NT b_ang[7], NT t_ang[2], std::vector<std::array<NT,27>> &Coordinates)
  {
       Polynomial poly; Roots r;
       r.reserve(16);
       m_p=poly;
       m_rts=r;
      //T_tripeptide_loop_to_polynomial
       NT  C0[3][3],C1[3][3],C2[3][3],Q[5][17], Us[3][3], p[4], R[3][17], cos_alpha[3], sin_alpha[3], cos_xi[3], sin_xi[3], cos_eta[3], sin_eta[3], cos_delta[4], sin_delta[4], len_ac[3], len_na[3], len_aa[3];
       Vector unit_ca1ca3,ca1n1;

    T_tripeptide_loop_to_polynomial<K>()(N1,CA1,CA3,C3,b_len,b_ang,t_ang,m_p,cos_alpha,sin_alpha,cos_xi,sin_xi,cos_eta,sin_eta,cos_delta,sin_delta,unit_ca1ca3,len_ac,len_na,len_aa,ca1n1,C2,C1,C0,Q,Us,p,R);
    T_Polynomial_solver<K>()(m_p,m_rts);
    T_TLC_roots_to_coordinates<K>()(m_rts,cos_alpha,sin_alpha,cos_xi,sin_xi,cos_eta,sin_eta,cos_delta,sin_delta,unit_ca1ca3,len_ac,len_na,len_aa,ca1n1,CA1,N1,C3,CA3,C2,C1,C0,Q,Us,p,R,Coordinates);
  }
  template<class Kernel>
  class T_tripeptide_loop_to_polynomial
  {
  public:
      typedef Kernel  K;
      typedef T_tripeptide_loop_to_polynomial<K> self;
      typedef typename K::Polynomial_1 Polynomial;
      typedef typename K::Algebraic_real_1 Real;
      typedef  CGAL::Gmpfr NT;
      typedef CGAL::Point_3<CGAL::Cartesian<NT>> Point;
      typedef CGAL::Vector_3<CGAL::Cartesian<NT>> Vector;
      typedef SBL::GT::Trigonometric_interval_kernel trigo;
      typedef trigo::Get_cosine cos;
      typedef trigo::Get_arc_tangent_2 arctan2;
      typedef trigo::Get_sinus sin;
      typedef trigo::Get_tangent tan;
      typedef trigo::Get_arc_cosinus arccos;
      static NT get_bond_angle(Vector b1,Vector b2);
      static NT get_torsion_angle(Vector b1,Vector b2,Vector b3);
      void
      operator()(Point N1,Point CA1,Point CA3,Point C3,NT b_len[6], NT b_ang[7], NT t_ang[2],Polynomial& p_Output,NT (&cos_alpha)[3],NT (&sin_alpha)[3],NT (&cos_xi)[3],NT (&sin_xi)[3],NT (&cos_eta)[3],NT (&sin_eta)[3],NT (&cos_delta)[4],NT (&sin_delta)[4],Vector& unit_ca1ca3,NT (&len_ac)[3],NT (&len_na)[3],NT (&len_aa)[3],Vector& ca1n1,NT (&C2)[3][3],NT (&C1)[3][3],NT (&C0)[3][3],NT (&Q)[5][17],NT (&Us)[3][3],NT (&p)[4],NT (&R)[3][17]);
  };

    template<class Kernel>
    class T_Polynomial_solver
    {
    public:
        typedef Kernel  K;
        typedef T_Polynomial_solver<K> self;
        typedef typename K::Polynomial_1 Polynomial;
        typedef typename K::Algebraic_real_1 Real;
        typedef  CGAL::Gmpfr NT;
        typedef CGAL::Point_3<CGAL::Cartesian<NT>> Point;
        typedef CGAL::Vector_3<CGAL::Cartesian<NT>> Vector;
        typedef std::vector<Real> Roots;
        void operator()(Polynomial& p_Output,Roots& Roots);
    };
      template<class Kernel>
      class T_TLC_roots_to_coordinates
      {
      public:
          typedef Kernel  K;
          typedef T_Polynomial_solver<K> self;
          typedef typename K::Polynomial_1 Polynomial;
          typedef typename K::Algebraic_real_1 Real;
          typedef  CGAL::Gmpfr NT;
          typedef CGAL::Point_3<CGAL::Cartesian<NT>> Point;
          typedef CGAL::Vector_3<CGAL::Cartesian<NT>> Vector;
          typedef std::vector<Real> Roots;
          void operator()(Roots& Roots,NT cos_alpha[3],NT sin_alpha[3],NT cos_xi[3],NT sin_xi[3],NT cos_eta[3],NT sin_eta[3],NT cos_delta[4],NT sin_delta[4],Vector unit_ca1ca3,NT len_ac[3],NT len_na[3],NT len_aa[3],Vector ca1n1,Point CA1,Point N1,Point C3,Point CA3,NT C2[3][3],NT C1[3][3],NT C0[3][3],NT Q[5][17],NT (&Us)[3][3],NT (&p)[4],NT R[3][17], std::vector<std::array<NT,27>> &Coordinates);
      };
    template<class Kernel>
    typename T_tripeptide_loop_to_polynomial<Kernel>::NT
    T_tripeptide_loop_to_polynomial<Kernel>::get_bond_angle(Vector b1,Vector b2)
    {
        NT arg;
        arg=b1*b2;
        arg=sign(min_local(arg.abs(),1.0),arg);
//todo rename and make function
        NT angle=SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(arg);
        return angle;
    }
    template<class Kernel>
    typename T_tripeptide_loop_to_polynomial<Kernel>::NT
    T_tripeptide_loop_to_polynomial<Kernel>::get_torsion_angle(Vector b1,Vector b2,Vector b3)
    {
        Vector u,v,s;
        NT arg;
        u=CGAL::cross_product(b1,b2);
        v=CGAL::cross_product(b2,b3);
        s=CGAL::cross_product(b3,b1);
        arg=u*v/((u*u)*(v*v)).sqrt(CGAL::Gmpfr::get_default_precision());
        arg=sign(min_local(arg.abs(),1.0),arg);
        CGAL::Gmpfi test=SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(arg);
        NT angle=sign((test.inf()+test.sup())/2,s*b2);
        return angle;
    }
    template<class Kernel>
    void
    T_tripeptide_loop_to_polynomial<Kernel>::operator()(Point N1,Point CA1,Point CA3,Point C3,NT b_len[6], NT b_ang[7], NT t_ang[2],Polynomial& p_Output,NT (&cos_alpha)[3],NT (&sin_alpha)[3],NT (&cos_xi)[3],NT (&sin_xi)[3],NT (&cos_eta)[3],NT (&sin_eta)[3],NT (&cos_delta)[4],NT (&sin_delta)[4],Vector& unit_ca1ca3,NT (&len_ac)[3],NT (&len_na)[3],NT (&len_aa)[3],Vector& ca1n1,NT (&C2)[3][3],NT (&C1)[3][3],NT (&C0)[3][3],NT (&Q)[5][17],NT (&Us)[3][3],NT (&p)[4],NT (&R)[3][17])
    {
/*
        unsigned i,j;
        mpfr_t pi;
        mpfr_init2(pi, CGAL::Gmpfr::get_default_precision());
        mpfr_const_pi(pi,MPFR_RNDN);
        NT Pi(pi);
        std::vector<Vector> zhat(3),zhattau(3),zhattheta(3);//unit vectors
        std::vector<NT> alpha(3),eta(3),xi(3),theta(3),delta(3);
        std::vector<std::vector<std::vector<NT>>> P(3,std::vector<std::vector<NT>>(3,std::vector<NT>(3)));
        std::vector<NT> cos_alpha(3),sin_alpha(3),cos_xi(3),sin_xi(3);
        std::vector<NT> cos_eta(3),sin_eta(3),cos_delta(3),sin_delta(3),cos_theta(3),sintheta(3);
        NT two,one,three,four;
        mpfr_set_str(one.fr(),"1",10,MPFR_RNDN);
        mpfr_set_str(two.fr(),"2",10,MPFR_RNDN);
        mpfr_set_str(three.fr(),"3",10,MPFR_RNDN);
        mpfr_set_str(four.fr(),"4",10,MPFR_RNDN);
        double tw=mpfr_get_d(two.fr(),MPFR_RNDN);
        std::vector<double> AAAlfd(3),AAAetd(3),AAAxid(3),AAAthd(3),AAAded(3);
        for(i=0;i<3;i++)
        {
            zhat[i]=Backbone[1+(3+3*i)%9]-Backbone[1+3*i];
            zhat[i]=zhat[i]/(zhat[i]*zhat[i]).sqrt();
            zhattau[i]=Backbone[2+3*i]-Backbone[1+3*i];
            zhattau[i]=zhattau[i]/(zhattau[i]*zhattau[i]).sqrt();
            zhattheta[i]=Backbone[(3+3*i)%9]-Backbone[1+(3+3*i)%9];
            zhattheta[i]=zhattheta[i]/(zhattheta[i]*zhattheta[i]).sqrt();
        }
        for(i=0;i<3;i++)
        {
            alpha[i]=SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(zhat[i]*zhat[(2+i)%3]);
            AAAlfd[i]=mpfr_get_d(alpha[i].fr(),MPFR_RNDN);
            eta[i]=SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(zhat[i]*zhattau[i]);
            AAAetd[i]=mpfr_get_d(eta[i].fr(),MPFR_RNDN);
            xi[i]=SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(-zhat[i]*zhattheta[i]);
            AAAxid[i]=mpfr_get_d(xi[i].fr(),MPFR_RNDN);
            theta[i]=get_bond_angle(Backbone[1+3*i]-Backbone[0+3*i],Backbone[2+3*i]-Backbone[1+3*i]);
            AAAthd[i]=mpfr_get_d(theta[i].fr(),MPFR_RNDN);
            delta[i]=get_dihedral_angle<NT>(Backbone[1+3*i]-Backbone[2+3*i],Backbone[1+(3+3*i)%9]-Backbone[1+3*i],Backbone[(3+3*i)%9]-Backbone[1+(3+3*i)%9]);
            AAAded[i]=mpfr_get_d(delta[i].fr(),MPFR_RNDN);
        }
        for(i=0;i<3;i++)
        {
            P[0][0][i]=-cos()(theta[i])-cos()(xi[(2+i)%3])*cos()(alpha[i]+eta[i])+cos()(delta[(2+i)%3])*sin()(xi[(2+i)%3])*sin()(alpha[i]+eta[i]);
            P[0][1][i]=two*sin()(delta[(2+i)%3])*sin()(xi[(2+i)%3])*sin()(eta[i]);
            P[0][2][i]=-cos()(theta[i])-cos()(xi[(2+i)%3])*cos()(alpha[i]-eta[i])+cos()(delta[(2+i)%3])*sin()(xi[(2+i)%3])*sin()(alpha[i]-eta[i]);
            P[1][0][i]=-two*sin()(delta[(2+i)%3])*sin()(xi[(2+i)%3])*sin()(alpha[i]+eta[i]);
            P[1][1][i]=four*cos()(delta[(2+i)%3])*sin()(xi[(2+i)%3])*sin()(eta[i]);
            P[1][2][i]=-two*sin()(delta[(2+i)%3])*sin()(xi[(2+i)%3])*sin()(alpha[i]-eta[i]);
            P[2][0][i]=-cos()(theta[i])-cos()(xi[(2+i)%3])*cos()(alpha[i]+eta[i])-cos()(delta[(2+i)%3])*sin()(xi[(2+i)%3])*sin()(alpha[i]+eta[i]);
            P[2][1][i]=-P[0][1][i];
            P[2][2][i]=-cos()(theta[i])-cos()(xi[(2+i)%3])*cos()(alpha[i]-eta[i])-cos()(delta[(2+i)%3])*sin()(xi[(2+i)%3])*sin()(alpha[i]-eta[i]);
        }




        Polynomial p16;

        for(i=0;i<3;i++)
         {
           cos_delta[i] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()((delta[(2+i)%3]));
           sin_delta[i] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((delta[(2+i)%3]));
           cos_xi[i] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()((xi[i]));
           sin_xi[i] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((xi[i]));
           cos_eta[i] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()((eta[i]));
           sin_eta[i] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((eta[i]));
           cos_theta[i] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()((theta[i]));
           sintheta[i] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((theta[i]));
           cos_alpha[i]= SBL::GT::Trigonometric_interval_kernel::Get_cosine()((alpha[i]));
           sin_alpha[i] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((alpha[i]));
         }

        //alpha[2] = Pi - alpha[0] + alpha[1];


        NT C0[3][3], C1[3][3], C2[3][3];
        NT Q[5][17], R[3][17];
        NT p[4], Us[3][3];
        NT A0, A1, A2, A3, A4, A21, A22, A31, A32, A41, A42;
        NT B0[3], B1[3], B2[3], B3[3], B4[3], B5[3], B6[3], B7[3], B8[3];
        NT u11[5][5], u12[5][5], u13[5][5], u31[5][5], u32[5][5], u33[5][5];
        NT um1[5][5], um2[5][5], um3[5][5], um4[5][5], um5[5][5], um6[5][5], q_tmp[5][5];
        int p1 [2], p3[2], p_um1[2], p_um2[2], p_um3[2], p_um4[2], p_um5[2], p_um6[2], p_Q[2];
        int p2, p4, p_f1, p_f2, p_f3, p_f4, p_f5, p_f6, p_f7, p_f8, p_f9;
        int p_f10, p_f11, p_f12, p_f13, p_f14, p_f15, p_f16, p_f17, p_f18;
        int p_f19, p_f20, p_f21, p_f22, p_f23, p_f24, p_f25, p_f26;
        int p_final;
        NT f1[17], f2[17], f3[17], f4[17], f5[17], f6[17], f7[17], f8[17], f9[17];
        NT f10[17], f11[17], f12[17], f13[17], f14[17], f15[17], f16[17], f17[17], f18[17];
        NT f19[17], f20[17], f21[17], f22[17], f23[17], f24[17], f25[17], f26[17];
        */
        Polynomial p16;
        mpfr_t pi;
        mpfr_init2(pi, CGAL::Gmpfr::get_default_precision());
        mpfr_const_pi(pi,MPFR_RNDN);
        NT Pi(pi);
        NT two,one,three,four;
        mpfr_set_str(one.fr(),"1",10,MPFR_RNDN);
        mpfr_set_str(two.fr(),"2",10,MPFR_RNDN);
        mpfr_set_str(three.fr(),"3",10,MPFR_RNDN);
        mpfr_set_str(four.fr(),"4",10,MPFR_RNDN);
        double tw=mpfr_get_d(two.fr(),MPFR_RNDN);
                NT len0[6], b_ang0[7], t_ang0[2];
                NT aa13_min_sqr, aa13_max_sqr;
                NT delta[4], xi[3], eta[3], alpha[3], theta[3],cos_theta[3];
                //NT cos_alpha[3], sin_alpha[3], cos_theta[3], sin_theta[3];
                //NT cos_delta[4], sin_delta[4];
                //NT cos_xi[3], cos_eta[3], sin_xi[3], sin_eta[3];
                //NT len_na[3], len_ac[3], len_aa[3];
                //NT C0[3][3], C1[3][3], C2[3][3];
                //NT Q[5][17], R[3][17];
                NT dr_sqr;
                NT len1, len2, a_min, a_max;
                Vector axis, rr_a1, rr_c1, rr_n2, rr_a2, rr_n2a2_ref, rr_c1a1;
                Vector rr_a1a2, dr, bb_c1a1, bb_a1a2, bb_a2n2;
                //NT p[4], Us[3][3];
                Vector mulpro;
                Vector tmp_val;
                unsigned i, j;
                K ak;
                for(i=0;i<6;i++)
                  len0[i] = b_len[i];
                for(i=0;i<7;i++)
                  b_ang0[i] = b_ang[i];
                for(i=0;i<2;i++)
                  t_ang0[i] = t_ang[i];
                rr_c1=Vector(0.,0.,0.);
                axis=Vector(1.,0.,0.);

                for(i=0;i<2;i++)
                 {
                   rr_a1=Vector(SBL::GT::Trigonometric_interval_kernel::Get_cosine()(b_ang0[3*i+1])*(len0[3*i]),SBL::GT::Trigonometric_interval_kernel::Get_sinus()(b_ang0[3*i+1])*(len0[3*i]),0.0e0);
                   rr_n2=Vector(len0[3*i+1],0.0e0,0.0e0);
                   rr_c1a1= rr_a1 - rr_c1;
                   rr_n2a2_ref=Vector(-SBL::GT::Trigonometric_interval_kernel::Get_cosine()((b_ang0[3*i+2]))*(len0[3*i+2]),
                           SBL::GT::Trigonometric_interval_kernel::Get_sinus()((b_ang0[3*i+2]))*(len0[3*i+2]),
                           0.0e0);
                   quaternion(axis,t_ang0[i]/four , p);
                   rotation_matrix(p, Us);
                   matmul(Us, rr_n2a2_ref, mulpro);
                   rr_a2 =  mulpro + rr_n2;
                   rr_a1a2 = rr_a2 - rr_a1;
                   dr = rr_a1a2;
                   len2 = dr*dr;
                   len1 = len2.sqrt(CGAL::Gmpfr::get_default_precision());
                   len_aa[i+1] = len1;

                     bb_c1a1 = rr_c1a1/len0[3*i];
                     bb_a1a2 = rr_a1a2/len1;
                     bb_a2n2 = (rr_n2 - rr_a2)/len0[3*i+2];

                     tmp_val = -bb_a1a2;
                   xi[i+1]=get_bond_angle(tmp_val, bb_a2n2);

                     tmp_val = -bb_c1a1;
                   eta[i]=get_bond_angle(bb_a1a2, tmp_val);
                   delta[i+1]=get_torsion_angle(bb_c1a1, bb_a1a2, bb_a2n2);
                   delta[i+1] = Pi - delta[i+1];
                 }

                a_min = b_ang[3] - (xi[1] + eta[1]);
                a_max = min_local((b_ang[3] + (xi[1] + eta[1])), pi_local);

                aa13_min_sqr = len_aa[1]*len_aa[1] + len_aa[2]*len_aa[2] - two*len_aa[1]*len_aa[2]*SBL::GT::Trigonometric_interval_kernel::Get_cosine()((a_min));
                aa13_max_sqr = len_aa[1]*len_aa[1] + len_aa[2]*len_aa[2] - two*len_aa[1]*len_aa[2]*SBL::GT::Trigonometric_interval_kernel::Get_cosine()((a_max));

                Vector ca1ca3(CA1,CA3);
                dr_sqr=ca1ca3*ca1ca3;
                len_aa[0]=dr_sqr.sqrt(CGAL::Gmpfr::get_default_precision());

                ca1n1=Vector(CA1,N1);
                len_na[0] = (ca1n1*ca1n1).sqrt(CGAL::Gmpfr::get_default_precision());
                len_na[1] = len0[2];
                len_na[2] = len0[5];
                Vector ca3c3(CA3,C3);
                len_ac[0] = len0[0];
                len_ac[1] = len0[3];
                len_ac[2] = (ca3c3*ca3c3).sqrt();

                Vector unit_ca1n1=ca1n1/len_na[0];
                Vector unit_ca3c3=ca3c3/len_ac[2];
                unit_ca1ca3=ca1ca3/len_aa[0];

                tmp_val = -unit_ca1n1;
                delta[3]=get_torsion_angle(tmp_val,unit_ca1ca3,unit_ca3c3);
                delta[0] = delta[3];


                tmp_val = -unit_ca1ca3;
                xi[0]=get_bond_angle(tmp_val,unit_ca1n1);
                eta[2]=get_bond_angle(unit_ca1ca3,unit_ca3c3);

                for(i=0;i<3;i++)
                 {
                   cos_delta[i+1] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()((delta[i+1]));
                   sin_delta[i+1] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((delta[i+1]));
                   cos_xi[i] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()((xi[i]));
                   sin_xi[i] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((xi[i]));
                   sin_xi[i] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((xi[i]));
                   cos_eta[i] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()((eta[i]));
                   cos_eta[i] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()((eta[i]));
                   sin_eta[i] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((eta[i]));
                   sin_eta[i] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((eta[i]));
                 }
                cos_delta[0] = cos_delta[3];
                sin_delta[0] = sin_delta[3];
                theta[0] = b_ang0[0];
                theta[1] = b_ang0[3];
                theta[2] = b_ang0[6];
                for(i=0;i<3;i++)
                  cos_theta[i] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()((theta[i]));
                cos_alpha[0] = -(len_aa[0].square(CGAL::Gmpfr::get_default_precision()) + len_aa[1].square(CGAL::Gmpfr::get_default_precision()) - len_aa[2].square(CGAL::Gmpfr::get_default_precision()))/(two*len_aa[0]*len_aa[1]);
                alpha[0] = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()((cos_alpha[0]));
                sin_alpha[0] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((alpha[0]));
                cos_alpha[1] = (len_aa[1].square(CGAL::Gmpfr::get_default_precision()) + len_aa[2].square(CGAL::Gmpfr::get_default_precision()) - len_aa[0].square(CGAL::Gmpfr::get_default_precision()))/(two*len_aa[1]*len_aa[2]);
                alpha[1] = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()((cos_alpha[1]));
                sin_alpha[1] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((alpha[1]));
                alpha[2] = Pi - alpha[0] + alpha[1];
                cos_alpha[2] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()((alpha[2]));
                sin_alpha[2] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((alpha[2]));


                NT A0, A1, A2, A3, A4, A21, A22, A31, A32, A41, A42;
                NT B0[3], B1[3], B2[3], B3[3], B4[3], B5[3], B6[3], B7[3], B8[3];
                NT u11[5][5], u12[5][5], u13[5][5], u31[5][5], u32[5][5], u33[5][5];
                NT um1[5][5], um2[5][5], um3[5][5], um4[5][5], um5[5][5], um6[5][5], q_tmp[5][5];
                int p1 [2], p3[2], p_um1[2], p_um2[2], p_um3[2], p_um4[2], p_um5[2], p_um6[2], p_Q[2];
                int p2, p4, p_f1, p_f2, p_f3, p_f4, p_f5, p_f6, p_f7, p_f8, p_f9;
                int p_f10, p_f11, p_f12, p_f13, p_f14, p_f15, p_f16, p_f17, p_f18;
                int p_f19, p_f20, p_f21, p_f22, p_f23, p_f24, p_f25, p_f26;
                int p_final;
                NT f1[17], f2[17], f3[17], f4[17], f5[17], f6[17], f7[17], f8[17], f9[17];
                NT f10[17], f11[17], f12[17], f13[17], f14[17], f15[17], f16[17], f17[17], f18[17];
                NT f19[17], f20[17], f21[17], f22[17], f23[17], f24[17], f25[17], f26[17];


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
          B1[i] = two*(A1 + A42);
          B2[i] = two*(A32 - A21);
          B3[i] = -four*A41;
          B4[i] = A0 + A22 - A31;
          B5[i] = A0 - A22 - A31;
          B6[i] = -two*(A21 + A32);
          B7[i] = two*(A1 - A42);
          B8[i] = A0 - A22 + A31;
         }
        /*
        std::vector<double> A000(12),AAAB0_d(3),AAAB1_d(3),AAAB2_d(3),AAAB3_d(3),AAAB4_d(3),AAAB5_d(3),AAAB6_d(3),AAAB7_d(3),AAAB8_d(3);
        A000[0]=mpfr_get_d(unit_ca1ca3[0].fr(),MPFR_RNDN);
        A000[1]=mpfr_get_d(unit_ca1ca3[1].fr(),MPFR_RNDN);
        A000[2]=mpfr_get_d(unit_ca1ca3[2].fr(),MPFR_RNDN);
        A000[3]=mpfr_get_d(unit_ca3c3[0].fr(),MPFR_RNDN);
        A000[4]=mpfr_get_d(unit_ca3c3[1].fr(),MPFR_RNDN);
        A000[5]=mpfr_get_d(unit_ca3c3[2].fr(),MPFR_RNDN);
        A000[6]=mpfr_get_d(ca3c3[0].fr(),MPFR_RNDN);
        A000[7]=mpfr_get_d(ca3c3[1].fr(),MPFR_RNDN);
        A000[8]=mpfr_get_d(ca3c3[2].fr(),MPFR_RNDN);
        A000[9]=mpfr_get_d(len_na[2].fr(),MPFR_RNDN);
        A000[10]=mpfr_get_d(A22.fr(),MPFR_RNDN);
        A000[11]=mpfr_get_d(A31.fr(),MPFR_RNDN);
        for(i=0;i<3;i++)
         {
        AAAB0_d[i] = mpfr_get_d(B0[i].fr(),MPFR_RNDN);
        AAAB1_d[i] = mpfr_get_d(B1[i].fr(),MPFR_RNDN);
        AAAB2_d[i] = mpfr_get_d(B2[i].fr(),MPFR_RNDN);
        AAAB3_d[i] = mpfr_get_d(B3[i].fr(),MPFR_RNDN);
        AAAB4_d[i] = mpfr_get_d(B4[i].fr(),MPFR_RNDN);
        AAAB5_d[i] = mpfr_get_d(B5[i].fr(),MPFR_RNDN);
        AAAB6_d[i] = mpfr_get_d(B6[i].fr(),MPFR_RNDN);
        AAAB7_d[i] = mpfr_get_d(B7[i].fr(),MPFR_RNDN);
        AAAB8_d[i] = mpfr_get_d(B8[i].fr(),MPFR_RNDN);
        }
        */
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
        poly_mul_sub1(R[1], R[1], R[0], R[2], p2, p2, p2, p2, f1, p_f1);
        poly_mul1(R[1], R[2], p2, p2, f2, p_f2);
        poly_mul_sub1(R[1], f1, R[0], f2, p2, p_f1, p2, p_f2, f3, p_f3);
        poly_mul1(R[2], f1, p2, p_f1, f4, p_f4);
        poly_mul_sub1(R[1], f3, R[0], f4, p2, p_f3, p2, p_f4, f5, p_f5);

        poly_mul_sub1(Q[1], R[1], Q[0], R[2], p4, p2, p4, p2, f6, p_f6);
        poly_mul_sub1(Q[2], f1, R[2], f6, p4, p_f1, p2, p_f6, f7, p_f7);
        poly_mul_sub1(Q[3], f3, R[2], f7, p4, p_f3, p2, p_f7, f8, p_f8);
        poly_mul_sub1(Q[4], f5, R[2], f8, p4, p_f5, p2, p_f8, f9, p_f9);

        poly_mul_sub1(Q[3], R[1], Q[4], R[0], p4, p2, p4, p2, f10, p_f10);
        poly_mul_sub1(Q[2], f1, R[0], f10, p4, p_f1, p2, p_f10, f11, p_f11);
        poly_mul_sub1(Q[1], f3, R[0], f11, p4, p_f3, p2, p_f11, f12, p_f12);

        poly_mul_sub1(Q[2], R[1], Q[1], R[2], p4, p2, p4, p2, f13, p_f13);
        poly_mul_sub1(Q[3], f1, R[2], f13, p4, p_f1, p2, p_f13, f14, p_f14);
        poly_mul_sub1(Q[3], R[1], Q[2], R[2], p4, p2, p4, p2, f15, p_f15);
        poly_mul_sub1(Q[4], f1, R[2], f15, p4, p_f1, p2, p_f15, f16, p_f16);
        poly_mul_sub1(Q[1], f14, Q[0], f16, p4, p_f14, p4, p_f16, f17, p_f17);

        poly_mul_sub1(Q[2], R[2], Q[3], R[1], p4, p2, p4, p2, f18, p_f18);
        poly_mul_sub1(Q[1], R[2], Q[3], R[0], p4, p2, p4, p2, f19, p_f19);
        poly_mul_sub1(Q[3], f19, Q[2], f18, p4, p_f19, p4, p_f18, f20, p_f20);
        poly_mul_sub1(Q[1], R[1], Q[2], R[0], p4, p2, p4, p2, f21, p_f21);
        poly_mul1(Q[4], f21, p4, p_f21, f22, p_f22);
        poly_sub1(f20, f22, p_f20, p_f22, f23, p_f23);
        poly_mul1(R[0], f23, p2, p_f23, f24, p_f24);
        poly_sub1(f17, f24, p_f17, p_f24, f25, p_f25);
        poly_mul_sub1(Q[4], f12, R[2], f25, p4, p_f12, p2, p_f25, f26, p_f26);
        NT poly_coeff[17];
        poly_mul_sub1(Q[0], f9, R[0], f26, p4, p_f9, p2, p_f26, poly_coeff, p_final);

        if (p_final != 16)
         {
          printf("Error. Degree of polynomial is not 16!\n");
          exit(1);
         }

        if (poly_coeff[16] < 0.0e0)
        {
            for(i=0;i<17;i++)
             poly_coeff[i] *= -one;
        }
        std::vector<double> poly_coeff_d(17);
        for(i=0;i<17;i++)
        {
         poly_coeff_d[i] = mpfr_get_d(poly_coeff[i].fr(),MPFR_RNDN);
        }
        typedef typename K::Coefficient Coeff;
        std::list<Coeff> Rationnal_coefs;
        for(unsigned index=0;index<17;index++)
        {
            Rationnal_coefs.push_back(Coeff(poly_coeff[index]));
        }
        p_Output=Polynomial(Rationnal_coefs.begin(),Rationnal_coefs.end());

        double A00=mpfr_get_d(unit_ca1ca3[0].fr(),MPFR_RNDN);
        A00=0;
    }








    template<class Kernel>
    void
    T_Polynomial_solver<Kernel>::operator()(Polynomial& p_Output,Roots& Roots)
    {

        K ak;
        typename K::Solve_1 solve = ak.solve_1_object();
        solve(p_Output,true, std::back_inserter(Roots));
    }


    template<class Kernel>
    void
    T_TLC_roots_to_coordinates<Kernel>::operator()(Roots& Roots,NT cos_alpha[3],NT sin_alpha[3],NT cos_xi[3],NT sin_xi[3],NT cos_eta[3],NT sin_eta[3],NT cos_delta[4],NT sin_delta[4],Vector unit_ca1ca3,NT len_ac[3],NT len_na[3],NT len_aa[3],Vector ca1n1,Point CA1,Point N1,Point C3,Point CA3,NT C2[3][3],NT C1[3][3],NT C0[3][3],NT Q[5][17],NT (&Us)[3][3],NT (&p)[4],NT R[3][17], std::vector<std::array<NT,27>> &Coordinates)
    {
        Vector ex, ey, ez, unit_ca1ca2, unit_ca3ca2, r_tmp;
          NT p_s[3][3], s1[3][3], s2[3][3], p_t[3][3], t1[3][3], t2[3][3];
          NT p_s_c[3][3], s1_s[3][3], s2_s[3][3], p_t_c[3][3], t1_s[3][3], t2_s[3][3];
          NT angle, sig1_init, half_tan[3];
          NT cos_tau[4], sin_tau[4], cos_sig[3], sin_sig[3], ht, tmp, sig1;
          NT r_s[3], r_t[3], r0[3], r_n[3][3], r_a[3][3], r_c[3][3];
          unsigned i_soln;
          NT a1c1, c1n2, n2a2, a2c2, c2n3, n3a3, a1a2, a2a3;
          Vector rr_a1c1, rr_c1n2, rr_n2a2, rr_a2c2, rr_c2n3, rr_n3a3, rr_a2a3;
          NT a3a1a2, a2a3a1, n1a1c1, n2a2c2, n3a3c3, a1c1n2a2, a2c2n3a3;
          NT tmp_value, ex_tmp[3];
          NT tmp_array[3], tmp_array1[3], tmp_array2[3], tmp_array3[3];
          Vector mat1, mat2, mat3, mat4, mat5;
          Vector mat11, mat22, mat33, mat44, mat55;
          Vector tmp_val;
          unsigned i,j;
          mpfr_t pi;
          mpfr_init2(pi, CGAL::Gmpfr::get_default_precision());
          mpfr_const_pi(pi,MPFR_RNDN);
          NT Pi(pi);
          NT two,one,three,four;
          mpfr_set_str(one.fr(),"1",10,MPFR_RNDN);
          mpfr_set_str(two.fr(),"2",10,MPFR_RNDN);
          mpfr_set_str(three.fr(),"3",10,MPFR_RNDN);
          mpfr_set_str(four.fr(),"4",10,MPFR_RNDN);

          if (Roots.size() == 0)
            return;

          ex = unit_ca1ca3;

          ez=CGAL::cross_product(ca1n1,ex);
          double A00=mpfr_get_d(ez[0].fr(),MPFR_RNDN);
          tmp_value = (ez*ez).sqrt(CGAL::Gmpfr::get_default_precision());
          ez = ez/tmp_value;
          ey=CGAL::cross_product(ez, ex);
          unit_ca1ca2 = -cos_alpha[0]*ex + sin_alpha[0]*ey;
          unit_ca3ca2 = cos_alpha[2]*ex + sin_alpha[2]*ey;
          for(i=0;i<3;i++)
           {
            p_s[0][i] = -ex[i];
            s1[0][i]  = ez[i];
            s2[0][i]  = ey[i];
            p_t[0][i] = unit_ca1ca2[i];
            t1[0][i]  = ez[i];
            t2[0][i]  = sin_alpha[0]*ex[i] + cos_alpha[0]*ey[i];
           }
          for(i=0;i<3;i++)
           {
            p_s[1][i] = -unit_ca1ca2[i];
            s1[1][i]  = -ez[i];
            s2[1][i]  = t2[0][i];
            p_t[1][i] = -unit_ca3ca2[i];
            t1[1][i]  = -ez[i];
            t2[1][i]  = sin_alpha[2]*ex[i] - cos_alpha[2]*ey[i];
           }
          for(i=0;i<3;i++)
           {
            p_s[2][i] = unit_ca3ca2[i];
            s2[2][i]  = t2[1][i];
            s1[2][i]  = ez[i];
            p_t[2][i] = ex[i];
            t1[2][i] =  ez[i];
            t2[2][i] = -ey[i];
           }
          for(i=0;i<3;i++)
            for(j=0;j<3;j++)
             {
              p_s_c[i][j] = p_s[i][j]*cos_xi[i];
              s1_s[i][j]  = s1[i][j]*sin_xi[i];
              s2_s[i][j]  = s2[i][j]*sin_xi[i];
              p_t_c[i][j] = p_t[i][j]*cos_eta[i];
              t1_s[i][j]  = t1[i][j]*sin_eta[i];
              t2_s[i][j]  = t2[i][j]*sin_eta[i];
             }

          for(i=0;i<3;i++)
            r_s[i] = (ca1n1[i]/len_na[0] - p_s_c[0][i])/sin_xi[0];
          r_tmp=Vector(r_s[0],r_s[1],r_s[2]);
          tmp_val=Vector(s1[0][0],s1[0][1],s1[0][2]);
          angle=SBL::CSB::T_tripeptide_loop_to_polynomial<K>::get_bond_angle(tmp_val, r_tmp);
          tmp_val=Vector(s2[0][0],s2[0][1],s2[0][2]);
          sig1_init = sign(angle, r_tmp*tmp_val);
          for(i=0;i<3;i++)
           {
            r_a[0][i] = CA1[i];
            r_a[1][i] = CA1[i] + len_aa[1]*unit_ca1ca2[i];
            r_a[2][i] = CA3[i];
            r0[i] = CA1[i];
           }
          Coordinates.resize(Roots.size());
          for(i_soln=0;i_soln<Roots.size();i_soln++)
           {
              double rts=Roots[i_soln].to_double();
              if(!Roots[i_soln].is_rational()){
                mpfr_set_q(half_tan[2].fr(),((Roots[i_soln].low()+Roots[i_soln].high())/2).mpq(),MPFR_RNDN);
              }
              else
                  mpfr_set_q(half_tan[2].fr(),Roots[i].rational().mpq(),MPFR_RNDN);
             half_tan[1] = calc_t2(half_tan[2],Q,R);
             half_tan[0] = calc_t1(half_tan[2], half_tan[1],C0,C1,C2);
             A00=mpfr_get_d(half_tan[0].fr(),MPFR_RNDN);
             double A000=mpfr_get_d(half_tan[1].fr(),MPFR_RNDN);
             double A0000=mpfr_get_d(half_tan[2].fr(),MPFR_RNDN);
             A00=0;
             for(i=1;i<=3;i++)
              {
               ht = half_tan[i-1];
               tmp = one + ht*ht;
               cos_tau[i] = (one - ht*ht)/tmp;
               sin_tau[i] = two*ht/tmp;
              }
             cos_tau[0] = cos_tau[3];
             sin_tau[0] = sin_tau[3];
             for(i=0;i<3;i++)
              {
               cos_sig[i] = cos_delta[i]*cos_tau[i] + sin_delta[i]*sin_tau[i];
               sin_sig[i] = sin_delta[i]*cos_tau[i] - cos_delta[i]*sin_tau[i];
              }
            for(i=0;i<3;i++)
              for(j=0;j<3;j++)
               {
                r_s[j] = p_s_c[i][j] + cos_sig[i]*s1_s[i][j] + sin_sig[i]*s2_s[i][j];
                r_t[j] = p_t_c[i][j] + cos_tau[i+1]*t1_s[i][j] + sin_tau[i+1]*t2_s[i][j];
                r_n[i][j] = r_s[j]*len_na[i] + r_a[i][j];
                r_c[i][j] = r_t[j]*len_ac[i] + r_a[i][j];
               }

             sig1 =  SBL::GT::Trigonometric_interval_kernel::Get_arc_tangent_2()(sin_sig[0], cos_sig[0]);
             ex_tmp[0] = -ex[0];
             double A0=mpfr_get_d(ex_tmp[0].fr(),MPFR_RNDN);
             A0=0;
             ex_tmp[1] = -ex[1];
             A0=mpfr_get_d(ex_tmp[1].fr(),MPFR_RNDN);
             A0=0;
             ex_tmp[2] = -ex[2];
             A0=mpfr_get_d(ex_tmp[2].fr(),MPFR_RNDN);
             A0=0;
             tmp_value = -(sig1-sig1_init)/four;
             tmp_val=Vector(ex_tmp[0],ex_tmp[1],ex_tmp[2]);
             quaternion(tmp_val, tmp_value, p);
             rotation_matrix(p, Us);
             NT v1[3],v2[3],v3[3],v4[3],v5[3];
             for(i=0;i<3;i++)
              {
               v1[i] = r_c[0][i]-r0[i];
               A0=mpfr_get_d(v1[i].fr(),MPFR_RNDN);
               A0=0;
               v2[i] = r_n[1][i]-r0[i];
               v3[i] = r_a[1][i]-r0[i];
               v4[i] = r_c[1][i]-r0[i];
               v5[i] = r_n[2][i]-r0[i];
              }
             mat11=Vector(v1[0],v1[1],v1[2]);
             mat22=Vector(v2[0],v2[1],v2[2]);
             mat33=Vector(v3[0],v3[1],v3[2]);
             mat44=Vector(v4[0],v4[1],v4[2]);
             mat55=Vector(v5[0],v5[1],v5[2]);
             matmul(Us,mat11,mat1);
             matmul(Us,mat22,mat2);
             matmul(Us,mat33,mat3);
             matmul(Us,mat44,mat4);
             matmul(Us,mat55,mat5);
             for(i=0;i<3;i++)
               Coordinates[i_soln][i] = N1[i];
             for(j=i,i=0;i<3;i++,j++)
               Coordinates[i_soln][j] = CA1[i];
             for(i=0;i<3;i++,j++){
               Coordinates[i_soln][j] = mat1[i] + r0[i];
               A0=mpfr_get_d(mat1[i].fr(),MPFR_RNDN);
               A0=mpfr_get_d(r0[i].fr(),MPFR_RNDN);
               A0=mpfr_get_d(Coordinates[i_soln][j].fr(),MPFR_RNDN);
               A0=0;
           }
             for(i=0;i<3;i++,j++){
               Coordinates[i_soln][j] = mat2[i] + r0[i];
             A0=mpfr_get_d(mat2[i].fr(),MPFR_RNDN);
             A0=mpfr_get_d(r0[i].fr(),MPFR_RNDN);
             A0=mpfr_get_d(Coordinates[i_soln][j].fr(),MPFR_RNDN);
             A0=0;
         }
             for(i=0;i<3;i++,j++)
             {
                 Coordinates[i_soln][j] = mat3[i] + r0[i];
                 A0=mpfr_get_d(mat3[i].fr(),MPFR_RNDN);
                 A0=mpfr_get_d(r0[i].fr(),MPFR_RNDN);
                 A0=mpfr_get_d(Coordinates[i_soln][j].fr(),MPFR_RNDN);
                 A0=0;
             }

             for(i=0;i<3;i++,j++)
             {
                 Coordinates[i_soln][j] = mat4[i] + r0[i];
                 A0=mpfr_get_d(mat4[i].fr(),MPFR_RNDN);
                 A0=mpfr_get_d(r0[i].fr(),MPFR_RNDN);
                 A0=mpfr_get_d(Coordinates[i_soln][j].fr(),MPFR_RNDN);
                 A0=0;
             }
             for(i=0;i<3;i++,j++)
               Coordinates[i_soln][j] = mat5[i] + r0[i];
             for(i=0;i<3;i++,j++)
               Coordinates[i_soln][j] = CA3[i];
             for(i=0;i<3;i++,j++)
               Coordinates[i_soln][j] = C3[i];
        }
    }


  }
}
