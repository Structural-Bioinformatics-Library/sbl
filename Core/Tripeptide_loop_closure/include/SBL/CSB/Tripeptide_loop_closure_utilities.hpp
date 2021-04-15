#ifndef _TRIPEPTIDE_LOOP_CLOSURE_UTILITIES_HPP_
#define _TRIPEPTIDE_LOOP_CLOSURE_UTILITIES_HPP_
#include <CGAL/Point_3.h>
#include <CGAL/Vector_3.h>
#define CGAL_USE_MPFI
#include <CGAL/Gmpfi.h>
#include <SBL/GT/Trigonometric_interval_kernel.hpp>
#include <CGAL/Cartesian.h>

#define min_local(a,b) ((a) < (b))? (a) : (b) // todo: std::min
#define max_local(a,b) ((a) > (b))? (a) : (b) // todo

// Classes
//i===============================================================================

// todo flesh out this class
template <class NT> 
class T_Tripeptide_constraints{

  protected:
  Point N1;
  Point CA1;
  Point CA3:
  Point C3;
  NT b_len[6];
  NT b_ang[7];
  NT t_ang[2];

  // todo: add anchors
};



    //Contants computed in step1,  reused in step 3 to produce the embedding
    struct constants{ //todo rename as Contants_for_embedding
        Vector unit_ca1ca3,ca1n1;
        NT C0[3][3], C1[3][3], C2[3][3];
        NT Q[5][17], R[3][17];
        NT p[4], Us[3][3];
        NT delta[4], xi[3], eta[3], alpha[3], theta[3];
        NT cos_alpha[3], sin_alpha[3], cos_theta[3];
        NT cos_delta[4], sin_delta[4];
        NT cos_xi[3], cos_eta[3], sin_xi[3], sin_eta[3];
        NT len_na[3], len_ac[3], len_aa[3];

    };


// Functions
//i===============================================================================

template <class NT>
class T_Tripeptide_loop_closure_utilities{
 public:
    typedef CGAL::Point_3<CGAL::Cartesian<CGAL::Gmpfr>> Point;
    typedef CGAL::Vector_3<CGAL::Cartesian<CGAL::Gmpfr>> Vector;

// todo : group functions with ??? criteria
  public://matrix related methods
    static void quaternion(Vector axis, NT quarter_ang, NT (&p)[4]);
    static void rotation_matrix(NT q[], NT (&U)[3][3]);
    static void matmul(NT ma[3][3], Vector mb, Vector &mc);
    static void poly_mul1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3);
    static void poly_sub1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3);
    static void poly_mul_sub1(NT u1[17], NT u2[17], NT u3[17], NT u4[17], int p1, int p2, int p3, int p4, NT (&u5)[17], int &p5);
    static void poly_mul_sub2(NT u1[5][5], NT u2[5][5], NT u3[5][5], NT u4[5][5], int p1[2], int p2[2], int p3[2], int p4[2], NT (&u5)[5][5], int (&p5)[2]);
    static void poly_mul2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2]);
    static void poly_sub2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2]);


    static NT calc_t1(NT t0, NT t2,NT C0[3][3],NT C1[3][3],NT C2[3][3]);
    static NT calc_t2(NT t0,NT Q[5][17],NT R[3][17]);
    static NT sign(NT a, NT b);

  //angle computation from vectors
    static NT get_bond_angle(Vector b1,Vector b2);
    static NT get_torsion_angle(Vector b1,Vector b2,Vector b3);


};

template <class NT>
NT T_Tripeptide_loop_closure_utilities<NT>::calc_t1(NT t0, NT t2,NT C0[3][3],NT C1[3][3],NT C2[3][3])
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
NT T_Tripeptide_loop_closure_utilities<NT>::calc_t2(NT t0,NT Q[5][17],NT R[3][17])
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
void T_Tripeptide_loop_closure_utilities<NT>::poly_mul_sub2(NT u1[5][5], NT u2[5][5], NT u3[5][5], NT u4[5][5], int p1[2], int p2[2], int p3[2], int p4[2], NT (&u5)[5][5], int (&p5)[2])
 {
  NT d1[5][5], d2[5][5];
  int pd1[2], pd2[2];
  poly_mul2(u1, u2, p1, p2, d1, pd1);
  poly_mul2(u3, u4, p3, p4, d2, pd2);
  poly_sub2(d1, d2, pd1, pd2, u5, p5);
 }
template <class NT>
void T_Tripeptide_loop_closure_utilities<NT>::poly_mul2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2])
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
template <class NT>
void T_Tripeptide_loop_closure_utilities<NT>::poly_sub2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2])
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
template <class NT>
void T_Tripeptide_loop_closure_utilities<NT>::poly_mul_sub1(NT u1[17], NT u2[17], NT u3[17], NT u4[17], int p1, int p2, int p3, int p4, NT (&u5)[17], int &p5)
 {
  NT d1[17], d2[17];
  int pd1, pd2;

  poly_mul1(u1, u2, p1, p2, d1, pd1);
  poly_mul1(u3, u4, p3, p4, d2, pd2);
  poly_sub1(d1, d2, pd1, pd2, u5, p5);

 }
template <class NT>
void T_Tripeptide_loop_closure_utilities<NT>::poly_sub1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3)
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
template <class NT>
void T_Tripeptide_loop_closure_utilities<NT>::poly_mul1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3)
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

template <class NT>
void T_Tripeptide_loop_closure_utilities<NT>::rotation_matrix(NT q[4], NT (&U)[3][3])
 {
  NT q0,q1,q2,q3,b0,b1,b2,b3,q00,q01,q02,q03,q11,q12,q13,q22,q23,q33;
  NT one,two;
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
template <class NT>
void T_Tripeptide_loop_closure_utilities<NT>::quaternion(Vector axis, NT quarter_ang, NT (&p)[4])
 {
  NT tan_w, tan_sqr, tan1, cosine, sine;

  tan_w = SBL::GT::Trigonometric_interval_kernel::Get_tangent()(quarter_ang);
  tan_sqr = tan_w * tan_w;
  tan1 = CGAL::Gmpfr(1.0e0) + tan_sqr;
  cosine = (CGAL::Gmpfr(1.0e0)- tan_sqr)/tan1;
  sine = CGAL::Gmpfr(2.0e0)*tan_w/tan1;
  p[0] = cosine;
  p[1] = axis.x() * sine;
  p[2] = axis.y() * sine;
  p[3] = axis.z() * sine;
 }
template <class NT>
void T_Tripeptide_loop_closure_utilities<NT>::matmul(NT ma[3][3], Vector mb, Vector &mc)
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
template <class NT>
NT T_Tripeptide_loop_closure_utilities<NT>::sign(NT a, NT b)
 {
  if (b>=0.)
    return a.abs();
  else
    return -a.abs();
 }

template <class NT>
NT T_Tripeptide_loop_closure_utilities<NT>::get_bond_angle(Vector b1,Vector b2)
{
    NT one;
    mpfr_set_str(one.fr(),"1",10,MPFR_RNDN);
    NT arg;
    arg=b1*b2;
    arg=sign(min_local(arg.abs(),1.0),arg);
//todo rename and make function
    NT angle=SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(arg);
    return angle;
}
template <class NT>
NT T_Tripeptide_loop_closure_utilities<NT>::get_torsion_angle(Vector b1,Vector b2,Vector b3)
{
    NT one,two;
    mpfr_set_str(one.fr(),"1",10,MPFR_RNDN);
    mpfr_set_str(two.fr(),"2",10,MPFR_RNDN);
    Vector u,v,s;
    NT arg;
    u=CGAL::cross_product(b1,b2);
    v=CGAL::cross_product(b2,b3);
    s=CGAL::cross_product(b3,b1);
    arg=u*v/((u*u)*(v*v)).sqrt(CGAL::Gmpfr::get_default_precision());
    arg=sign(min_local(arg.abs(),one),arg);
    CGAL::Gmpfi test=SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(arg);
    NT angle=sign((test.inf()+test.sup())/two,s*b2);
    return angle;
}


// todo Add utilities for PDB

#endif

