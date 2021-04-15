#ifndef _TRIPEPTIDE_LOOP_CLOSURE_UTILITIES_HPP_
#define _TRIPEPTIDE_LOOP_CLOSURE_UTILITIES_HPP_

template <class NT>
class T_Tripeptide_loop_closure_utilities{
 public:

// todo : group functions with ??? criteria
  public:
template<class Vector,class NT> void quaternion(Vector axis, NT quarter_ang, NT (&p)[4]);
template<class NT> void rotation_matrix(NT q[], NT (&U)[3][3]);
template<class NT,class Vector> void matmul(NT ma[3][3], Vector mb, Vector &mc);
template<class NT> void poly_mul1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3);
template<class NT> void poly_sub1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3);
template<class NT> void poly_mul_sub1(NT u1[17], NT u2[17], NT u3[17], NT u4[17], int p1, int p2, int p3, int p4, NT (&u5)[17], int &p5);
template<class NT> void poly_mul_sub2(NT u1[5][5], NT u2[5][5], NT u3[5][5], NT u4[5][5], int p1[2], int p2[2], int p3[2], int p4[2], NT (&u5)[5][5], int (&p5)[2]);
template<class NT> void poly_mul2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2]);
template<class NT> void poly_sub2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2]);

  class Angle_computation_GMPFR
  {
  public:
      typedef CGAL::Gmpfr NT;
      typedef CGAL::Point_3<CGAL::Cartesian<CGAL::Gmpfr>> Point;
      typedef CGAL::Vector_3<CGAL::Cartesian<CGAL::Gmpfr>> Vector;

      static NT get_bond_angle(Vector b1,Vector b2);
      static NT get_torsion_angle(Vector b1,Vector b2,Vector b3);
  };


};



TLCU::

#endif

