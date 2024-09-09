
#ifndef _TRIPEPTIDE_LOOP_CLOSURE_HPP_
#define _TRIPEPTIDE_LOOP_CLOSURE_HPP_

#include <CGAL/Algebraic_kernel_d_1.h>
#include <CGAL/Point_3.h>
#include <CGAL/Vector_3.h>
#include <CGAL/number_utils.h>
#include <CGAL/Kernel/global_functions_3.h>
#include <CGAL/Cartesian.h>
#include <CGAL/Sqrt_extension.h>
#include <cmath>
#define CGAL_USE_MPFI
#include <CGAL/Gmpfi.h>
#include <SBL/GT/Trigonometric_interval_kernel.hpp>

#include <SBL/CSB/Tripeptide_loop_closure_utilities.hpp>
#include <SBL/CSB/Molecular_coordinates_utilities.hpp>

/*
// Step 1: compute the coefficients of the TLC polynomial  from the constraints
In: Tripeptide_constraints
Out: Polynomial

// Step 2: find the real roots of the TLC polynomial
In: Polynomial
Out: container of roots (whatever NT this is, ie ANT)

// Step 3: convert roots into embeddings
In: container of roots + constants + anchors
Out: container for the 2+5+2 moving points  represented by 9x3 coordinates

*/
/** \file Tripeptide_loop_closure.hpp
    \brief Contains all the classes necessary to get the embedding of all solutions respecting given gistraints in a Tripeptide loop closure.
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

  template<class Algebraic_Kernel=CGAL::Algebraic_kernel_d_1<CGAL::Gmpq>>   class T_Tripeptide_loop_closure;
  template<class Algebraic_Kernel=CGAL::Algebraic_kernel_d_1<CGAL::Gmpq>>   class T_Tripeptide_constraints_to_polynomial;
  template<class Algebraic_Kernel=CGAL::Algebraic_kernel_d_1<CGAL::Gmpq>>   class T_Polynomial_solver_interface;
  template<class Algebraic_Kernel=CGAL::Algebraic_kernel_d_1<CGAL::Gmpq>>   class T_TLC_polynomial_roots_to_embedings;


/**
\sbl_add_package_main_class{Tripeptide_loop_closure, T_Tripeptide_loop_closure,Computes the backbone coordinates of solutions to the Tripeptide loop closure with only phi and psi bond angles changing in internal coordinates.,
    \details Computes the backbone coordinates of solutions to the Tripeptide loop closure with only phi and psi bond angles changing in internal coordinates.
    \tparam CGAL Algebraic kernel used to specify the number types on polynomial object type used for the solver
}
*/
  template<class Algebraic_Kernel>   class T_Tripeptide_loop_closure
  {
  public:
      typedef  CGAL::Gmpfr NT;
      typedef T_Tripeptide_constraints<NT> Tripeptide_constraints;
      typedef Algebraic_Kernel  AK;
      typedef T_Tripeptide_constraints_to_polynomial<AK> Self;
      typedef typename AK::Polynomial_1 Polynomial;
      typedef typename AK::Algebraic_real_1 Real;
      typedef CGAL::Point_3<CGAL::Cartesian<NT>> Point; 
      typedef CGAL::Vector_3<CGAL::Cartesian<NT>> Vector;
      typedef std::vector<Real> Roots;
    typedef std::vector<std::array<NT,27>> Solutions_embeddings;
    
      //! \name Attributes
      //! @{
private:
      Contants_for_embedding<NT> m_Contants_for_embedding;
      Roots m_roots;
      Polynomial m_poly;
      //! @}


      //! \name Modifiers
      //! @{
public:
      //! \fn void operator()(const Tripeptide_constraints& tlc_constraints,Solutions_embeddings &Coordinates,unsigned verbose=0, std::ostream& out=std::cout)
      //! \brief Create a polypeptide chain in this protein
      //! \param tlc_constraints constraints in the internal coordinates and anchors of the loop closure
      //! \param Coordinates container for the cartesian embedding output
      //! \param verbose level for printout
      //! \param out printout location
      void operator()(const Tripeptide_constraints& tlc_constraints,
		      Solutions_embeddings &Coordinates,unsigned verbose=0, std::ostream& out=std::cout);
      //! @}

  };

  template<class Algebraic_Kernel>  void
  T_Tripeptide_loop_closure<Algebraic_Kernel>::
  operator()(const Tripeptide_constraints& tlc_constraints,
             Solutions_embeddings &Coordinates,unsigned verbose, std::ostream& out)
  {
    m_roots=Roots(0);
    m_roots.reserve(16);
    m_poly=Polynomial();
    m_Contants_for_embedding=Contants_for_embedding<NT>();
    T_Tripeptide_constraints_to_polynomial<AK> get_poly;
    get_poly(tlc_constraints, m_poly,m_Contants_for_embedding);
    if (verbose>0)
        out<<m_poly<<std::endl;
    T_Polynomial_solver_interface<AK> s;
    s(m_poly,m_roots);
    T_TLC_polynomial_roots_to_embedings<AK> get_ccs;
    get_ccs(tlc_constraints.get_anchors_const(),m_Contants_for_embedding,m_roots,Coordinates);
    if (verbose>0)
        for(unsigned i=0;i<Coordinates.size();i++)
        {
            for(unsigned j=0;j<Coordinates[i].size();j++)
                out<<Coordinates[i][j]<<" ";
            out<<std::endl;
        }

  }

/**
\sbl_add_package_main_class{Tripeptide_loop_closure, T_Tripeptide_constraints_to_polynomial,Converts the Tripeptide contraints given to a 16th degree polynomial.,
    \details Converts the Tripeptide contraints given to a 16th degree polynomial.
    \tparam CGAL Algebraic kernel used to specify the number types on polynomial object type used for the solver
}
*/
  template<class Algebraic_Kernel>
  class T_Tripeptide_constraints_to_polynomial
  {
  public:
      typedef Algebraic_Kernel  AK;
      typedef T_Tripeptide_constraints_to_polynomial<AK> self;
      typedef typename AK::Polynomial_1 Polynomial;
      typedef typename AK::Algebraic_real_1 Real;
      typedef  CGAL::Gmpfr NT;
      typedef Molecular_coordinates_utilities MCU;
      typedef CGAL::Point_3<CGAL::Cartesian<NT>> Point;
      typedef CGAL::Vector_3<CGAL::Cartesian<NT>> Vector;
      //! \name Modifiers
      //! @{
      void poly_mul1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3);
      void poly_sub1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3);
      void poly_mul_sub1(NT u1[17], NT u2[17], NT u3[17], NT u4[17], int p1, int p2, int p3, int p4, NT (&u5)[17], int &p5);
      void poly_mul_sub2(NT u1[5][5], NT u2[5][5], NT u3[5][5], NT u4[5][5], int p1[2], int p2[2], int p3[2], int p4[2], NT (&u5)[5][5], int (&p5)[2]);
      void poly_mul2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2]);
      void poly_sub2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2]);
      //! \fn void operator()(const T_Tripeptide_constraints<NT>& tlc_constraints,Polynomial& p_Output,Contants_for_embedding<NT>& Cnsts)
      //! \brief Create a polypeptide chain in this protein
      //! \param tlc_constraints constraints in the internal coordinates and anchors of the loop closure
      //! \param p_Output Algebraic polynomial object from CGAL
      //! \param Cnsts Constants used to embedd the solution once the roots of the polynomial are found
      void operator()(const T_Tripeptide_constraints<NT>& tlc_constraints,Polynomial& p_Output,Contants_for_embedding<NT>& Cnsts);
      //! @}
  };

/**
\sbl_add_package_main_class{Tripeptide_loop_closure, T_Polynomial_solver_interface,Interface to the CGAL polynomial solver using Algebraic Number types.,
    \details Interface to the CGAL polynomial solver using Algebraic Number types.
    \tparam CGAL Algebraic kernel used to specify the number types on polynomial object type used for the solver
}
*/
    template<class Algebraic_Kernel>
    class T_Polynomial_solver_interface
    {
    public:
        typedef Algebraic_Kernel  AK;
        typedef T_Polynomial_solver_interface<AK> self;
        typedef typename AK::Polynomial_1 Polynomial;
        typedef typename AK::Algebraic_real_1 Real;
        typedef typename AK::Polynomial_1::NT NT;
        typedef CGAL::Point_3<CGAL::Cartesian<NT>> Point;
        typedef CGAL::Vector_3<CGAL::Cartesian<NT>> Vector;
        typedef std::vector<Real> Roots;

        //! \name Modifiers
        //! @{
        //! \fn void operator()(Polynomial& p,Roots &roots)
        //! \brief Polynomial sovler interface of CGAL
        //! \param p Algebraic polynomial object from CGAL
        //! \param roots Roots container for the solver
        void operator()(Polynomial& p,Roots& roots);
        //! @}
    };

/**
\sbl_add_package_main_class{Tripeptide_loop_closure, T_TLC_polynomial_roots_to_embedings,Converts polynomial roots to embeddings using values defined in T_Tripeptide_constraints_to_polynomial.,
    \details Converts polynomial roots to embeddings using values defined in T_Tripeptide_constraints_to_polynomial.
    \tparam CGAL Algebraic kernel used to specify the number types on polynomial object type used for the solver
}
*/
    template<class Algebraic_Kernel>
    class T_TLC_polynomial_roots_to_embedings
    {
    public:
        typedef Algebraic_Kernel  AK;
        typedef T_Tripeptide_constraints_to_polynomial<AK> self;
        typedef typename AK::Polynomial_1 Polynomial;
        typedef typename AK::Algebraic_real_1 Real;
        typedef  CGAL::Gmpfr NT;
        typedef Molecular_coordinates_utilities MCU;
        typedef CGAL::Point_3<CGAL::Cartesian<NT>> Point;
        typedef CGAL::Vector_3<CGAL::Cartesian<NT>> Vector;
        typedef std::vector<Real> Roots;
        typedef std::vector<std::array<NT,27>> Solutions_embeddings;

        //! \name Modifiers
        //! @{
        void quaternion(Vector axis, NT quarter_ang, NT (&Quaternion)[4]);
        void rotation_matrix(NT Quaternion[4], NT (&Rotation)[3][3]);
        void matmul(NT ma[3][3], Vector mb, Vector &mc);
        NT calc_t1(NT t0, NT t2,NT C0[3][3],NT C1[3][3],NT C2[3][3]);
        NT calc_t2(NT t0,NT Q[5][17],NT R[3][17]);
        //! \fn void operator()(const T_Tripeptide_anchors<NT> Anchors,Contants_for_embedding<NT>& Cnsts,Roots& rts,Solutions_embeddings &Coordinates)
        //! \brief Anchors sovler interface of CGAL
        //! \tparam Number Type
        //! \param Anchors Tripeptide anchors
        //! \param Cnsts Constants used to embedd the solution
        //! \param rts Roots container to be turned into embeddings
        //! \param Coordinates container for the cartesian embedding output
        void operator()(const T_Tripeptide_anchors<NT> Anchors,Contants_for_embedding<NT>& Cnsts,Roots& rts,Solutions_embeddings &Coordinates);
        //! @}
    };
    template<class Algebraic_Kernel>
    void
    T_Polynomial_solver_interface<Algebraic_Kernel>::operator()(Polynomial& p,Roots &roots)
    {
        AK ak;
        typename AK::Solve_1 solve = ak.solve_1_object();
        solve(p,true, std::back_inserter(roots));
    }

    template<class Algebraic_Kernel>
    void
    T_Tripeptide_constraints_to_polynomial<Algebraic_Kernel>::operator()(const T_Tripeptide_constraints<NT>& tlc_constraints,Polynomial& p_Output,Contants_for_embedding<NT>& Cnsts)
    {

        mpfr_t pi;
        mpfr_init2(pi, CGAL::Gmpfr::get_default_precision());
        mpfr_const_pi(pi,MPFR_RNDN);
        CGAL::Gmpfr Pi(pi);
        Polynomial p16;
        NT len1, len2, a_min, a_max;
        Point CAi_tmp(0,0,0),Ci_tmp,Ni_plus_1_tmp,CAi_plus_1_tmp;
        Vector CAi_CAi_plus_1,zhati,rhat_tau_i,r_hat_sigma_i;
        NT one,two,four;
        mpfr_set_str(one.fr(),"1",10,MPFR_RNDN);
        mpfr_set_str(two.fr(),"2",10,MPFR_RNDN);
        mpfr_set_str(four.fr(),"4",10,MPFR_RNDN);
        unsigned i, j;
        Vector ca1ca3(tlc_constraints.get_anchors_const().get_CA1_const(),tlc_constraints.get_anchors_const().get_CA3_const());
        Cnsts.length_CACA[0]=ca1ca3.squared_length().sqrt(CGAL::Gmpfr::get_default_precision());
        Cnsts.ca1n1=Vector(tlc_constraints.get_anchors_const().get_CA1_const(),tlc_constraints.get_anchors_const().get_N1_const());
        Cnsts.length_NCA[0] = (Cnsts.ca1n1*Cnsts.ca1n1).sqrt(CGAL::Gmpfr::get_default_precision());
        Vector ca3c3(tlc_constraints.get_anchors_const().get_CA3_const(),tlc_constraints.get_anchors_const().get_C3_const());
        Cnsts.length_CAC[2] = (ca3c3*ca3c3).sqrt(CGAL::Gmpfr::get_default_precision());
        Cnsts.length_CAC[0] = tlc_constraints.get_bond_length_const()[0];
        Cnsts.length_NCA[1] = tlc_constraints.get_bond_length_const()[2];
        Cnsts.length_NCA[2] = tlc_constraints.get_bond_length_const()[5];
        Cnsts.length_CAC[1] = tlc_constraints.get_bond_length_const()[3];
        Cnsts.theta[0] = tlc_constraints.get_bond_angle_const()[0];
        Cnsts.theta[1] = tlc_constraints.get_bond_angle_const()[3];
        Cnsts.theta[2] = tlc_constraints.get_bond_angle_const()[6];
        Vector unit_ca1n1=Cnsts.ca1n1/Cnsts.length_NCA[0];
        Vector unit_ca3c3=ca3c3/Cnsts.length_CAC[2];
        Cnsts.unit_ca1ca3=ca1ca3/Cnsts.length_CACA[0];
        Cnsts.delta[0] = MCU::get_torsion_angle(-unit_ca1n1,Cnsts.unit_ca1ca3,unit_ca3c3);
        Cnsts.xi[0]=MCU::get_bond_angle(-Cnsts.unit_ca1ca3,unit_ca1n1);
        Cnsts.eta[2]=MCU::get_bond_angle(Cnsts.unit_ca1ca3,unit_ca3c3);
        for(i=0;i<2;i++)
         {
            Ci_tmp=Point(0,0,tlc_constraints.get_bond_length_const()[i*3]);
            Ni_plus_1_tmp=Point(0,SBL::GT::Trigonometric_interval_kernel::Get_sinus()(tlc_constraints.get_bond_angle_const()[i*3+1])*tlc_constraints.get_bond_length_const()[i*3+1],tlc_constraints.get_bond_length_const()[i*3]-SBL::GT::Trigonometric_interval_kernel::Get_cosine()(tlc_constraints.get_bond_angle_const()[i*3+1])*tlc_constraints.get_bond_length_const()[i*3+1]);

           MCU::set_coordinates_n(tlc_constraints.get_bond_length_const()[i*3+2],tlc_constraints.get_bond_angle_const()[i*3+2],tlc_constraints.get_torsion_angle_const()[i],CAi_tmp,Ci_tmp,Ni_plus_1_tmp,CAi_plus_1_tmp);
           //MCU::rotation_matrix(Quaternion, Rotation);
           CAi_CAi_plus_1 = CAi_plus_1_tmp - CAi_tmp;
           Cnsts.length_CACA[i+1] = CAi_CAi_plus_1.squared_length().sqrt();

             rhat_tau_i = (CAi_tmp-Ci_tmp)/tlc_constraints.get_bond_length_const()[3*i];
             zhati = CAi_CAi_plus_1/Cnsts.length_CACA[i+1];
             r_hat_sigma_i = (Ni_plus_1_tmp-CAi_plus_1_tmp)/tlc_constraints.get_bond_length_const()[3*i+2];

           Cnsts.xi[i+1]=MCU::get_bond_angle(-zhati, r_hat_sigma_i);

           Cnsts.eta[i]=MCU::get_bond_angle(zhati, -rhat_tau_i);
           Cnsts.delta[i+1]=MCU::get_torsion_angle(rhat_tau_i, zhati, r_hat_sigma_i);
           Cnsts.delta[i+1] = Pi - Cnsts.delta[i+1];
         }


        for(i=0;i<3;i++)
         {
            Cnsts.cos_eta[i] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()((Cnsts.eta[i]));
            Cnsts.sin_eta[i] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((Cnsts.eta[i]));
           Cnsts.cos_xi[i] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()((Cnsts.xi[i]));
           Cnsts.sin_xi[i] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((Cnsts.xi[i]));
           Cnsts.cos_delta[(i+1)%3] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()((Cnsts.delta[(i+1)%3]));
           Cnsts.sin_delta[(i+1)%3] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((Cnsts.delta[(i+1)%3]));
           Cnsts.cos_theta[i] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()((Cnsts.theta[i]));
         }

        Cnsts.cos_alpha[0] = -(Cnsts.length_CACA[0].square(CGAL::Gmpfr::get_default_precision()) + Cnsts.length_CACA[1].square(CGAL::Gmpfr::get_default_precision()) - Cnsts.length_CACA[2].square(CGAL::Gmpfr::get_default_precision()))/(two*Cnsts.length_CACA[0]*Cnsts.length_CACA[1]);
        Cnsts.alpha[0] = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(Cnsts.cos_alpha[0]);
        Cnsts.sin_alpha[0] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(Cnsts.alpha[0]);
        Cnsts.cos_alpha[1] = (CGAL::ipower(Cnsts.length_CACA[1],2) + CGAL::ipower(Cnsts.length_CACA[2],2) - CGAL::ipower(Cnsts.length_CACA[0],2))/(two*Cnsts.length_CACA[1]*Cnsts.length_CACA[2]);
        Cnsts.alpha[1] = SBL::GT::Trigonometric_interval_kernel::Get_arc_cosinus()(Cnsts.cos_alpha[1]);
        Cnsts.sin_alpha[1] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(Cnsts.alpha[1]);
        Cnsts.alpha[2] = Pi - Cnsts.alpha[0] + Cnsts.alpha[1];
        Cnsts.cos_alpha[2] = SBL::GT::Trigonometric_interval_kernel::Get_cosine()((Cnsts.alpha[2]));
        Cnsts.sin_alpha[2] = SBL::GT::Trigonometric_interval_kernel::Get_sinus()((Cnsts.alpha[2]));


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
          A0 = Cnsts.cos_alpha[i]*Cnsts.cos_xi[i]*Cnsts.cos_eta[i] - Cnsts.cos_theta[i];
          A1 = -Cnsts.sin_alpha[i]*Cnsts.cos_xi[i]*Cnsts.sin_eta[i];
          A2 = Cnsts.sin_alpha[i]*Cnsts.sin_xi[i]*Cnsts.cos_eta[i];
          A3 = Cnsts.sin_xi[i]*Cnsts.sin_eta[i];
          A4 = A3*Cnsts.cos_alpha[i];
          j = i;
          A21 = A2*Cnsts.cos_delta[j];
          A22 = A2*Cnsts.sin_delta[j];
          A31 = A3*Cnsts.cos_delta[j];
          A32 = A3*Cnsts.sin_delta[j];
          A41 = A4*Cnsts.cos_delta[j];
          A42 = A4*Cnsts.sin_delta[j];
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
        i = 0;
        Cnsts.C0[i][0] = B0[i];
        Cnsts.C0[i][1] = B2[i];
        Cnsts.C0[i][2] = B5[i];
        Cnsts.C1[i][0] = B1[i];
        Cnsts.C1[i][1] = B3[i];
        Cnsts.C1[i][2] = B7[i];
        Cnsts.C2[i][0] = B4[i];
        Cnsts.C2[i][1] = B6[i];
        Cnsts.C2[i][2] = B8[i];
        for(i=1;i<3;i++)
         {
          Cnsts.C0[i][0] = B0[i];
          Cnsts.C0[i][1] = B1[i];
          Cnsts.C0[i][2] = B4[i];
          Cnsts.C1[i][0] = B2[i];
          Cnsts.C1[i][1] = B3[i];
          Cnsts.C1[i][2] = B6[i];
          Cnsts.C2[i][0] = B5[i];
          Cnsts.C2[i][1] = B7[i];
          Cnsts.C2[i][2] = B8[i];
         }

        for(i=0;i<3;i++)
         {
           u11[0][i] = Cnsts.C0[0][i];
           u12[0][i] = Cnsts.C1[0][i];
           u13[0][i] = Cnsts.C2[0][i];
           u31[i][0] = Cnsts.C0[1][i];
           u32[i][0] = Cnsts.C1[1][i];
           u33[i][0] = Cnsts.C2[1][i];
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
            Cnsts.Q[i][j] = q_tmp[i][j];


        for(i=0;i<3;i++)
          for(j=0;j<17;j++)
            Cnsts.R[i][j] = 0.;
        for(i=0;i<3;i++)
         {
          Cnsts.R[0][i] = Cnsts.C0[2][i];
          Cnsts.R[1][i] = Cnsts.C1[2][i];
          Cnsts.R[2][i] = Cnsts.C2[2][i];
         }
        p2 = 2;
        p4 = 4;
        poly_mul_sub1(Cnsts.R[1], Cnsts.R[1], Cnsts.R[0], Cnsts.R[2], p2, p2, p2, p2, f1, p_f1);
        poly_mul1(Cnsts.R[1], Cnsts.R[2], p2, p2, f2, p_f2);
        poly_mul_sub1(Cnsts.R[1], f1, Cnsts.R[0], f2, p2, p_f1, p2, p_f2, f3, p_f3);
        poly_mul1(Cnsts.R[2], f1, p2, p_f1, f4, p_f4);
        poly_mul_sub1(Cnsts.R[1], f3, Cnsts.R[0], f4, p2, p_f3, p2, p_f4, f5, p_f5);

        poly_mul_sub1(Cnsts.Q[1], Cnsts.R[1], Cnsts.Q[0], Cnsts.R[2], p4, p2, p4, p2, f6, p_f6);
        poly_mul_sub1(Cnsts.Q[2], f1, Cnsts.R[2], f6, p4, p_f1, p2, p_f6, f7, p_f7);
        poly_mul_sub1(Cnsts.Q[3], f3, Cnsts.R[2], f7, p4, p_f3, p2, p_f7, f8, p_f8);
        poly_mul_sub1(Cnsts.Q[4], f5, Cnsts.R[2], f8, p4, p_f5, p2, p_f8, f9, p_f9);

        poly_mul_sub1(Cnsts.Q[3], Cnsts.R[1], Cnsts.Q[4], Cnsts.R[0], p4, p2, p4, p2, f10, p_f10);
        poly_mul_sub1(Cnsts.Q[2], f1, Cnsts.R[0], f10, p4, p_f1, p2, p_f10, f11, p_f11);
        poly_mul_sub1(Cnsts.Q[1], f3, Cnsts.R[0], f11, p4, p_f3, p2, p_f11, f12, p_f12);

        poly_mul_sub1(Cnsts.Q[2], Cnsts.R[1], Cnsts.Q[1], Cnsts.R[2], p4, p2, p4, p2, f13, p_f13);
        poly_mul_sub1(Cnsts.Q[3], f1, Cnsts.R[2], f13, p4, p_f1, p2, p_f13, f14, p_f14);
        poly_mul_sub1(Cnsts.Q[3], Cnsts.R[1], Cnsts.Q[2], Cnsts.R[2], p4, p2, p4, p2, f15, p_f15);
        poly_mul_sub1(Cnsts.Q[4], f1, Cnsts.R[2], f15, p4, p_f1, p2, p_f15, f16, p_f16);
        poly_mul_sub1(Cnsts.Q[1], f14, Cnsts.Q[0], f16, p4, p_f14, p4, p_f16, f17, p_f17);

        poly_mul_sub1(Cnsts.Q[2], Cnsts.R[2], Cnsts.Q[3], Cnsts.R[1], p4, p2, p4, p2, f18, p_f18);
        poly_mul_sub1(Cnsts.Q[1], Cnsts.R[2], Cnsts.Q[3], Cnsts.R[0], p4, p2, p4, p2, f19, p_f19);
        poly_mul_sub1(Cnsts.Q[3], f19, Cnsts.Q[2], f18, p4, p_f19, p4, p_f18, f20, p_f20);
        poly_mul_sub1(Cnsts.Q[1], Cnsts.R[1], Cnsts.Q[2], Cnsts.R[0], p4, p2, p4, p2, f21, p_f21);
        poly_mul1(Cnsts.Q[4], f21, p4, p_f21, f22, p_f22);
        poly_sub1(f20, f22, p_f20, p_f22, f23, p_f23);
        poly_mul1(Cnsts.R[0], f23, p2, p_f23, f24, p_f24);
        poly_sub1(f17, f24, p_f17, p_f24, f25, p_f25);
        poly_mul_sub1(Cnsts.Q[4], f12, Cnsts.R[2], f25, p4, p_f12, p2, p_f25, f26, p_f26);
        NT poly_coeff[17];
        poly_mul_sub1(Cnsts.Q[0], f9, Cnsts.R[0], f26, p4, p_f9, p2, p_f26, poly_coeff, p_final);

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
        //for(i=0;i<17;i++)
            //std::cout << poly_coeff[i].to_double()<< " ";
        typedef typename AK::Coefficient Coeff;
        std::list<Coeff> Rationnal_coefs;
        for(unsigned index=0;index<17;index++)
        {
            Rationnal_coefs.push_back(Coeff(poly_coeff[index]));
        }
        p_Output=Polynomial(Rationnal_coefs.begin(),Rationnal_coefs.end());
    }

    template<class Algebraic_Kernel>
    void
    T_Tripeptide_constraints_to_polynomial<Algebraic_Kernel>::poly_mul_sub2(NT u1[5][5], NT u2[5][5], NT u3[5][5], NT u4[5][5], int p1[2], int p2[2], int p3[2], int p4[2], NT (&u5)[5][5], int (&p5)[2])
     {
      NT d1[5][5], d2[5][5];
      int pd1[2], pd2[2];
      poly_mul2(u1, u2, p1, p2, d1, pd1);
      poly_mul2(u3, u4, p3, p4, d2, pd2);
      poly_sub2(d1, d2, pd1, pd2, u5, p5);
     }
    template<class Algebraic_Kernel>
    void
    T_Tripeptide_constraints_to_polynomial<Algebraic_Kernel>::poly_mul2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2])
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
    template<class Algebraic_Kernel>
    void
    T_Tripeptide_constraints_to_polynomial<Algebraic_Kernel>::poly_sub2(NT u1[5][5], NT u2[5][5], int p1[2], int p2[2], NT (&u3)[5][5], int (&p3)[2])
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
    template<class Algebraic_Kernel>
    void
    T_Tripeptide_constraints_to_polynomial<Algebraic_Kernel>::poly_mul_sub1(NT u1[17], NT u2[17], NT u3[17], NT u4[17], int p1, int p2, int p3, int p4, NT (&u5)[17], int &p5)
     {
      NT d1[17], d2[17];
      int pd1, pd2;

      poly_mul1(u1, u2, p1, p2, d1, pd1);
      poly_mul1(u3, u4, p3, p4, d2, pd2);
      poly_sub1(d1, d2, pd1, pd2, u5, p5);

     }
    template<class Algebraic_Kernel>
    void
    T_Tripeptide_constraints_to_polynomial<Algebraic_Kernel>::poly_sub1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3)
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
    template<class Algebraic_Kernel>
    void
    T_Tripeptide_constraints_to_polynomial<Algebraic_Kernel>::poly_mul1(NT u1[17], NT u2[17], int p1, int p2, NT (&u3)[17], int &p3)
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
    template<class Algebraic_Kernel>
    void
    T_TLC_polynomial_roots_to_embedings<Algebraic_Kernel>::quaternion(Vector axis, NT quarter_ang, NT (&Quaternion)[4])
    {
     NT tan_w, tan_sqr, tan1, cosine, sine;
     NT one,two;
     mpfr_set_str(one.fr(),"1",10,MPFR_RNDN);
     mpfr_set_str(two.fr(),"2",10,MPFR_RNDN);

     tan_w = SBL::GT::Trigonometric_interval_kernel::Get_tangent()(quarter_ang);
     tan_sqr = tan_w * tan_w;
     tan1 = one + tan_sqr;
     cosine = (one- tan_sqr)/tan1;
     sine = two*tan_w/tan1;
     Quaternion[0] = cosine;
     Quaternion[1] = axis.x() * sine;
     Quaternion[2] = axis.y() * sine;
     Quaternion[3] = axis.z() * sine;
    }
    template<class Algebraic_Kernel>
    void
    T_TLC_polynomial_roots_to_embedings<Algebraic_Kernel>::rotation_matrix(NT Quaternion[4], NT (&Rotation)[3][3])
     {
      NT q0,q1,q2,q3,b0,b1,b2,b3,q00,q01,q02,q03,q11,q12,q13,q22,q23,q33;
      NT one,two;
      mpfr_set_str(one.fr(),"1",10,MPFR_RNDN);
      mpfr_set_str(two.fr(),"2",10,MPFR_RNDN);

      b0 = two*Quaternion[0];
      b1 = two*Quaternion[1];
      q00 = b0*Quaternion[0]-one;
      q02 = b0*Quaternion[2];
      q03 = b0*Quaternion[3];
      q11 = b1*Quaternion[1];
      q12 = b1*Quaternion[2];
      q13 = b1*Quaternion[3];
      b2 = two*Quaternion[2];
      b3 = two*Quaternion[3];
      q01 = b0*Quaternion[1];
      q22 = b2*Quaternion[2];
      q23 = b2*Quaternion[3];
      q33 = b3*Quaternion[3];
      Rotation[0][0] = q00+q11;
      Rotation[0][1] = q12-q03;
      Rotation[0][2] = q13+q02;
      Rotation[1][0] = q12+q03;
      Rotation[1][1] = q00+q22;
      Rotation[1][2] = q23-q01;
      Rotation[2][0] = q13-q02;
      Rotation[2][1] = q23+q01;
      Rotation[2][2] = q00+q33;
     }
    template<class Algebraic_Kernel>
    void
    T_TLC_polynomial_roots_to_embedings<Algebraic_Kernel>::matmul(NT ma[3][3], Vector mb, Vector &mc)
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


    template<class Algebraic_Kernel>
    typename T_TLC_polynomial_roots_to_embedings<Algebraic_Kernel>::NT
    T_TLC_polynomial_roots_to_embedings<Algebraic_Kernel>::calc_t1(NT t0, NT t2,NT C0[3][3],NT C1[3][3],NT C2[3][3])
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
    template<class Algebraic_Kernel>
    typename T_TLC_polynomial_roots_to_embedings<Algebraic_Kernel>::NT
    T_TLC_polynomial_roots_to_embedings<Algebraic_Kernel>::calc_t2(NT t0,NT Q[5][17],NT R[3][17])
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
    template<class Algebraic_Kernel>
    void
    T_TLC_polynomial_roots_to_embedings<Algebraic_Kernel>::operator()(const T_Tripeptide_anchors<NT> Anchors,Contants_for_embedding<NT>& Cnsts,Roots& rts,Solutions_embeddings &Coordinates)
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
                NT one,two,four;
                mpfr_set_str(one.fr(),"1",10,MPFR_RNDN);
                mpfr_set_str(two.fr(),"2",10,MPFR_RNDN);
                mpfr_set_str(four.fr(),"4",10,MPFR_RNDN);
                NT Quaternion[4],Rotation[3][3];
                unsigned i=0,j=0;


                Coordinates.resize(rts.size());
                if (rts.size() == 0)
                  return;



                ex = Cnsts.unit_ca1ca3;
                ez=CGAL::cross_product(Cnsts.ca1n1,ex);
                tmp_value = (ez*ez).sqrt(CGAL::Gmpfr::get_default_precision());
                ez = ez/tmp_value;
                ey=CGAL::cross_product(ez, ex);
                unit_ca1ca2 = -Cnsts.cos_alpha[0]*ex + Cnsts.sin_alpha[0]*ey;
                unit_ca3ca2 = Cnsts.cos_alpha[2]*ex + Cnsts.sin_alpha[2]*ey;
                for(i=0;i<3;i++)
                 {
                  p_s[0][i] = -ex[i];
                  s1[0][i]  = ez[i];
                  s2[0][i]  = ey[i];
                  p_t[0][i] = unit_ca1ca2[i];
                  t1[0][i]  = ez[i];
                  t2[0][i]  = Cnsts.sin_alpha[0]*ex[i] + Cnsts.cos_alpha[0]*ey[i];
                 }
                for(i=0;i<3;i++)
                 {
                  p_s[1][i] = -unit_ca1ca2[i];
                  s1[1][i]  = -ez[i];
                  s2[1][i]  = t2[0][i];
                  p_t[1][i] = -unit_ca3ca2[i];
                  t1[1][i]  = -ez[i];
                  t2[1][i]  = Cnsts.sin_alpha[2]*ex[i] - Cnsts.cos_alpha[2]*ey[i];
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
                    p_s_c[i][j] = p_s[i][j]*Cnsts.cos_xi[i];
                    s1_s[i][j]  = s1[i][j]*Cnsts.sin_xi[i];
                    s2_s[i][j]  = s2[i][j]*Cnsts.sin_xi[i];
                    p_t_c[i][j] = p_t[i][j]*Cnsts.cos_eta[i];
                    t1_s[i][j]  = t1[i][j]*Cnsts.sin_eta[i];
                    t2_s[i][j]  = t2[i][j]*Cnsts.sin_eta[i];
                   }

                for(i=0;i<3;i++)
                  r_s[i] = (Cnsts.ca1n1[i]/Cnsts.length_NCA[0] - p_s_c[0][i])/Cnsts.sin_xi[0];
                r_tmp=Vector(r_s[0],r_s[1],r_s[2]);
                Vector tmp_val=Vector(s1[0][0],s1[0][1],s1[0][2]);
                angle=MCU::get_bond_angle(tmp_val, r_tmp);
                tmp_val=Vector(s2[0][0],s2[0][1],s2[0][2]);
                sig1_init = MCU::sign(angle, r_tmp*tmp_val);
                for(i=0;i<3;i++)
                 {
                  r_a[0][i] = Anchors.get_CA1_const()[i];
                  r_a[1][i] = Anchors.get_CA1_const()[i] + Cnsts.length_CACA[1]*unit_ca1ca2[i];
                  r_a[2][i] = Anchors.get_CA3_const()[i];
                  r0[i] = Anchors.get_CA1_const()[i];
                 }



              for(i_soln=0;i_soln<rts.size();i_soln++)
               {

                if(!rts[i_soln].is_rational())
                {
                    half_tan[2]=rts[i_soln].to_double();
                }
                else
                {
                    mpfr_set_q(half_tan[2].fr(),rts[i_soln].rational().mpq(),MPFR_RNDN);
                }



                half_tan[1] = calc_t2(half_tan[2],Cnsts.Q,Cnsts.R);
                half_tan[0] = calc_t1(half_tan[2], half_tan[1],Cnsts.C0,Cnsts.C1,Cnsts.C2);
                for(i=1;i<=3;i++)
                 {
                  ht = half_tan[i-1];
                  tmp = one + ht*ht;
                  cos_tau[i] = (one- ht*ht)/tmp;
                  sin_tau[i] = two*ht/tmp;
                 }

                cos_tau[0] = cos_tau[3];
                sin_tau[0] = sin_tau[3];
                for(i=0;i<3;i++)
                 {
                  cos_sig[i] = Cnsts.cos_delta[i]*cos_tau[i] + Cnsts.sin_delta[i]*sin_tau[i];
                  sin_sig[i] = Cnsts.sin_delta[i]*cos_tau[i] - Cnsts.cos_delta[i]*sin_tau[i];
                 }
                for(i=0;i<3;i++)
                  for(j=0;j<3;j++)
                   {
                    r_s[j] = p_s_c[i][j] + cos_sig[i]*s1_s[i][j] + sin_sig[i]*s2_s[i][j];
                    r_t[j] = p_t_c[i][j] + cos_tau[i+1]*t1_s[i][j] + sin_tau[i+1]*t2_s[i][j];
                    r_n[i][j] = r_s[j]*Cnsts.length_NCA[i] + r_a[i][j];
                    //double A1=r_s[j].to_double(),A2=Cnsts.length_NCA[i].to_double(),A3=r_a[i][j].to_double();
                    //if(i==2 && i_soln==0)
                    //std::cout<< A1 << " " << A2 << " " << A3 << std::endl;
                    r_c[i][j] = r_t[j]*Cnsts.length_CAC[i] + r_a[i][j];
                   }
                sig1 = SBL::GT::Trigonometric_interval_kernel::Get_arc_tangent_2()(sin_sig[0], cos_sig[0]);
                ex_tmp[0] = -ex[0];
                ex_tmp[1] = -ex[1];
                ex_tmp[2] = -ex[2];
                tmp_value = -(sig1-sig1_init)*CGAL::Gmpfr(0.25);
                tmp_val=Vector(ex_tmp[0],ex_tmp[1],ex_tmp[2]);
                 quaternion(tmp_val, tmp_value, Quaternion);
                 rotation_matrix(Quaternion, Rotation);
                 NT v1[3],v2[3],v3[3],v4[3],v5[3];
                 for(i=0;i<3;i++)
                  {
                   v1[i] = r_c[0][i]-r0[i];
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
                 matmul(Rotation,mat11,mat1);
                 matmul(Rotation,mat22,mat2);
                 matmul(Rotation,mat33,mat3);
                 matmul(Rotation,mat44,mat4);
                 matmul(Rotation,mat55,mat5);
                 for(i=0;i<3;i++){
                     Coordinates[i_soln][i] = Anchors.get_N1_const()[i];
                     //double test1=Coordinates[i_soln][j].to_double();
                 }
                 for(j=i,i=0;i<3;i++,j++){
                     Coordinates[i_soln][j] = Anchors.get_CA1_const()[i];
                     //double test2=Coordinates[i_soln][j].to_double();
                 }
                 for(i=0;i<3;i++,j++){
                     Coordinates[i_soln][j] = mat1[i] + r0[i];
                     //double test3=Coordinates[i_soln][j].to_double();
                 }
                 for(i=0;i<3;i++,j++){
                     Coordinates[i_soln][j] = mat2[i] + r0[i];
                     //double test4=Coordinates[i_soln][j].to_double();
                 }
                 for(i=0;i<3;i++,j++){
                     Coordinates[i_soln][j] = mat3[i] + r0[i];
                     //double test5=Coordinates[i_soln][j].to_double();
                 }
                 for(i=0;i<3;i++,j++){
                     Coordinates[i_soln][j] = mat4[i] + r0[i];
                     //double test6=Coordinates[i_soln][j].to_double();
                 }
                 for(i=0;i<3;i++,j++){
                     Coordinates[i_soln][j] = mat5[i] + r0[i];
                     //double test7=Coordinates[i_soln][j].to_double();
                 }
                 for(i=0;i<3;i++,j++){
                     Coordinates[i_soln][j] = Anchors.get_CA3_const()[i];
                     //double test8=Coordinates[i_soln][j].to_double();
                 }
                 for(i=0;i<3;i++,j++){
                     Coordinates[i_soln][j] = Anchors.get_C3_const()[i];
                     //double test9=Coordinates[i_soln][j].to_double();
                 }

               }

    }


  }
}

#endif
