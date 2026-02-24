#ifndef _TRIPEPTIDE_LOOP_CLOSURE_UTILITIES_HPP_
#define _TRIPEPTIDE_LOOP_CLOSURE_UTILITIES_HPP_
#include <CGAL/Point_3.h>
#include <CGAL/Vector_3.h>
#define CGAL_USE_MPFI
#include <CGAL/Gmpfi.h>
#include <SBL/GT/Trigonometric_interval_kernel.hpp>
#include <CGAL/Cartesian.h>

/** \file TLC_utilities.hpp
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
//TODO FUSE LOOP CONSTRAINTS and tripeptide loop constraints as well as anchors in TLC and LS

namespace SBL
{

  namespace CSB
  {

enum TLC_constraints_type {TLC_CONSTRAINTS_DATA, TLC_CONSTRAINTS_STD, TLC_CONSTRAINTS_FILE_IC};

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

        //! \name Accessors
        //! @{
        void set_N1(const Point& n1){N1=n1;}
        void set_CA1(const Point& ca1){CA1=ca1;}
        void set_CA3(const Point& ca3){CA3=ca3;}
        void set_C3(const Point& c3){C3=c3;}
        const Point& get_N1_const()const{return N1;}
        const Point& get_CA1_const()const{return CA1;}
        const Point& get_CA3_const()const{return CA3;}
        const Point& get_C3_const()const{return C3;}

    void dump(std::string name, const Point& p, std::ostream& os) const {
      os << name << " " << p.x().to_double() << " " << p.y().to_double() << " " << p.z().to_double() << "\n";
    }
    
    void dump(std::ostream& os) const {dump("N1", N1, os); dump("CA1", CA1, os); dump("CA3", CA3, os); dump("C3", C3, os);}
        //! @}

  };

/**
\sbl_add_package_main_class{Tripeptide_loop_closure, T_Tripeptide_constraints, Constraints used to solve the tripeptide loop closure.,
    \details  Constraints used to solve the tripeptide loop closure.
    \tparam Number type
}
*/

template<class NT>
struct T_TLC_constraint_double_dump{
  void operator()(const NT* bond_lengths, const NT* bond_angles, const NT* torsion_angles, std::ostream& os){
        os << "(D) Bond_lengths: "; for (int i = 0; i < 6; ++i) os << bond_lengths[i] << " "; os << "\n";
        os << "(D) Bond_angles: "; for (int i = 0; i < 7; ++i) os << bond_angles[i] << " "; os << "\n";
        os << "(D) Torsion_angles: "; for (int i = 0; i < 2; ++i) os << torsion_angles[i] << " "; os << "\n";
  }
};



  template <class NT>
  class T_Tripeptide_constraints{

    protected:
        T_Tripeptide_anchors<NT> anchors;
        NT bond_length[6];
        NT bond_angle[7];
        NT torsion_angle[2];
     public:

        //! \name Accessors
        //! @{
        NT* get_bond_length(){return bond_length;}
        NT* get_bond_angle(){return bond_angle;}
        NT* get_torsion_angle(){return torsion_angle;}
        T_Tripeptide_anchors<NT>& get_anchors(){return anchors;}
        const NT* get_bond_length_const()const{return bond_length;}
        const NT* get_bond_angle_const()const{return bond_angle;}
        const NT* get_torsion_angle_const()const{return torsion_angle;}
        const T_Tripeptide_anchors<NT>& get_anchors_const()const{return anchors;}
    
    void dump(std::ostream& os) const {
      os << "(NT) Bond_lengths: "; for (int i = 0; i < 6; ++i) os << bond_length[i].to_double() << " "; os << "\n";
      os << "(NT) Bond_angles: "; for (int i = 0; i < 7; ++i) os << bond_angle[i].to_double() << " "; os << "\n";
      os << "(NT) Torsion_angles: "; for (int i = 0; i < 2; ++i) os << torsion_angle[i].to_double() << " "; os << "\n";
      anchors.dump(os);
    }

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
                NT length_NCA[3], length_CAC[3], length_CACA[3];
                //matrix constants
                NT C0[3][3], C1[3][3], C2[3][3];
                NT Q[5][17], R[3][17];
                // angles
                NT delta[4], xi[3], eta[3], alpha[3], theta[3];
                NT cos_alpha[3], sin_alpha[3], cos_theta[3];
                NT cos_delta[4], sin_delta[4];
                NT cos_xi[3], cos_eta[3], sin_xi[3], sin_eta[3];

        };


        template <class NT>
        class T_Loop_anchors{
          public:
            typedef CGAL::Point_3<CGAL::Cartesian<NT>> Point;
            typedef std::pair<Point,Point> Anchor;
          protected:
              Anchor left;
              Anchor right;
        public:

              //! \name Accessors
              //! @{
              void set_left(Point N,Point CA){left=Anchor(N,CA);}
              void set_right(Point CA,Point C){right=Anchor(CA,C);}
              void set_left(Anchor A){left=A;}
              void set_right(Anchor A){right=A;}
              Anchor& get_left_anchor(){return left;}
              Anchor& get_right_anchor(){return right;}
              const Anchor& get_left_anchor_const()const{return left;}
              const Anchor& get_right_anchor_const()const{return right;}
              //! @}

        };
        template <class NT>
        class T_Loop_constraints{
        public:
          typedef T_Loop_anchors<NT> Anchors;

          protected:
              Anchors anchors;
              std::vector<NT> bond_length;
              std::vector<NT> bond_angle;
              std::vector<NT> omega_angle;
           public:

              //! \name Accessors
              //! @{
              std::vector<NT>& get_bond_lengths(){return bond_length;}
              std::vector<NT>& get_bond_angles(){return bond_angle;}
              std::vector<NT>& get_omega_angles(){return omega_angle;}
              T_Loop_anchors<NT>& get_anchors(){return anchors;}
              const std::vector<NT>& get_const_bond_lengths(){return bond_length;}
              const std::vector<NT>& get_const_bond_angles(){return bond_angle;}
              const std::vector<NT>& get_const_omega_angles(){return omega_angle;}
              const T_Loop_anchors<NT>& get_const_anchors(){return anchors;}
              //! @}


        };
  }
}


#endif

