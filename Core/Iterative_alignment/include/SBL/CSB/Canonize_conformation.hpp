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
//                 Romain Tetley
// Contact       : sbl-contact@inria.fr
//
#ifndef _SBL_CSB_CANONIZE_CONFORMATION_HPP_
#define _SBL_CSB_CANONIZE_CONFORMATION_HPP_

/** \file Canonize_conformation.hpp
   \brief Given a structure , a conformation and a C-alpha, translate and rotate the structure so that this C-alpha is at the origin, its neighbor C is on the z-axis (negative), and  its neighbor N is on the zx plane (x positive)
   \author F. Cazals and T. Dreyfus and R. Tetley
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  None

*/

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/CSB/Conformation_traits.hpp>
#endif

#include <SBL/CSB/Particle_info_traits.hpp>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

namespace SBL
{
  namespace CSB
  {
    
    template <class CovalentStructure, class ConformationType>
    class T_Canonize_conformation;


    /**
       \sbl_add_package_main_class{Iterative_alignment, T_Canonize_conformation,

       Given a structure \, a conformation and a C-alpha\, translate and rotate the structure so that this C-alpha is at the origin\, its neighbor C is on the z-axis (negative)\, and  its neighbor N is on the zx plane (x positive),

       \details Given a structure \, a conformation and a C-alpha\, translate and rotate the structure so that this C-alpha is at the origin\, its neighbor C is on the z-axis (negative)\, and  its neighbor N is on the zx plane (x positive).


       }
    */
    template <class CovalentStructure, class ConformationType>
    //class T_Canonize_conformation_using_chiral_atom
    class T_Canonize_conformation
    {

    public:
      typedef SBL::CSB::T_Conformation_traits<ConformationType> Conformation_traits;
      typedef typename Conformation_traits::FT                     FT;
      typedef typename CovalentStructure::Particle_rep             Particle_rep;
      // typedef typename CGAL::Cartesian<FT>::Point_3                Point_3;
      // typedef typename CGAL::Cartesian<FT>::Vector_3               Vector_3;
      typedef CGAL::Exact_predicates_inexact_constructions_kernel  K; 
      typedef typename K::Point_3                                  Point_3;
      typedef typename K::Vector_3                                 Vector_3;
      typedef typename std::map<int, Point_3>                      Canonized_segment;

      //! \name Functors
      //! @{
      
    public:
      
      //Canonize only a segment of amino acids around the given Ca,
      //taking acount only Ca in the amino acids
      inline Canonized_segment operator()(const CovalentStructure& S, const ConformationType& C, Particle_rep Ca, int n, bool use_virtual_atom)const;
 
      inline ConformationType operator()(const CovalentStructure& S, const ConformationType& C, Particle_rep Ca)const;
      
      //! @}
      //! \name Traversals
      //! @{
  
    private:

      inline bool is_named_particle(const CovalentStructure& S, Particle_rep p, const std::string& name)const;

      inline bool is_Ca(const CovalentStructure& S, Particle_rep p)const;

      inline bool is_C(const CovalentStructure& S, Particle_rep p)const;

      inline bool is_N(const CovalentStructure& S, Particle_rep p)const;

      inline std::pair<bool, std::pair<Particle_rep, Particle_rep> > find_adjacents_C_N(const CovalentStructure& S, Particle_rep Ca)const;

      //Returns the next particle rep in the backbone
      inline std::pair<bool, Particle_rep> get_next_particle_in_backbone(const CovalentStructure& S, Particle_rep p, bool reverse)const;

      //Returns the next Ca in the backbone
      inline std::pair<bool, Particle_rep> get_next_Ca_in_backbone(const CovalentStructure& S, Particle_rep p, bool reverse)const;
      
      //! @}
      //! \name Base Geometry
      //! @{

    public:

      inline ConformationType get_center_of_mass(const ConformationType& C)const;
  
    private:

      //Based on : https://en.wikipedia.org/wiki/Cross_product
      inline std::vector<FT> get_cross_product(const std::vector<FT>& u, const std::vector<FT>& v)const;

      //Based on : https://en.wikipedia.org/wiki/Cross_product
      inline std::vector<FT> get_normalized_cross_product(const std::vector<FT>& u, const std::vector<FT>& v)const;
      
      //Based on : https://en.wikipedia.org/wiki/Cross_product
      inline FT get_cos(const std::vector<FT>& u, const std::vector<FT>& v)const;
      
      //Based on : https://stackoverflow.com/questions/23166898/efficient-way-to-calculate-a-3x3-rotation-matrix-from-the-rotation-defined-by-tw
      inline FT get_sin(const std::vector<FT>& u, const std::vector<FT>& v)const;
      
      //! @}
      //! \name Transformations
      //! @{
  
    private:

      inline void make_translation(ConformationType& C, int pos)const;

      inline void make_rotation(ConformationType& C, const std::vector<std::vector<FT> >& rot)const;

      //Based on : https://en.wikipedia.org/wiki/Rotation_matrix
      inline std::vector<std::vector<FT> > get_rotation_matrix(const std::vector<FT>& axis, const FT& cos, const FT& sin)const;
      
      inline std::vector<std::vector<FT> > get_rot_z(const ConformationType& C, int pos_c)const;
      
      //Based on : https://en.wikipedia.org/wiki/Rotation_matrix
      inline std::vector<std::vector<FT> > get_rot_xz(const ConformationType& C, int pos_n)const;
      
      //! @}
      //! \name Segments
      //! @{
  
    private:
	
      inline void build_segment_from_covalent_structure(const CovalentStructure& S, const ConformationType& C, const ConformationType& com, Particle_rep Ca, int n, Canonized_segment& segment, bool use_virtual_atom)const;
      
      //! @}

    };//end class T_Canonize_conformation

    //Implementation

    template <class CovalentStructure, class ConformationType>
    typename T_Canonize_conformation <CovalentStructure, ConformationType>::Canonized_segment
    T_Canonize_conformation <CovalentStructure, ConformationType>::operator()(const CovalentStructure& S, const ConformationType& C, Particle_rep Ca, int n, bool use_virtual_atom)const
    {
      Canonized_segment segment;
      
      assert(this->is_Ca(S, Ca));
      if(!this->is_Ca(S, Ca))
        return segment;
    
      std::pair<bool, std::pair<Particle_rep, Particle_rep> > cn = this->find_adjacents_C_N(S, Ca);
      if(!cn.first)
        return segment;
	
      ConformationType T;
      Conformation_traits::build(Conformation_traits::dimension(C),
                                 Conformation_traits::begin(C),
                                 Conformation_traits::end(C),
                                 T);

      //Translation to put Ca at the origin
      this->make_translation(T, S.get_particle_linearPosition(Ca));
      
      //Rotation to put C on the z axis, with a negative z-coordinate
      this->make_rotation(T, this->get_rot_z(T, S.get_particle_linearPosition(cn.second.first)));
      
      //Rotation to put N on the xz plane, with a positive x-coordinate
      this->make_rotation(T, this->get_rot_xz(T, S.get_particle_linearPosition(cn.second.second)));

      ConformationType com;
      //std::vector<FT> com;
      if(use_virtual_atom)
        com = this->get_center_of_mass(T);
      this->build_segment_from_covalent_structure(S, T, com, Ca, n, segment, use_virtual_atom);
      return segment;
    }

    template <class CovalentStructure, class ConformationType>
    ConformationType
    T_Canonize_conformation <CovalentStructure, ConformationType>::operator()(const CovalentStructure& S, const ConformationType& C, Particle_rep Ca)const
    {
      assert(this->is_Ca(S, Ca));
      if(!this->is_Ca(S, Ca))
	return C;
    
      ConformationType T;
      Conformation_traits::build(Conformation_traits::dimension(C),
				 Conformation_traits::begin(C),
				 Conformation_traits::end(C),
				 T);

      std::pair<bool, std::pair<Particle_rep, Particle_rep> > cn = this->find_adjacents_C_N(S, Ca);
      if(!cn.first)
	return C;
	
      //Translation to put Ca at the origin
      this->make_translation(T, S.get_particle_linearPosition(Ca));
    
      //Rotation to put C on the z axis, with a negative z-coordinate
      this->make_rotation(T, this->get_rot_z(T, S.get_particle_linearPosition(cn.second.first)));
    
      //Rotation to put N on the xz plane, with a positive x-coordinate
      this->make_rotation(T, this->get_rot_xz(T, S.get_particle_linearPosition(cn.second.second)));

      return T;
    }
    

    template <class CovalentStructure, class ConformationType>
    bool
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    is_named_particle(const CovalentStructure& S, Particle_rep p, const std::string& name)const
    {
      typename SBL::CSB::T_Particle_info_traits<typename CovalentStructure::Particle_info>::Printer printer;
      std::ostringstream oss;
      printer(oss, S.get_graph()[p]);
      std::string str1 =  oss.str();
      std::string str2 = "-" + name;
      return str1.compare(str1.length() - str2.length(), str2.length(), str2) == 0;
    }

    template <class CovalentStructure, class ConformationType>
    bool
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    is_Ca(const CovalentStructure& S, Particle_rep p)const
    {
      return this->is_named_particle(S, p, "CA");
    }

    template <class CovalentStructure, class ConformationType>
    bool
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    is_C(const CovalentStructure& S, Particle_rep p)const
    {
      return this->is_named_particle(S, p, "C");
    }


    template <class CovalentStructure, class ConformationType>
    bool
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    is_N(const CovalentStructure& S, Particle_rep p)const
    {
      return this->is_named_particle(S, p, "N");
    }


    template <class CovalentStructure, class ConformationType>
    std::pair<bool, std::pair<typename T_Canonize_conformation <CovalentStructure, ConformationType>::Particle_rep,
			      typename T_Canonize_conformation <CovalentStructure, ConformationType>::Particle_rep> >
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    find_adjacents_C_N(const CovalentStructure& S, Particle_rep Ca)const
    {
      //Collect the atoms C and N
      Particle_rep c, n;
      bool found_C = false;
      bool found_N = false;
      for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(Ca); it != S.incident_bonds_end(Ca) && !(found_C && found_N); it++)
	{
	  Particle_rep p = S.get_particle_rep(*it, 1);
	  if(this->is_C(S, p))
	    {
	      c = p;
	      found_C = true;
	    }
	  else if(this->is_N(S, p))
	    {
	      n = p;
	      found_N = true;
	    }
	}
	
      if (!found_C || !found_N)
	std::cerr << "C or N not found, cannot canonize conformation. check the input/PDB structure\n";
      assert(found_C && found_N);
      return std::make_pair(found_C && found_N, std::make_pair(c, n));
    }

    template <class CovalentStructure, class ConformationType>
    void
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    make_translation(ConformationType& C, int pos)const
    {
      // to avoid the compil warning:
      // see Conformation_traits:: get_particle_linearPosition vs Conformation_traits*hpp
      std::size_t pos_st = std::size_t(pos);
      std::vector<FT> T(Conformation_traits::begin(C), Conformation_traits::end(C));
      for(std::size_t i = 0; i < Conformation_traits::dimension(C)/3; i++)
	if(i != pos_st) 
	  {
	    T[3*i]   -= Conformation_traits::at(C, 3*pos);
	    T[3*i+1] -= Conformation_traits::at(C, 3*pos+1);
	    T[3*i+2] -= Conformation_traits::at(C, 3*pos+2);
	  }

      T[3*pos]   = 0;
      T[3*pos+1] = 0;
      T[3*pos+2] = 0;
      Conformation_traits::build(T.size(), T.begin(), T.end(), C);
    }

    template <class CovalentStructure, class ConformationType>
    void
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    make_rotation(ConformationType& C, const std::vector<std::vector<FT> >& rot)const
    {
      std::vector<FT> T(Conformation_traits::begin(C), Conformation_traits::end(C));
      for(std::size_t i = 0; i < Conformation_traits::dimension(C)/3; i++)
	{
	  FT x = Conformation_traits::at(C, 3*i);
	  FT y = Conformation_traits::at(C, 3*i+1);
	  FT z = Conformation_traits::at(C, 3*i+2);
	  T[3*i] = rot[0][0]*x + rot[0][1]*y + rot[0][2]*z;
	  T[3*i+1] = rot[1][0]*x + rot[1][1]*y + rot[1][2]*z;
	  T[3*i+2] = rot[2][0]*x + rot[2][1]*y + rot[2][2]*z;
	}
      Conformation_traits::build(T.size(), T.begin(), T.end(), C);
    }

    template <class CovalentStructure, class ConformationType>
    typename T_Canonize_conformation <CovalentStructure, ConformationType>::FT
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    get_cos(const std::vector<FT>& u, const std::vector<FT>& v)const
    {
      return u[0]*v[0] + u[1]*v[1] + u[2]*v[2];
    }
    
    template <class CovalentStructure, class ConformationType>
    typename T_Canonize_conformation <CovalentStructure, ConformationType>::FT
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    get_sin(const std::vector<FT>& u, const std::vector<FT>& v)const
    {
      std::vector<FT> w = this->get_cross_product(u, v);
      return CGAL::sqrt(w[0]*w[0] + w[1]*w[1] + w[2]*w[2]);
    }

    template <class CovalentStructure, class ConformationType>
    std::vector<std::vector<typename T_Canonize_conformation <CovalentStructure, ConformationType>::FT> >
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    get_rotation_matrix(const std::vector<FT>& axis, const FT& cos, const FT& sin)const
    {
      FT x = axis[0];
      FT y = axis[1];
      FT z = axis[2];

      std::vector<std::vector<FT> > R(3, std::vector<FT>(3, 0));

      R[0][0] = cos + x*x*(1 - cos);
      R[0][1] = x*y*(1 - cos) - z*sin;
      R[0][2] = x*z*(1-cos) + y*sin;
      R[1][0] = y*x*(1-cos) + z*sin;
      R[1][1] = cos + y*y*(1-cos);
      R[1][2] = y*z*(1-cos)-x*sin;
      R[2][0] = z*x*(1-cos) - y*sin;
      R[2][1] = z*y*(1-cos)+x*sin;
      R[2][2] = cos+ z*z*(1-cos);
      return R;
    }

    template <class CovalentStructure, class ConformationType>
    std::vector<typename T_Canonize_conformation <CovalentStructure, ConformationType>::FT> 
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    get_cross_product(const std::vector<FT>& u, const std::vector<FT>& v)const
    {
      std::vector<FT> w(3, 0);
      w[0] = u[1]*v[2] - u[2]*v[1];
      w[1] = u[2]*v[0] - u[0]*v[2];
      w[2] = u[0]*v[1] - u[1]*v[0];

      return w;
    }

    template <class CovalentStructure, class ConformationType>
    ConformationType
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    get_center_of_mass(const ConformationType& C)const
    {
      std::vector<FT> com(3, 0);
      for(std::size_t i = 0; i < Conformation_traits::dimension(C)/3; i++)
	{
	  com[0] += Conformation_traits::at(C, 3*i);
	  com[1] += Conformation_traits::at(C, 3*i+1);
	  com[2] += Conformation_traits::at(C, 3*i+2);
	}

      com[0] /= (Conformation_traits::dimension(C)/3);
      com[1] /= (Conformation_traits::dimension(C)/3);
      com[2] /= (Conformation_traits::dimension(C)/3);
      ConformationType T;
      Conformation_traits::build(com.size(), com.begin(), com.end(), T);
      return T;
    }

    template <class CovalentStructure, class ConformationType>
    std::vector<typename T_Canonize_conformation <CovalentStructure, ConformationType>::FT> 
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    get_normalized_cross_product(const std::vector<FT>& u, const std::vector<FT>& v)const
    {
      std::vector<FT> w = this->get_cross_product(u, v);
      FT N = CGAL::sqrt(w[0]*w[0] + w[1]*w[1] + w[2]*w[2]);
      w[0] /= N;
      w[1] /= N;
      w[2] /= N;
      return w;
    }
      
    template <class CovalentStructure, class ConformationType>
    std::vector<std::vector<typename T_Canonize_conformation <CovalentStructure, ConformationType>::FT> >
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    get_rot_z(const ConformationType& C, int pos_c)const
    {
      //Vector CA-C
      std::vector<FT> cac(3, 0);
      cac[0] = Conformation_traits::at(C, 3*pos_c);
      cac[1] = Conformation_traits::at(C, 3*pos_c+1);
      cac[2] = Conformation_traits::at(C, 3*pos_c+2);
	
      //Normalized CA-C
      FT N = CGAL::sqrt(cac[0]*cac[0] + cac[1]*cac[1] + cac[2]*cac[2]);
      cac[0] /= N;
      cac[1] /= N;
      cac[2] /= N;
	
      //Vector Oz
      std::vector<FT> oz(3, 0);
      oz[2] = -1;

      FT cos = this->get_cos(cac, oz);
      FT sin = this->get_sin(cac, oz);
      std::vector<FT> axis = this->get_normalized_cross_product(cac, oz);
      
      std::vector<std::vector<FT> > rot = this->get_rotation_matrix(axis, cos, sin);
      FT z = cac[0]*rot[2][0] + cac[1]*rot[2][1] + cac[2]*rot[2][2];
      if(z > 0)
	rot = this->get_rotation_matrix(axis, cos, -sin);
      
      return rot;
    }
      
    template <class CovalentStructure, class ConformationType>
    std::vector<std::vector<typename T_Canonize_conformation <CovalentStructure, ConformationType>::FT> >
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    get_rot_xz(const ConformationType& C, int pos_n)const
    {
      //Vector CA-N projected on the plane xy
      std::vector<FT> can(3, 0);
      can[0] = Conformation_traits::at(C, 3*pos_n);
      can[1] = Conformation_traits::at(C, 3*pos_n+1);
      can[2] = 0;
	
      //Normalized CA-N
      FT N = CGAL::sqrt(can[0]*can[0] + can[1]*can[1] + can[2]*can[2]);
      can[0] /= N;
      can[1] /= N;
	
      // //We need to make a rotation around z-axis to preserve the
      // //position of CA-C on the z-axis.
      std::vector<FT> axis(3, 0);
      axis[2] = -1;	

      //cos and sin between ox and the projection :
      std::vector<FT> ox(3, 0);
      ox[0] = 1;
      FT cos = this->get_cos(can, ox);
      FT sin = this->get_sin(can, ox);
      
      //We need to know the orientation of the angle : we have to make
      //a rotation around the z-axis such that x is positive and y is
      //null. Since we are on the plane xy, and the angle is related
      //to the axis Ox, we simply have to check the sign of the y
      //coordinate of CaN : if positive, the angle is < pi; otherwise,
      //the angle is >= pi and we have to reverse the sign of the
      //angle, hence using (cos, -sin) instead of (cos, sin)
      std::vector<std::vector<FT> > rot;
      if(can[1] < 0)
	rot = this->get_rotation_matrix(axis, cos, -sin);
      else
	rot = this->get_rotation_matrix(axis, cos, sin);	
      return rot;
    } 

    template <class CovalentStructure, class ConformationType>
    void
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    build_segment_from_covalent_structure(const CovalentStructure& S, const ConformationType& C, const ConformationType& com, Particle_rep Ca, int n, Canonized_segment& segment, bool use_virtual_atom)const
    {

      Point_3 CAp(S.get_x(C, Ca), S.get_y(C, Ca), S.get_z(C, Ca));

      if(use_virtual_atom)
        {
          Point_3 center_of_mass(com[0], com[1], com[2]);
          Vector_3 CA_to_com(CAp, center_of_mass);
          CAp = CAp + 2 * CA_to_com / CGAL::sqrt(CA_to_com.squared_length());
        }
      segment.insert(std::make_pair(0, CAp));

      Particle_rep p = Ca;
      for(int i = 1; i <= n; i++)
        {
          std::pair<bool, Particle_rep> q = this->get_next_Ca_in_backbone(S, p, false);
          if(q.first)
            {
              Point_3 CApk(S.get_x(C, q.second), S.get_y(C, q.second), S.get_z(C, q.second));
              if(use_virtual_atom)
                {
                  Point_3 center_of_mass(com[0], com[1], com[2]);
                  Vector_3 CA_to_com(CApk, center_of_mass);
                  CApk = CApk + 2 * CA_to_com / CGAL::sqrt(CA_to_com.squared_length());
                }
              segment.insert(std::make_pair(i, CApk));
              p = q.second;
            }
          else
            break;
        }

      p = Ca;
      for(int i = -1; i >= -n; i--)
        {
          std::pair<bool, Particle_rep> q = this->get_next_Ca_in_backbone(S, p, true);
          if(q.first)
            {
              Point_3 CApk(S.get_x(C, q.second), S.get_y(C, q.second), S.get_z(C, q.second));
              if(use_virtual_atom)
                {
                  Point_3 center_of_mass(com[0], com[1], com[2]);
                  Vector_3 CA_to_com(CApk, center_of_mass);
                  CApk = CApk + 2 * CA_to_com / CGAL::sqrt(CA_to_com.squared_length());
                }
              segment.insert(std::make_pair(i, CApk));
              p = q.second;
            }
          else
            break;
        }
    }

    //XRT::KEPT HERE IN CASE
  //   template <class CovalentStructure, class ConformationType>
  //   void
  //   T_Canonize_conformation <CovalentStructure, ConformationType>::
  //   build_segment_from_covalent_structure(const CovalentStructure& S, const ConformationType& C, const std::vector<FT>& com, Particle_rep Ca, int n, Canonized_segment& segment, bool use_virtual_atom)const
  //   {      
  //     std::vector<FT> dir(3, 0);
  //     std::vector<FT> coords(3, 0);

  //     if(use_virtual_atom)
	// {
	//   dir[0] = com[0] - S.get_x(C, Ca);
	//   dir[1] = com[1] - S.get_y(C, Ca);
	//   dir[2] = com[2] - S.get_z(C, Ca);
	//   FT d = CGAL::sqrt(dir[0]*dir[0] + dir[1]*dir[1] + dir[2]*dir[2]);
	//   dir[0] *= 2/d;
	//   dir[1] *= 2/d;
	//   dir[2] *= 2/d;      
	//   coords[0] = S.get_x(C, Ca) + dir[0];
	//   coords[1] = S.get_y(C, Ca) + dir[0];
	//   coords[2] = S.get_z(C, Ca) + dir[0];
	// }
  //     else
	// {
	//   coords[0] = S.get_x(C, Ca);
	//   coords[1] = S.get_y(C, Ca);
	//   coords[2] = S.get_z(C, Ca);
	// }
  //     segment.insert(std::make_pair(0, coords));
	
  //     Particle_rep p = Ca;
  //     for(int i = 1; i <= n; i++)
	// {
	//   std::pair<bool, Particle_rep> q = this->get_next_Ca_in_backbone(S, p, false);
	//   if(q.first)
	//     {
	//       if(use_virtual_atom)
	// 	{
	// 	  dir[0] = com[0] - S.get_x(C, q.second);
	// 	  dir[1] = com[1] - S.get_y(C, q.second);
	// 	  dir[2] = com[2] - S.get_z(C, q.second);
	// 	  FT d = CGAL::sqrt(dir[0]*dir[0] + dir[1]*dir[1] + dir[2]*dir[2]);
	// 	  dir[0] *= 2/d;
	// 	  dir[1] *= 2/d;
	// 	  dir[2] *= 2/d;
	// 	  coords[0] = S.get_x(C, q.second) + dir[0];
	// 	  coords[1] = S.get_y(C, q.second) + dir[1];
	// 	  coords[2] = S.get_z(C, q.second) + dir[2];
	// 	}
	//       else
	// 	{
	// 	  coords[0] = S.get_x(C, q.second);
	// 	  coords[1] = S.get_y(C, q.second);
	// 	  coords[2] = S.get_z(C, q.second);
	// 	}
	//       segment.insert(std::make_pair(i, coords));
	//       p = q.second;
	//     }
	//   else
	//     break;
	// }
  //     p = Ca;
  //     for(int i = -1; i >= -n; i--)
	// {
	//   std::pair<bool, Particle_rep> q = this->get_next_Ca_in_backbone(S, p, true);
	//   if(q.first)
	//     {
	//       if(use_virtual_atom)
	// 	{
	// 	  dir[0] = com[0] - S.get_x(C, q.second);
	// 	  dir[1] = com[1] - S.get_y(C, q.second);
	// 	  dir[2] = com[2] - S.get_z(C, q.second);
	// 	  FT d = CGAL::sqrt(dir[0]*dir[0] + dir[1]*dir[1] + dir[2]*dir[2]);
	// 	  dir[0] *= 2/d;
	// 	  dir[1] *= 2/d;
	// 	  dir[2] *= 2/d;
	// 	  coords[0] = S.get_x(C, q.second) - dir[0];
	// 	  coords[1] = S.get_y(C, q.second) - dir[1];
	// 	  coords[2] = S.get_z(C, q.second) - dir[2];
	// 	}
	//       else
	// 	{
	// 	  coords[0] = S.get_x(C, q.second);
	// 	  coords[1] = S.get_y(C, q.second);
	// 	  coords[2] = S.get_z(C, q.second);
	// 	}
	//       segment.insert(std::make_pair(i, coords));
	//       p = q.second;
	//     }
	//   else
	//     break;
	// }
  //   }

    template <class CovalentStructure, class ConformationType>
    std::pair<bool, typename T_Canonize_conformation <CovalentStructure, ConformationType>::Particle_rep>
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    get_next_particle_in_backbone(const CovalentStructure& S, Particle_rep p, bool reverse)const
    {
      for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(p); it != S.incident_bonds_end(p); it++)
	{
	  Particle_rep q = S.get_particle_rep(*it, 1);
	    
	  if(this->is_N(S, p) && ((!reverse && this->is_Ca(S, q)) || (reverse && this->is_C(S, q))))
	    return std::make_pair(true, q);
	  if(this->is_C(S, p) && ((!reverse && this->is_N(S, q)) || (reverse && this->is_Ca(S, q))))
	    return std::make_pair(true, q);
	  if(this->is_Ca(S, p) && ((!reverse && this->is_C(S, q)) || (reverse && this->is_N(S, q))))
	    return std::make_pair(true, q);
	}

      return std::make_pair(false, p);
    }

    template <class CovalentStructure, class ConformationType>
    std::pair<bool, typename T_Canonize_conformation <CovalentStructure, ConformationType>::Particle_rep>
    T_Canonize_conformation <CovalentStructure, ConformationType>::
    get_next_Ca_in_backbone(const CovalentStructure& S, Particle_rep p, bool reverse)const
    {
      std::pair<bool, Particle_rep> Ca = std::make_pair(true, p);
      do
        {
          Ca = this->get_next_particle_in_backbone(S, Ca.second, reverse);
        }
      while(Ca.first && !this->is_Ca(S, Ca.second));
      
      return Ca;
    }
    
  }//end namespace CSB

}//end namespace SBL

#endif
