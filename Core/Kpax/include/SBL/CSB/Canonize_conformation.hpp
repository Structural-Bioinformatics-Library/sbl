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
#include <SBL/Models/Conformation_traits.hpp>
#endif

namespace SBL
{
  namespace CSB
  {
    
    template <class CovalentStructure, class ConformationType>
    class T_Canonize_conformation;


    /**
       \sbl_add_package_main_class{Canonize_conformation, T_Canonize_conformation,
       
       Given a structure \, a conformation and a C-alpha\, translate and rotate the structure so that this C-alpha is at the origin\, its neighbor C is on the z-axis (negative)\, and  its neighbor N is on the zx plane (x positive),

       \details Given a structure \, a conformation and a C-alpha\, translate and rotate the structure so that this C-alpha is at the origin\, its neighbor C is on the z-axis (negative)\, and  its neighbor N is on the zx plane (x positive).


       }
    */
    template <class CovalentStructure, class ConformationType>
    //class T_Canonize_conformation_using_chiral_atom
    class T_Canonize_conformation
    {

    public:
  
      typedef SBL::Models::T_Conformation_traits<ConformationType> Conformation_traits;
  
      typedef typename Conformation_traits::FT                     FT;
 
      inline ConformationType operator()(const CovalentStructure& S, const ConformationType& C, typename CovalentStructure::Particle_rep Ca)const
      {
	assert(S.get_graph()[Ca].find("-CA") != std::string::npos);
	if(S.get_graph()[Ca].find("-CA") == std::string::npos)
	  return C;
    
	ConformationType T;
	Conformation_traits::build(Conformation_traits::dimension(C),
				   Conformation_traits::begin(C),
				   Conformation_traits::end(C),
				   T);

	//Collect the atoms C and N
	typename CovalentStructure::Particle_rep c, n;
	bool found_C = false;
	bool found_N = false;
	for(typename CovalentStructure::Incident_bonds_iterator it = S.incident_bonds_begin(Ca); it != S.incident_bonds_end(Ca) && !(found_C && found_N); it++)
	  {
	    typename CovalentStructure::Particle_rep p = S.get_particle_rep(*it, 1);
	    if(S.get_graph()[p].find("-C") != std::string::npos)
	      {
		c = p;
		found_C = true;
	      }
	    else if(S.get_graph()[p].find("-N") != std::string::npos)
	      {
		n = p;
		found_N = true;
	      }
	  }
	
	assert(found_C && found_N);
	if(!found_C || !found_N)
	  return C;
	
	//Translation to put Ca at the origin
	this->make_translation(T, S.get_model_position(Ca));
    
	//Rotation to put C on the z axis, with a negative z-coordinate
	this->make_rotation(T, this->get_rot_z(T, S.get_model_position(c)));
    
	//Rotation to put N on the xz plane, with a positive x-coordinate
	this->make_rotation(T, this->get_rot_xz(T, S.get_model_position(n)));

	return T;
      }
  
    private:

      inline void make_translation(ConformationType& C, int pos)const
      {
	for(std::size_t i = 0; i < Conformation_traits::dimension(C)/3; i++)
	  if(i != pos)
	    {
	      Conformation_traits::at(C, 3*i) -= Conformation_traits::at(C, 3*pos);
	      Conformation_traits::at(C, 3*i+1) -= Conformation_traits::at(C, 3*pos+1);
	      Conformation_traits::at(C, 3*i+2) -= Conformation_traits::at(C, 3*pos+2);
	    }
	  else
	    {
	      Conformation_traits::at(C, 3*i)   = 0;
	      Conformation_traits::at(C, 3*i+1) = 0;
	      Conformation_traits::at(C, 3*i+2) = 0;
	    }
      }

      inline void make_rotation(ConformationType& C, const std::vector<std::vector<FT> >& rot)const
      {
	for(std::size_t i = 0; i < Conformation_traits::dimension(C)/3; i++)
	  {
	    FT x = Conformation_traits::at(C, 3*i);
	    FT y = Conformation_traits::at(C, 3*i+1);
	    FT z = Conformation_traits::at(C, 3*i+2);
	    Conformation_traits::at(C, 3*i) = rot[0][0]*x + rot[0][1]*y + rot[0][2]*z;
	    Conformation_traits::at(C, 3*i+1) = rot[1][0]*x + rot[1][1]*y + rot[1][2]*z;
	    Conformation_traits::at(C, 3*i+2) = rot[2][0]*x + rot[2][1]*y + rot[2][2]*z;
	  }
      }

      //Based on : https://en.wikipedia.org/wiki/Cross_product
      inline FT get_cos(const std::vector<FT>& u, const std::vector<FT>& v)const
      {
	return u[0]*v[0] + u[1]*v[1] + u[2]*v[2];
      }
      //Based on : https://stackoverflow.com/questions/23166898/efficient-way-to-calculate-a-3x3-rotation-matrix-from-the-rotation-defined-by-tw
      inline FT get_sin(const std::vector<FT>& u, const std::vector<FT>& v)const
      {
	std::vector<FT> w = this->get_cross_product(u, v);
	return CGAL::sqrt(w[0]*w[0] + w[1]*w[1] + w[2]*w[2]);
      }

      //Based on : https://en.wikipedia.org/wiki/Rotation_matrix
      inline std::vector<std::vector<FT> > get_rotation_matrix(const std::vector<FT>& axis, const FT& cos, const FT& sin)const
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

      //Based on : https://en.wikipedia.org/wiki/Cross_product
      inline std::vector<FT> get_cross_product(const std::vector<FT>& u, const std::vector<FT>& v)const
      {
	std::vector<FT> w(3, 0);
	w[0] = u[1]*v[2] - u[2]*v[1];
	w[1] = u[2]*v[0] - u[0]*v[2];
	w[2] = u[0]*v[1] - u[1]*v[0];

	return w;
      }

      //Based on : https://en.wikipedia.org/wiki/Cross_product
      inline std::vector<FT> get_normalized_cross_product(const std::vector<FT>& u, const std::vector<FT>& v)const
      {
	std::vector<FT> w = this->get_cross_product(u, v);
	FT N = CGAL::sqrt(w[0]*w[0] + w[1]*w[1] + w[2]*w[2]);
	w[0] /= N;
	w[1] /= N;
	w[2] /= N;
	return w;
      }
      
      inline std::vector<std::vector<FT> > get_rot_z(const ConformationType& C, int pos_c)const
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
	return this->get_rotation_matrix(axis, cos, sin);
      }
      
      //Based on : https://en.wikipedia.org/wiki/Rotation_matrix
      inline std::vector<std::vector<FT> > get_rot_xz(const ConformationType& C, int pos_n)const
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
	axis[2] = 1;	

	//cos and sin between ox and the projection :
	std::vector<FT> ox(3, 0);
	ox[0] = 1;
	FT cos = this->get_cos(can, ox);
	FT sin = this->get_sin(can, ox);
	return this->get_rotation_matrix(axis, cos, sin);
      } 

    };//end class T_Canonize_conformation

  }//end namespace CSB

}//end namespace SBL

#endif
