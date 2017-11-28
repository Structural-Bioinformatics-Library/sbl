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
// Contact       : sbl-contact@inria.fr
//                
//

#ifndef _SBL_CSB_PARTICLE_INFO_FOR_FORCE_FIELD_HPP_
#define _SBL_CSB_PARTICLE_INFO_FOR_FORCE_FIELD_HPP_

/**
   \file Particle_info_for_force_field.hpp
   \brief Information on the particle to attach to the vertices of the covalent structure when using it with force fields
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 


   <b>External Dependency list</b> : 

   \li CGAL

   \li Boost
*/

//Definition of the particle info builder, for template specialization
#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_BUILDER_FOR_PROTEINS_HPP_
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#endif

namespace SBL
{

  namespace CSB
  {
    //List of classes
    struct Particle_info_for_force_field;

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, Particle_info_for_force_field,
       Information on the particle to attach to the vertices of the covalent structure when using it with force fields.,

       \details Information on the particle to attach to the vertices of the covalent structure when using it with force fields.
       }
    */
    struct Particle_info_for_force_field
    {
      //! Sequence number of the residue containing the particle
      int         res_id;
      
      //! Residue name (3 letters code)
      std::string res_name;
      
      //! Atom name (not the element)
      std::string atom_name;
      
      //! Chain identifier containing the particle
      char        chain_id;
      
      friend bool operator<(const Particle_info_for_force_field& p, const Particle_info_for_force_field& q)
      {
	if(p.chain_id < q.chain_id)
	  return true;
	if(p.chain_id > q.chain_id)
	  return false;
	if(p.res_id < q.res_id)
	  return true;
	if(p.res_id > q.res_id)
	  return false;
	return p.atom_name < q.atom_name;
      }
      
      friend std::ostream& operator<<(std::ostream& out, const Particle_info_for_force_field& info)
      {
	out << info.atom_name + "-" + info.res_name;
	return out;
      }
    };//end class Particle_info_for_force_field

    template <>
    class T_Particle_info_builder<Particle_info_for_force_field>
    {
    public:
      template <class CovalentStructure> 
      Particle_info_for_force_field operator()(const CovalentStructure& S, char chain_id, int res_id, const std::string& res_name, const std::string& atom_name)const
      {
	Particle_info_for_force_field info;
	info.chain_id = chain_id;
	info.res_id = res_id;
	info.res_name = res_name;
	info.atom_name = atom_name;
	return info;
      }
    };//end class T_Particle_info_builder


  }//end namespace CSB

}//end namespace SBL

#endif
