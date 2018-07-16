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

#ifndef _SBL_CSB_PARTICLE_INFO_STRING_HPP_
#define _SBL_CSB_PARTICLE_INFO_STRING_HPP_

/**
   \file Particle_info_string.hpp
   \brief Particle Info specialized for the covalent structure of proteins
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 


   <b>External Dependency list</b> : 

   \li CGAL

   \li Boost
*/

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_HPP_
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#endif

namespace SBL
{

  namespace CSB
  {
    template<>
    class T_Particle_info_traits<std::string>
    {
      
    public:
      
      typedef T_Particle_info_traits<std::string>     Self;

      typedef std::string                             Particle_info;

    public:
      
      inline static std::string residue_name(const std::string& p){return p;}

      inline static std::string atom_name(const std::string& p){return p;}
      //Functors
      
    public:

      //Less operator for the map from info to vertices
      class Less
      {

      public:
	bool operator()(const Particle_info& p, const Particle_info& q)const
	{
	  return p < q;
	}

      };//end class Less
    
      class Builder
      {
      public:
	Particle_info operator()(const std::string& atom_name, unsigned index)const
	{
	  std::ostringstream oss;
	  oss << atom_name << "-" << index;
	  return oss.str();
	}
      };//end class Builder
    
      class Printer
      {
      public :
	inline void operator()(std::ostream& out, const Particle_info& info)const
	{
	  out << info;
	}      
      };//end class Printer
      
    };//end class T_Particle_info_traits

  }//end namespace CSB

}//end namespace SBL

#endif
