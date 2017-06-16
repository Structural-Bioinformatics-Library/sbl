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
//                 Augustin Chevallier
// Contact       : sbl-contact@inria.fr
//                
//

#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_STRUCTURE_PARAMETERS_TRAITS_DEFAULT_HPP_
#define _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_STRUCTURE_PARAMETERS_TRAITS_DEFAULT_HPP_

/**
   \file Molecular_potential_energy_structure_parameters_traits_default.hpp
   \brief Traits class redefining if necessary covalent structure and parameters types.
   \author Frederic Cazals and Augustin Chevallier and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 


   <b>External Dependency list</b> : 

   \li CGAL

   \li Boost
*/

namespace SBL
{
  namespace CSB
  {

    template<class CovalentStructure, class Parameters>
    class T_Molecular_potential_energy_structure_parameters_traits_default
    {
    public:
      //Using complete yet non optimized data structures
      typedef CovalentStructure          Covalent_structure;
      typedef Parameters                 Potential_energy_parameters;
      class Build_structure_parameters
      {
      public:
	std::pair<Covalent_structure, Potential_energy_parameters>
	operator()(CovalentStructure& S, Parameters& P)
	{
	  return std::make_pair(S, P);
	}
      };

    };

  }//end namespace CSB
  
}//end namespace SBL


#endif
