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
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                

#ifndef _CONFORMATIONS_BUILDER_FOR_MARTINI_HPP_
#define _CONFORMATIONS_BUILDER_FOR_MARTINI_HPP_

/** \file examples/Molecular_potential_energy/Conformations_builder_for_Martini.hpp
   \brief Functor building a Martini coarse grain conformation based on a PDB file.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/

template <class ConformationType, class CovalentStructure>
class T_Conformation_builder_for_Martini
{
public:

  static std::vector<std::pair<std::string, std::string> > s_atom_names;
  
  inline T_Conformation_builder_for_Martini(void){}
  
  template <class InputIterator>
  inline ConformationType operator()(int dimension, InputIterator begin, InputIterator end)
  {
    ConformationType C(dimension, begin, end);
    //From here, based on the atoms and their residue, build the pseudo atoms in Martini model
    std::string res_name = s_atom_names[0].first;
    for(unsigned i = 0; i < s_atom_names.size(); i++)
      {
	
      }
    return ConformationType(dimension, begin, end);
  }

  static inline void set_atom_names(const CovalentStructure& S)
  {
    for(typename CovalentStructure::Particles_iterator it = S.particles_begin(); it != S.particles_end(); it++)
      s_atom_names.push_back(std::make_pair(S.get_graph()[*it].res_name, S.get_graph()[*it].atom_name));
  }

};//end class T_Conformation_builder_for_Martini

template <class ConformationType, class CovalentStructure>
std::vector<std::pair<std::string, std::string> > T_Conformation_builder_for_Martini<ConformationType, CovalentStructure>::s_atom_names;

#endif
