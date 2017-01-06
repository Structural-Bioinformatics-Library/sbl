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

#ifndef _COVALENT_STRUCTURE_BUILDER_FOR_BLN69_HPP_
#define _COVALENT_STRUCTURE_BUILDER_FOR_BLN69_HPP_

/** \file examples/Molecular_potential_energy/Covalent_structure_builder_for_BLN69.hpp
   \brief Functor building the BLN69 covalent structure.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/

template <class CovalentStructure>
class T_Covalent_structure_builder_for_BLN69
{
public:
  
  
  inline void operator()(CovalentStructure& S)const
  {
    for(int i = 0; i < 69; i++)
      {
	if(i < 9 || i == 13 || i == 15 || i == 17 || i == 19 || (i > 22 && i < 32) || i == 36 || i == 38 || i == 40 || i == 42 || (i > 45 && i < 55) || i == 59 || i == 61 || i == 63 || i == 65 || i == 67)
	  S.add_particle("B-ASX");
	if(i == 12 || i == 14 || i == 16 || i == 18 || i == 35 || i == 37 || i == 39 || i == 41 || i == 58 || i == 60 || i == 62 || i == 64 || i == 66 || i == 68)
	  S.add_particle("L-LEU");
	if(i == 9 || i == 10 || i == 11 || i == 20 || i == 21 || i == 22 || i == 32 || i == 33 || i == 34 || i == 43 || i == 44 || i == 45 || i == 55 || i == 56 || i == 57)
	  S.add_particle("N-ASN");
	if(i > 0)
	  S.add_bond(i-1, i);
      }
  }
    
};//end class T_Covalent_structure_builder_for_BLN69

#endif
