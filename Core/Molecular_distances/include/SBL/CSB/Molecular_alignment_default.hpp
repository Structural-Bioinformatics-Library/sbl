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
#ifndef _SBL_CSB_MOLECULAR_ALIGNMENT_DEFAULT_HPP_
#define _SBL_CSB_MOLECULAR_ALIGNMENT_DEFAULT_HPP_


/** \file Molecular_alignment_default.hpp
   \brief Make an alignment between two molecules with the same numbers of atoms, with the same order.
   \author T. Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  
*/


namespace SBL
{

  namespace CSB
  {

    //List of classes 
    class Molecular_alignment_default;

    /**
       \sbl_add_package_main_class{Molecular_distances, Molecular_alignment_default,
       Make an alignment between two molecules with the same numbers of atoms\, with the same order.,
       \details Make an alignment between two molecules with the same numbers of atoms\, with the same order.
       }
    */
    class Molecular_alignment_default
    {

    public:
    
      typedef Molecular_alignment_default Self;

    public: 

      inline unsigned operator()(unsigned i, bool first_to_second = true)const
      {
	return i;
      }
  
    };//end struct Molecular_alignment_default
  
  }//end namespace CSB
  
}//end namespace SBL

#endif


