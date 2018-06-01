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
//                 
// Contact       : sbl-contact@inria.fr
//


#ifndef _SBL_CONFORMATION_TO_PDB_HPP_
#define _SBL_CONFORMATION_TO_PDB_HPP_


/**
   \file Conformation_to_PDB.hpp

   \brief  Functor to specialize for printing PDB file of conformations.

   \author Frederic Cazals and Tom Dreyfus

*/

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

namespace SBL
{
    
#ifdef IS_SAMPLE_MOLECULE
  /**
     \sbl_add_package_internal_class{Landscape_explorer,

     \class T_Conformation_to_PDB

     \brief Functor to specialize for printing PDB file of conformations.

     \details Functor to specialize for printing PDB file of conformations.

     \tparam Conformation Representation of a conformation.
     }
  */
  template <typename Conformation>
  class T_Conformation_to_PDB
  {
  public:
    // std::ostream& operator()(const Conformation& C, std::ostream& out)const
    // {
    //   out << "END" << std::endl;
    //   return out;
    // }      
  };
#endif

}//end namespace SBL

#endif
