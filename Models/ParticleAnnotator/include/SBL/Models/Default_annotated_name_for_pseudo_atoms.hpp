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
#ifndef _SBL_MODELS_DEFAULT_ANNOTATED_NAME_FOR_PSEUDO_ATOMS_HPP_
#define _SBL_MODELS_DEFAULT_ANNOTATED_NAME_FOR_PSEUDO_ATOMS_HPP_


namespace SBL
{

  namespace Models
  {

    struct Default_annotated_name_for_pseudo_atoms
    {
      template <class Map>
      inline void operator()(Map& annotated_names_map)const
      {
	annotated_names_map["ALA"]    = "ALA";
	annotated_names_map["VAL"]    = "VAL";
	annotated_names_map["LEU"]    = "LEU";
	annotated_names_map["ILE"]    = "ILE";
	annotated_names_map["CYS"]    = "CYS";
	annotated_names_map["MET"]    = "MET";
	annotated_names_map["MSE"]    = "MSE";
	annotated_names_map["PRO"]    = "PRO";
	annotated_names_map["PHE"]    = "PHE";
	annotated_names_map["TYR"]    = "TYR";
	annotated_names_map["TRP"]    = "TRP";
	annotated_names_map["ASP"]    = "ASP";
	annotated_names_map["ASN"]    = "ASN";
	annotated_names_map["GLU"]    = "GLU";
	annotated_names_map["GLN"]    = "GLN";
	annotated_names_map["HIS"]    = "HIS";
	annotated_names_map["SER"]    = "SER";
	annotated_names_map["THR"]    = "THR";
	annotated_names_map["ARG"]    = "ARG";
	annotated_names_map["LYS"]    = "LYS";
	annotated_names_map["GLY"]    = "GLY";
      }
    };

  }

}

#endif
