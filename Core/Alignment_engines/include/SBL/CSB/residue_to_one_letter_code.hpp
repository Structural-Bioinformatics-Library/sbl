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
//
#ifndef _SBL_SCB_RESIDUE_TO_ONE_LETTER_CODE_HPP_
#define _SBL_SCB_RESIDUE_TO_ONE_LETTER_CODE_HPP_


/**
   \file include/SBL/CSB/residue_to_one_letter_code.hpp
   \brief converter from 3 letters to 1 letter code for residues.
   \author Frederic Cazals and Tom Dreyfus and Romain Tetley
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

namespace SBL
{

  namespace CSB
  {

    template<class Residue>
    char residue_to_one_letter_code(const Residue& res)
    {
      std::string name = res.residue_name();
      if(name.compare("ALA") == 0)
	return 'A';
      else if(name.compare("ARG") == 0)
	return 'R';
      else if(name.compare("ASN") == 0)
	return 'N';
      else if(name.compare("ASP") == 0)
	return 'D';
      else if(name.compare("ASX") == 0)
	return 'B';
      else if(name.compare("CYS") == 0)
	return 'C';
      else if(name.compare("GLU") == 0)
	return 'E';
      else if(name.compare("GLN") == 0)
	return 'Q';
      else if(name.compare("GLX") == 0)
	return 'Z';
      else if(name.compare("GLY") == 0)
	return 'G';
      else if(name.compare("HIS") == 0)
	return 'H';
      else if(name.compare("ILE") == 0)
	return 'I';
      else if(name.compare("LEU") == 0)
	return 'L';
      else if(name.compare("LYS") == 0)
	return 'K';
      else if(name.compare("MET") == 0)
	return 'M';
      else if(name.compare("PHE") == 0)
	return 'F';
      else if(name.compare("PRO") == 0)
	return 'P';
      else if(name.compare("SER") == 0)
	return 'S';
      else if(name.compare("THR") == 0)
	return 'T';
      else if(name.compare("TRP") == 0)
	return 'W';
      else if(name.compare("TYR") == 0)
	return 'Y';
      else if(name.compare("VAL") == 0)
	return 'V';
      else
	return 'X';
    }

  } // end namespace CSB
} // end namespace SBL

#endif
