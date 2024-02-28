// Copyright (c) 2008-2018 Inria Sophia Antipolis - Méditerranée (France).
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
//
//

#ifndef _SBL_RESIDUES_CODING_CONVERTERS_HPP_
#define _SBL_RESIDUES_CODING_CONVERTERS_HPP_

#include <boost/assign/list_of.hpp>

namespace SBL
{
  namespace CSB
  {

class Three_letters_to_one_letter_aa_code
{
private:
  // amino-acid three letters code to one letter code
  const static std::map<std::string, char> _t_to_o;

public:
  static char convert(const std::string &tlc);

};
  
const std::map<std::string, char>
Three_letters_to_one_letter_aa_code::_t_to_o = 
  boost::assign::map_list_of("ALA",'A') ("CYS",'C') ("ASP",'D') 
  ("GLU",'E') ("PHE",'F') ("GLY",'G') ("HIS",'H') ("ILE",'I') 
  ("LYS",'K') ("LEU",'L') ("MET",'M') ("ASN",'N') ("PRO",'P') 
  ("GLN",'Q') ("ARG",'R') ("SER",'S') ("THR",'T') ("VAL",'V') 
  ("TRP",'W') ("TYR",'Y');

char
Three_letters_to_one_letter_aa_code::convert(const std::string &tlc)
{
  std::map<std::string, char>::const_iterator it = Three_letters_to_one_letter_aa_code::_t_to_o.find(tlc);
  if (it == Three_letters_to_one_letter_aa_code::_t_to_o.end())
    {
      // std::cerr << "Three_letters_to_one_letter_aa_code::operator() Error: Unknown residue: " 
      // 	  << tlc << std::endl;
      // std::exit(EXIT_FAILURE);
      return 'X';
    }
  return it->second;
}



  }//end namespace GT
}//end namespace CSB

#endif
