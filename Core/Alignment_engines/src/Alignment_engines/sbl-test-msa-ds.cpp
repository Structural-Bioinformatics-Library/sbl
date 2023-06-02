//! \sbl_add_program_to_Core{sbl-match-PDB-residues-and-atoms.exe, Matches two sequences of residues\, then matches the atoms of each matched residues, Alignment_engines}

#include <iostream>
#include <string>
#include <boost/program_options.hpp>

#include <SBL/CSB/Multiple_sequence_alignment_DS.hpp>


int main (int argc, char **argv)
{
  typedef SBL::CSB::T_Multiple_sequence_alignment_DS<std::string, char, float> MSA_type;
  typedef SBL::CSB::T_Multiple_sequence_alignment_DS<std::string, std::string, float> MSA_type_three_letter_code;
  
  MSA_type msa(5, 50);// 5 sequences of length 50
  msa.load("pipo");
  
/*
  PDB_residues_and_atoms_matching matcher;
  matcher.parse_command_line(argc, argv);
  matcher.align();
*/
  return 0;
}
