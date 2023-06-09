//! \sbl_add_program_to_Core{sbl-match-PDB-residues-and-atoms.exe, Matches two sequences of residues\, then matches the atoms of each matched residues, Alignment_engines}

#include <iostream>
#include <string>
#include <boost/program_options.hpp>

#include <SBL/CSB/Multiple_sequence_alignment_DS.hpp>


typedef SBL::CSB::T_Multiple_sequence_alignment_DS<std::string, SBL::CSB::Nucleotide_code, float> MSA_Nucl;
typedef SBL::CSB::T_Multiple_sequence_alignment_DS<std::string, SBL::CSB::Residue_one_letter_code, float> MSA_one_letter_code;
typedef SBL::CSB::T_Multiple_sequence_alignment_DS<std::string, SBL::CSB::Residue_three_letter_code, float> MSA_type_three_letter_code;

int main (int argc, char **argv)
{
  
  MSA_one_letter_code msa;

  std::cout << argc;

  if (argc == 4){
    msa = MSA_one_letter_code(std::stoi(std::string(argv[2])), std::stoi(std::string(argv[3])));
  }
  else if (argc == 2){
        msa = MSA_one_letter_code();
  }
  else {
    std::cout << "Incorrect number of argument\n";
    exit(0);
  }

  std::cout << argv[1]<<"\n\n\n";

  if (msa.load(std::string(argv[1]))) {
    msa.print();
    msa.print_alignment_index_to_chain_index();
  }

/*
  PDB_residues_and_atoms_matching matcher;
  matcher.parse_command_line(argc, argv);
  matcher.align();
*/
  return 0;
}
