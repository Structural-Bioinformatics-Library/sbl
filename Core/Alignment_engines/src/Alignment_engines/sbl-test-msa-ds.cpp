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
  unsigned valid_threshold = 0;

  if (argc == 3){
    valid_threshold = std::stoi(argv[2]);
  }
  if (argc != 2 && argc != 3) {
    std::cout << "Incorrect number of argument\n";
    return 0;
  }

  std::cout << "Valid threshold set to " << valid_threshold << "\n";
  std::cout << "MSA file set to " << argv[1]<<"\n\n" << std::endl;


  if (! msa.load(std::string(argv[1]))) {
    return 0;
  }


  std::cout << "MSA\n";
  msa.print();
  std::cout << "\nalignment_index_to_chain_index\n";
  msa.print_alignment_index_to_chain_index();

  msa.setup_valid_alignment(valid_threshold);
  std::cout << "\nvalid_alignment_index_to_chain_index\n";
  msa.print_valid_alignment_index_to_chain_index();

  return 1;
}
