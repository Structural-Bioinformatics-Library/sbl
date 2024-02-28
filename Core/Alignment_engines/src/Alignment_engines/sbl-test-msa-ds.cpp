//! \sbl_add_program_to_Core{sbl-match-PDB-residues-and-atoms.exe, Matches two sequences of residues\, then matches the atoms of each matched residues, Alignment_engines}

#include <iostream>
#include <string>
#include <boost/program_options.hpp>
#include <boost/format.hpp>

#include <SBL/CSB/Multiple_sequence_alignment_DS.hpp>
#include <SBL/CSB/Multiple_sequence_alignment_DS_filtered.hpp>

// Possible instantiations
// typedef SBL::CSB::T_Multiple_sequence_alignment_DS<std::string, SBL::CSB::Nucleotide_code, float> MSA_Nucl;
// typedef SBL::CSB::T_Multiple_sequence_alignment_DS<std::string, SBL::CSB::Residue_three_letter_code, float> MSA_type_three_letter_code;


// Test: even residues missing
 class AA_even_index_filter{
 public:
   bool is_missing(unsigned seq_index, unsigned chain_index){return chain_index <= 2;}
 };

// No filter
typedef SBL::CSB::T_Multiple_sequence_alignment_DS<std::string, SBL::CSB::Residue_one_letter_code, float> MSA_one_letter_code;

// Previous filter
typedef SBL::CSB::T_Multiple_sequence_alignment_DS_filtered<std::string, SBL::CSB::Residue_one_letter_code, float, AA_even_index_filter> MSA_one_letter_code_filtered;

int main (int argc, char **argv)
{
  
  MSA_one_letter_code msa;
  MSA_one_letter_code_filtered msa_filtered;
  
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

  // Tests with a plain MSA DS
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  std::cout << "\n\n=== MSA\n";
  if (! msa.load(std::string(argv[1]))) return 0;
  msa.print();
  msa.print_alignment_index_to_sequence_index();
  
  msa.setup_valid_alignment(valid_threshold);
  msa.print_valid_alignment_index_to_sequence_index();
  
  // Tests with a plain MSA DS enriched with an additional filter on seq indices
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  std::cout << "\n\n=== MSA-filtered\n";
  if (! msa_filtered.load(std::string(argv[1]))) return 0;
  msa_filtered.print();
  msa_filtered.print_alignment_index_to_sequence_index();

  AA_even_index_filter aa_filter = AA_even_index_filter();
  msa_filtered.set_unit_filter(& aa_filter);
  msa_filtered.setup_valid_alignment(valid_threshold);
  
  msa_filtered.print_valid_alignment_index_to_sequence_index();
  
  return 1;
}
