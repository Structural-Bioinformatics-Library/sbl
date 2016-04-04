// file main.cpp

#include <iostream>
#include <string>
#include <boost/program_options.hpp>

#include "Seqan_sequence_alignment_traits.hpp"
#include "sequences_alignment.hpp"
#include "PDB_residues_and_atoms_matching.hpp"

int main (int argc, char **argv)
{
  PDB_residues_and_atoms_matching<T_sequences_alignment<Seqan_sequence_alignment_traits > > matcher;
  matcher.parse_command_line(argc, argv);
  matcher.align();
  matcher.write_atom_matchings();
  matcher.write_residue_matchings();
  std::cout << matcher.get_match_proportion() << std::endl;

  return 0;
}
