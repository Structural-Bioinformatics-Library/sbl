// file main.cpp

#include "PDB_sequence_alignment.hpp"
#include "Seqan_sequence_alignment_traits.hpp"


int main (int argc, char **argv)
{
  T_PDB_sequence_alignment<Seqan_sequence_alignment_traits> alignment;
  
  alignment.parse_command_line(argc, argv);
  alignment.align();

  alignment.write_atom_matchings();
  alignment.write_residue_matchings();
    
  return 0;
}
