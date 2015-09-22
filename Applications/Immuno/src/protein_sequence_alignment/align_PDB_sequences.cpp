// file main.cpp

#include <iostream>
#include <fstream>
#include <sstream>

#include <cstdlib>

#include <boost/filesystem.hpp>

#include "PDB_sequence_alignment.hpp"

int main (int argc, char **argv)
{
  T_PDB_sequence_alignment<Emboss_needle_markx10_alignment_traits> alignment;
  alignment.parse_command_line(argc, argv);
  alignment.align();

  alignment.write_atom_matchings();
  alignment.write_residue_matchings();
    
  return 0;
}
