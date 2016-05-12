//! \sbl_add_program_to_Core{sbl-match-PDB-residues-and-atoms.exe, Matches two sequences of residues\, then matches the atoms of each matched residues, Alignment_engines}

#include <iostream>
#include <string>
#include <boost/program_options.hpp>

#include "PDB_residues_and_atoms_matching.hpp"

int main (int argc, char **argv)
{
  PDB_residues_and_atoms_matching matcher;
  matcher.parse_command_line(argc, argv);
  matcher.align();
  matcher.write_atom_matchings();
  matcher.write_residue_matchings();

  return 0;
}
