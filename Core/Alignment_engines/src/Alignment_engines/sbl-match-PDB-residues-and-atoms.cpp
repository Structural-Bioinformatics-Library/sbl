//! \sbl_add_program_to_Core{sbl-match-PDB-residues-and-atoms.exe, Matches two sequences of residues\, then matches the atoms of each matched residues, Alignment_engines}

#include <iostream>
#include <string>
#include <boost/program_options.hpp>

#include <SBL/CSB/Residues_coding_converters.hpp>

#include "PDB_residues_and_atoms_matching.hpp"

int main (int argc, char **argv)
{
  PDB_residues_and_atoms_matching matcher;
  matcher.parse_command_line(argc, argv);
  matcher.align();
  return 0;
}
