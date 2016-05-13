// file main.cpp

#include <iostream>
#include <string>
#include <boost/program_options.hpp>

#include "PDB_residues_and_atoms_matching.hpp"

int main (int argc, char **argv)
{
  PDB_residues_and_atoms_matching matcher;
  matcher.parse_command_line(argc, argv);
  matcher.align();
  return 0;
}
