// file main.cpp

#include <iostream>

#include "PDB_sequence_alignment.hpp"

int main (int argc, char **argv)
{
  T_PDB_sequence_alignment<Emboss_needle_markx10_alignment_traits> alignment;
  alignment.parse_command_line(argc, argv);
  alignment.align();

  unsigned match = alignment.get_number_of_residue_matches()
    , mismatch = alignment.get_number_of_residue_mismatches()
    , gmismatch = alignment.get_number_of_residue_gap_mismatches()
    , total = match + mismatch + gmismatch;
  // identity proportion
  std::cout << "# Identity: " <<  float(match) / total<< std::endl;
  std::cout << std::endl << "# Atom matches" << std::endl;
  std::vector<std::pair<unsigned, unsigned> > atom_matches = alignment.get_atom_matches();

  // std::vector<char> chains_ids = alignment.get_chain_ids();
  // std::cout << "# " << chains_ids[0] << " " << chains_ids[1]  << std::endl;
  for (unsigned i = 0; i < atom_matches.size(); i++)
    {
      std::pair<unsigned, unsigned> p = atom_matches[i];
      std::cout << p.first << " " << p.second  << std::endl;
    }

  /*
  // DEBUG
  std::cout << "# residue matches: " <<  alignment.get_number_of_residue_matches()  << std::endl;
  std::cout << "# residue mismatches: " << alignment.get_number_of_residue_mismatches()  << std::endl;
  std::cout << "# residue gap_mismatches: " << alignment.get_number_of_residue_gap_mismatches()  << std::endl;
  std::cout << "# atom matches: " << alignment.get_number_of_atom_matches()  << std::endl;
  
  std::cout << "Residue matches" << std::endl;
  std::vector<std::pair<char, char> > residue_matches = alignment.get_residue_matches();
  for (unsigned i = 0; i < residue_matches.size(); i++)
    {
      std::cout << residue_matches[i].first << " <-> " << residue_matches[i].second << std::endl;
    } 
  std::cout << "Residue mismatches" << std::endl;
  std::vector<std::pair<char, char> > residue_mismatches = alignment.get_residue_mismatches();
  for (unsigned i = 0; i < residue_mismatches.size(); i++)
    {
      std::cout << residue_mismatches[i].first << " <-> " << residue_mismatches[i].second << std::endl;
    } 
  std::cout << "Residue gap mismatches" << std::endl;
  std::vector<std::pair<char, char> > residue_gap_mismatches = alignment.get_residue_gap_mismatches();
  for (unsigned i = 0; i < residue_gap_mismatches.size(); i++)
    {
      std::cout << residue_gap_mismatches[i].first << " <-> " << residue_gap_mismatches[i].second << std::endl;
    } 

  std::cout << std::endl << "Atom matches" << std::endl;
  std::vector<std::pair<unsigned, unsigned> > atom_matches = alignment.get_atom_matches();
  for (unsigned i = 0; i < atom_matches.size(); i++)
    {
      std::pair<unsigned, unsigned> p = atom_matches[i];
      std::cout << p.first << " <-> " << p.second  << std::endl;
    }
  */

  return 0;
}
