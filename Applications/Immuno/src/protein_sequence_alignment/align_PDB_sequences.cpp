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
  std::string outdir_and_prefix = alignment.get_outdir_and_prefix();
  boost::filesystem::path outdir_and_prefix_path(outdir_and_prefix);
  boost::filesystem::path outdir = outdir_and_prefix_path.parent_path();
  
  if (! boost::filesystem::is_directory(outdir)) // && ! outdir.empty())
    {
      std::cerr << "Error: output directory < " << outdir << " > does not exist" << std::endl;
      exit(EXIT_FAILURE);
      // boost::filesystem::create_directory(outdir_and_prefix_path.parent_path());
    }
  

  std::vector<char> chains_ids = alignment.get_chain_ids();

  std::stringstream ss;
  ss << outdir_and_prefix << "atom_matchings.txt";
  std::string atom_matchings_filename = ss.str();
  ss.str(""); ss.clear();
  ss << outdir_and_prefix << "residue_matchings.txt";
  std::string residue_matchings_filename = ss.str();

  std::ofstream atoms_ofs(atom_matchings_filename.c_str());
  assert(atoms_ofs.good);
  std::ofstream residues_ofs(residue_matchings_filename.c_str());
  assert(residues_ofs.good);

  // std::cout << "Output files: " << std::endl;
  // std::cout << "  " <<  atom_matchings_filename << std::endl;
  // std::cout << "  " <<  residue_matchings_filename << std::endl;
  
  std::vector<std::pair<unsigned, unsigned> > atom_matches = alignment.get_atom_matches();
  std::vector<std::pair<std::string, std::string> > residue_matches =  alignment.get_residue_seq_pos_matches();
 
  unsigned match = alignment.get_number_of_residue_matches();
  unsigned mismatch = alignment.get_number_of_residue_mismatches();
  unsigned gmismatch = alignment.get_number_of_residue_gap_mismatches();
  unsigned total = match + mismatch + gmismatch;

  // identity proportion
  atoms_ofs << "# Identity: " <<  float(match) / total<< std::endl;
  atoms_ofs << std::endl << "# Atom matches" << std::endl;

  for (unsigned i = 0; i < atom_matches.size(); i++)
    {
      std::pair<unsigned, unsigned> p = atom_matches[i];
      atoms_ofs << p.first << " " << p.second  << std::endl;
    }

  residues_ofs << "# chains " << chains_ids[0] << " " << chains_ids[1]  << std::endl; 

  for (unsigned i = 0; i < residue_matches.size(); i++)
    {
      std::pair<std::string, std::string> p = residue_matches[i];
      residues_ofs << p.first << " " << p.second  << std::endl;
    }

  // DEBUG
  // for (unsigned i = 0; i < alignment.residue_matches.size(); i++)
  //   {
  //     std::cout << alignment.residue_matches[i].first << " "
  // 		<< alignment.residue_matches[i].second << std::endl;
  //   }
  
  atoms_ofs.close();
  residues_ofs.close();

    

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
