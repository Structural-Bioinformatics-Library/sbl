//! \sbl_add_program_to_Applications{sbl-sse-dssp.exe, Loads a PDB/mmCIF file and writes the DSSP secondary structure of its polypeptide chains as a legacy DSSP file (the format of mkdssp), Secondary_structure_identification}

#include <algorithm>
#include <array>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include <boost/program_options.hpp>

// From Atom to Protein
#include <SBL/CSB/Protein_representation_instantiations.hpp>

#include <SBL/CSB/SSE_DSSP4.hpp>
#include <SBL/IO/SSE_DSSP4_legacy_writer.hpp>

typedef SBL::CSB::Protein_representation_HIT                                   Protein_representation;
typedef SBL::CSB::Protein_loader_HIT                                           Protein_loader;

typedef Protein_representation::Polypeptide_chain                              Polypeptide_chain;

struct Options
{
  std::string output;     // empty: standard output
  int min_pp_stretch = 3; // as mkdssp
};

void parse_command_line(int argc, char* argv[], Protein_loader& loader, Options& options)
{
  boost::program_options::options_description description("Options");

  bool help = false;

  description.add_options()
    ("help,h", boost::program_options::bool_switch(&help)->implicit_value(true)->default_value(false), "Print this help message")
    ("output,o", boost::program_options::value<std::string>(&options.output),
     "DSSP file to write, in the legacy format of mkdssp (default: standard output).")
    ("min-pp-stretch", boost::program_options::value<int>(&options.min_pp_stretch)->default_value(3),
     "Minimal number of residues in a PPII helix: 2 or 3.");

  description.add(loader.add_options());

  boost::program_options::variables_map vm;
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(argc == 1 || help)
    {
      std::cout << description << std::endl;
      exit(EXIT_SUCCESS);
    }

  // A chain with missing residues is still given to DSSP, which reports the breaks.
  loader.get_molecular_covalent_structure_loader().set_allow_incomplete_chains(true);
}

// A residue being read: its backbone atoms and the serial number of the record each one comes from.
struct Read_residue
{
  SBL::CSB::DSSP4_residue residue;
  std::array<int, 4> serial = {{-1, -1, -1, -1}};
  int first_serial = -1; // of all its atoms: where the residue is in the file
};

typedef std::array<int, 3> Residue_key; // chain, sequence number, insertion code

// Reads the backbone of every residue of the chain. The loader keeps one alternate location per atom
// (options --alternate and --occupancy-policy); were an atom given twice, its last record is kept.
void collect_residues(Polypeptide_chain& P, std::map<Residue_key, Read_residue>& residues)
{
  for(Polypeptide_chain::Residues_iterator it = P.residues_begin(); it != P.residues_end(); it++)
    {
      const Residue_key key = {{P.get_chain_id(), static_cast<int>(it->residue_sequence_number()), it->insertion_code()}};
      Read_residue& read = residues[key];
      read.residue.chain_id = P.get_chain_id();
      read.residue.residue_seq = it->residue_sequence_number();
      read.residue.insertion_code = it->insertion_code();
      read.residue.residue_name = it->residue_name();

      std::array<double, 3>* const coordinates[4] = {&read.residue.N, &read.residue.CA, &read.residue.C, &read.residue.O};
      for(auto at = it->atoms_begin(); at != it->atoms_end(); at++)
        {
          const int number = at->atom_serial_number();
          if(read.first_serial < 0 || number < read.first_serial)
            read.first_serial = number;
          std::string name = at->atom_name();
          name.erase(0, name.find_first_not_of(' '));
          name.erase(name.find_last_not_of(' ') + 1);
          const int slot = name == "N" ? 0 : name == "CA" ? 1 : name == "C" ? 2 : name == "O" ? 3 : -1;
          if(slot < 0 || number < read.serial[slot])
            continue;
          read.serial[slot] = number;
          *coordinates[slot] = {{CGAL::to_double(at->x()), CGAL::to_double(at->y()), CGAL::to_double(at->z())}};
        }
    }
}

int main(int argc, char* argv[])
{
  Protein_loader loader;
  Options options;
  parse_command_line(argc, argv, loader, options);

  // The log of the loader goes to the standard error: the standard output may be the DSSP file.
  if(!loader.load(true, std::cerr) || loader.get_protein_representations().size() == 0)
    return EXIT_FAILURE;

  Protein_representation& protein = *(loader.get_protein_representations()[0]);
  std::map<Residue_key, Read_residue> read_residues;
  for(Protein_representation::Polypeptide_chains_iterator it = protein.chains_begin(); it != protein.chains_end(); it++)
    collect_residues(it->second, read_residues);

  // Residues with N, CA, C and O, in the order of the file.
  std::vector<const Read_residue*> ordered;
  for(const auto& key_and_residue : read_residues)
    {
      const Read_residue& read = key_and_residue.second;
      if(read.serial[0] >= 0 && read.serial[1] >= 0 && read.serial[2] >= 0 && read.serial[3] >= 0)
        ordered.push_back(&read);
    }
  std::sort(ordered.begin(), ordered.end(),
            [](const Read_residue* a, const Read_residue* b) { return a->first_serial < b->first_serial; });
  std::vector<SBL::CSB::DSSP4_residue> residues;
  for(const Read_residue* read : ordered)
    residues.push_back(read->residue);
  if(residues.empty())
    {
      std::cerr << "No residue with N, CA, C and O was loaded." << std::endl;
      return EXIT_FAILURE;
    }

  SBL::CSB::SSE_DSSP4 dssp;
  dssp.min_pp_stretch = options.min_pp_stretch;
  std::vector<SBL::CSB::DSSP4_annotation> annotations;
  SBL::CSB::DSSP4_statistics statistics;
  std::string error;
  if(!dssp.compute(residues, annotations, error, &statistics))
    {
      std::cerr << error << std::endl;
      return EXIT_FAILURE;
    }

  if(options.output.empty())
    SBL::IO::write_dssp_legacy(std::cout, residues, annotations, statistics);
  else
    {
      std::ofstream out(options.output);
      if(!out)
        {
          std::cerr << "Cannot write " << options.output << std::endl;
          return EXIT_FAILURE;
        }
      SBL::IO::write_dssp_legacy(out, residues, annotations, statistics);
    }
  return EXIT_SUCCESS;
}
