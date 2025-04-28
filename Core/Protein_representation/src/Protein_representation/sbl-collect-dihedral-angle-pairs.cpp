//! \sbl_add_program_to_Applications{sbl-protein-info.exe, Loads a PDB file and prints a number of statistics about the loaded polypetidic chains, Protein_representation}

#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>
#include <filesystem>
#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>

/*
#include <SBL/CSB/Particle_info_for_biomolecules.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
**/

// The biomols builder, which handles both proteins and NA
// The loader parameterized by the builder
#include <SBL/CSB/Molecular_covalent_structure_builder_biomolecules.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>

#include <SBL/IO/Protein_representation_loader.hpp>
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#include <SBL/CSB/Protein_representation.hpp>
#include <SBL/CSB/Conformation_traits_vector.hpp>

// From Atom to Protein
#include <SBL/CSB/Protein_representation_instantiations.hpp>


typedef SBL::CSB::Protein_representation_HIT                              Protein_representation;
typedef SBL::CSB::Protein_loader_HIT                                      Protein_loader;

typedef typename Protein_representation::Conformation_type Conformation;
typedef typename Protein_representation::Polypeptide_chain Polypeptide_chain;




void parse_command_line(int argc, char *argv[], Protein_loader& loader)
{
  boost::program_options::options_description description("Options");

  bool help = false;
  
  description.add_options()
    ("help,h", boost::program_options::bool_switch(&help)->implicit_value(true)->default_value(false), "Print this help message");

  description.add(loader.add_options());
  
  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(argc == 1 || help)
    {
      std::cout << description << std::endl;
      exit(EXIT_SUCCESS);
    }
}


int main(int argv, char** argc){
  
  Protein_loader loader;
  parse_command_line(argv, argc, loader);
  bool b = loader.load(true, std::cout);
  
  if(!b)
    return -1;

  std::string protein_name = std::filesystem::path(argc[2]).stem();
  std::filesystem::create_directory("angle_values");

  Protein_representation& prot = *(loader.get_protein_representations()[0]); 
  
  unsigned chain_idx = 1;

  for(Protein_representation::Polypeptide_chains_iterator it = prot.chains_begin(); it != prot.chains_end(); it++){
    std::cout << "Chain " << chain_idx << "\n";
    chain_idx++;

    Polypeptide_chain& chain = it->second;    

    Polypeptide_chain::Residues_iterator prevres = chain.residues_begin();
    Polypeptide_chain::Residues_iterator res = chain.residues_begin();
    res++;
    res++;
    prevres++;

    unsigned valid_pairs = 0;
    unsigned total_pairs = 0;

    for(; std::next(res) != chain.residues_end(); res++, prevres++){
      total_pairs++;

      if (((*res).residue_sequence_number() != (*prevres).residue_sequence_number() + 1) || 
         !chain.is_residue_heavy_atoms_embedded(*prevres) || !chain.is_residue_heavy_atoms_embedded(*res))
        continue;
      
      valid_pairs++;

      std::string resname1 = (*prevres).residue_name();
      std::string resname2 = (*res).residue_name();
      
      // inline std::pair<bool, FT> get_phi_angle(const Residue& res) const;
      double phi1 = chain.get_phi_angle(*prevres).second;
      double psi1 = chain.get_psi_angle(*prevres).second;
      double omega1 = chain.get_omega_angle_Cter(*prevres).second;

      Polypeptide_chain::Chi_iterator chi_angles_1 = chain.chi_angles_begin(*prevres);

      double phi2 = chain.get_phi_angle(*res).second;
      double psi2 = chain.get_psi_angle(*res).second;
      double omega2 = chain.get_omega_angle_Cter(*res).second;

      Polypeptide_chain::Chi_iterator chi_angles_2 = chain.chi_angles_begin(*res);

      std::string dirpath = "angle_values/" + resname1 + "_" + resname2;
      std::filesystem::create_directory(dirpath);
      std::ofstream outfile;

      outfile.open(dirpath + "/" + protein_name, std::ios_base::app); // append instead of overwrite

      outfile << phi1 << ',' << psi1 << ',' << omega1;
      for (Polypeptide_chain::Chi_iterator it = chi_angles_1; it != chain.chi_angles_end(*prevres); it++){
        outfile << ',' << (*it).get_dihedral_angle();
      }

      outfile << ',' << phi2 << ',' << psi2 << ',' << omega2;
      for (Polypeptide_chain::Chi_iterator it = chi_angles_2; it != chain.chi_angles_end(*res); it++){
        outfile << ',' << (*it).get_dihedral_angle();
      }

      outfile << std::endl;
      outfile.close();
    }

    std::cout << "Collected " << valid_pairs << " pairs (out of " << total_pairs << ")\n";
  }

  return 0;

}

