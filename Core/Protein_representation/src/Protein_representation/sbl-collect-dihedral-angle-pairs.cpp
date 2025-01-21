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
/*
typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                               Particle_traits;
typedef typename Particle_traits::Molecular_system                                        Molecular_system;
typedef SBL::CSB::T_Particle_info_for_biomolecules<Particle_traits>                       Particle_info;
typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                           Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;
typedef std::vector<double>                                                               Conformation;
typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;
typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation> Protein_representation;
typedef SBL::CSB::T_Molecular_primitive_internal_coordinates<Conformation, Covalent_structure>  Internal_coordinates;
*/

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
 
  for(Protein_representation::Polypeptide_chains_iterator it = prot.chains_begin(); it != prot.chains_end(); it++){
    Polypeptide_chain_representation& chain = it->second;    

    Polypeptide_chain_representation::Residues_iterator prevres = chain.residues_begin();
    Polypeptide_chain_representation::Residues_iterator res = chain.residues_begin();
    res++;
    res++;
    prevres++;

    for(; std::next(res) != chain.residues_end(); res++, prevres++){
      if ((*res).residue_sequence_number() != (*prevres).residue_sequence_number() + 1)
        continue;

/*      for (Polypeptide_chain_representation::Residue_atoms_iterator it = chain.atoms_begin(*res); it != chain.atoms_end(*res); it++){
        std::cout << "EJOWI" << std::endl;
        std::cout << (*it).atom_name() << std::endl;
      }
  */    std::string name = "CA";
      std::cout << chain.get_atom(name, *res).atom_name() << std::endl;


      std::string resname1 = (*prevres).residue_name();
      std::string resname2 = (*res).residue_name();
      int resn1 = (*prevres).residue_sequence_number();
      int resn2 = (*res).residue_sequence_number();

      double phi1 = chain.get_phi_angle(*prevres);
      double psi1 = chain.get_psi_angle(*prevres);
      double omega1 = chain.get_omega_angle(*prevres);
      Polypeptide_chain_representation::Chi_iterator chi_angles_1 = chain.chi_angles_begin(*prevres);

      double phi2 = chain.get_phi_angle(*res);
      double psi2 = chain.get_psi_angle(*res);
      double omega2 = chain.get_omega_angle(*res);
      Polypeptide_chain_representation::Chi_iterator chi_angles_2 = chain.chi_angles_begin(*res);

/*
      std::cout << "resname1 " << resname1 << " resn " << resn1 << std::endl;
      std::cout << "resname2 " << resname2 << " resn " << resn2 << std::endl;


      std::cout << "phi1 " << phi1 << std::endl;
      std::cout << "psi1 " << psi1 << std::endl;
      std::cout << "omega1 " << omega1 << std::endl;



      int i = 1;
      for (Polypeptide_chain_representation::Chi_iterator it = chi_angles_1; it != chain.chi_angles_end(*prevres); it++, i++){
        std::cout << "chi1_" << i << " " << (*it).get_dihedral_angle() << std::endl;
      }

      std::cout << "phi2 " << phi2 << std::endl;
      std::cout << "psi2 " << psi2 << std::endl;
      std::cout << "omega2 " << omega2 << std::endl;

      i = 1;
      for (Polypeptide_chain_representation::Chi_iterator it = chi_angles_2; it != chain.chi_angles_end(*res); it++, i++){
        std::cout << "chi2_" << i << " " << (*it).get_dihedral_angle() << std::endl;
      }


      std::cout << std::endl;
*/

      std::string dirpath = "angle_values/" + resname1 + "_" + resname2;
      std::filesystem::create_directory(dirpath);
      std::ofstream outfile;

      outfile.open(dirpath + "/" + protein_name, std::ios_base::app); // append instead of overwrite

      outfile << phi1 << ',' << psi1 << ',' << omega1;
      for (Polypeptide_chain_representation::Chi_iterator it = chi_angles_1; it != chain.chi_angles_end(*prevres); it++){
        outfile << ',' << (*it).get_dihedral_angle();
      }

      outfile << ',' << phi2 << ',' << psi2 << ',' << omega2;
      for (Polypeptide_chain_representation::Chi_iterator it = chi_angles_2; it != chain.chi_angles_end(*res); it++){
        outfile << ',' << (*it).get_dihedral_angle();
      }

      outfile << std::endl;
      outfile.close();
    }
  }

  return 0;

}

