#include <iostream>

#include <SBL/CSB/Molecular_covalent_structure_builder_for_protein_martini.hpp>

#include <SBL/IO/Molecular_covalent_structure_loader.h>

#include "Force_field_coarse_Martini.hpp"

typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_protein_martini<
    SBL::CSB::T_Molecular_covalent_structure<
        SBL::CSB::T_Particle_info_for_proteins<
            SBL::Models::T_Atom_with_hierarchical_info_traits<
                CGAL::Exact_predicates_inexact_constructions_kernel,
                SBL::CSB::Default_system_items>>>>
Default_molecular_covalent_structure_builder_martini;

typedef SBL::IO::T_Molecular_covalent_structure_loader<Default_molecular_covalent_structure_builder_martini> Covalent_structure_loader_martini;

int main(int argc, char *argv[])
{
  if(argc < 3) {
    return -1;
  }

  //First loads the full covalent structure for computing the Martini coarse grain model.
  Covalent_structure_loader structure_loader_full;
  structure_loader_full.set_loaded_file_paths({argv[1]});
  structure_loader_full.set_coarse_level(0);//Full structure
  structure_loader_full.set_loaded_hydrogens(true);
  structure_loader_full.load(false);
  Conformation_builder::set_full_covalent_structure(structure_loader_full.get_molecular_covalent_structures()[0]);

  //TODO : Le mapping est particulier pour Martini !! A REVOIR
  
  //Then loads the covalent structure for Martini model.
  Covalent_structure_loader_martini structure_loader;
  structure_loader.set_loaded_file_paths({argv[1]});
  structure_loader.set_coarse_level(3);//Martini coarse grain mode
  structure_loader.set_loaded_hydrogens(true);
  structure_loader.load(true, std::cout);
  const Covalent_structure& S = structure_loader.get_molecular_covalent_structures()[0];
  std::cerr << "S.get_number_of_particles(): " << S.get_number_of_particles() << std::endl;
  //Loads a conformation file.
  Conformations_loader conformation_loader;
  Conformations_loader::Molecular_system_loader& msl = conformation_loader.get_molecular_system_loader();
  msl.set_loaded_file_paths({argv[1]});
  msl.set_loaded_hydrogens(true);
  conformation_loader.load(true, std::cout);
  std::cerr << "conformation_loader.get_conformations()[0].size(): " << conformation_loader.get_conformations()[0].size() << std::endl;
  
  //Loads force field parameters.
  Potential_energy_parameters parameters;
  parameters.set_file_name(argv[2]);
  //Usually angles in FF parameters are specified in degree
  parameters.set_is_degree(true);
  parameters.set_is_nanometer(false);
  parameters.set_is_kilojoule(false);
  parameters.load(true);
  
  // Potential_energy_bonded calculator_bonded;
  Bond_length_contribution blc;
  Bond_angle_contribution bac;
  Dihedral_angle_contribution tac;
  Potential_energy_non_bonded calculator_non_bonded;
  for(unsigned i = 0; i <  conformation_loader.get_conformations()[0].size(); i++)
    {
      Molar_energy bl = blc(conformation_loader.get_conformations()[0][i], S);
      Molar_energy ba = bac(conformation_loader.get_conformations()[0][i], S);
      Molar_energy ta = tac(conformation_loader.get_conformations()[0][i], S);
      Molar_energy nb = calculator_non_bonded(conformation_loader.get_conformations()[0][i], S);
      std::cout << std::setprecision(20);
      std::cout << "bonds        : " << bl << std::endl;
      std::cout << "angles       : " << ba << std::endl;
      std::cout << "propers      : " << ta << std::endl;
      std::cout << "non-bonded   : " << nb << std::endl;
      std::cout << "Total        : " << (bl + ba + ta + nb) << std::endl;
    }

  return 0;
}
