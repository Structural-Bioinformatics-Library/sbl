#include <iostream>

#include <SBL/CSB/Molecular_covalent_structure_builder_for_protein_martini.hpp>

#include <SBL/IO/Molecular_covalent_structure_loader.hpp>

#include "Force_field_coarse_Martini.hpp"

typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_protein_martini<Covalent_structure_base> Default_molecular_covalent_structure_builder_martini;

typedef SBL::IO::T_Molecular_covalent_structure_loader<Default_molecular_covalent_structure_builder_martini> Covalent_structure_loader_martini;

// usage: example_molecular_potential_energy_Martini.exe structure.pdb martini.xml
int main(int argc, char *argv[])
{
  if (argc < 3) {
    std::cerr << "usage: " << argv[0] << " structure.pdb martini.xml" << std::endl;
    return 1;
  }

  //First loads the full covalent structure for computing the Martini coarse grain model.
  Covalent_structure_loader structure_loader_full;
  structure_loader_full.set_loaded_file_paths({argv[1]});
  structure_loader_full.set_coarse_level(0);//Full structure
  structure_loader_full.set_loaded_hydrogens(true);
  structure_loader_full.load(false);
  if(structure_loader_full.get_molecular_covalent_structures().empty()) {
    std::cerr << argv[1] << ": covalent structure not built" << std::endl;
    return 1;
  }
  Conformation_builder::set_full_covalent_structure(structure_loader_full.get_molecular_covalent_structures()[0]);

  //TODO : Le mapping est particulier pour Martini !! A REVOIR
  
  //Then loads the covalent structure for Martini model.
  Covalent_structure_loader_martini structure_loader;
  structure_loader.set_loaded_file_paths({argv[1]});
  structure_loader.set_coarse_level(3);//Martini coarse grain mode
  structure_loader.set_loaded_hydrogens(true);
  structure_loader.load(true, std::cout);
  if(structure_loader.get_molecular_covalent_structures().empty()) {
    std::cerr << argv[1] << ": Martini covalent structure not built" << std::endl;
    return 1;
  }
  Covalent_structure_base S_base = structure_loader.get_molecular_covalent_structures()[0];
  std::cerr << "number of particles: " << S_base.get_number_of_particles() << std::endl;

  //The loader places a particle only where an atom of the file matches it, which a Martini bead
  //never does. The conformation builder computes the beads residue by residue, backbone bead
  //first, in the order the covalent structure builds them: the i th bead takes the i th position.
  int position = 0;
  for(auto it = S_base.particles_begin(false); it != S_base.particles_end(false); ++it)
    S_base.set_particle_linear_position(*it, position++);
  //Loads a conformation file.
  Conformations_loader conformation_loader;
  Conformations_loader::Molecular_system_loader& msl = conformation_loader.get_molecular_system_loader();
  msl.set_loaded_file_paths({argv[1]});
  msl.set_loaded_hydrogens(true);
  conformation_loader.load(true, std::cout);
  if(conformation_loader.get_conformations().empty()) {
    std::cerr << argv[1] << ": no conformation loaded" << std::endl;
    return 1;
  }
  std::cerr << "number of conformations: " << conformation_loader.get_conformations()[0].size() << std::endl;
  
  //Loads force field parameters.
  Potential_energy_parameters_loader parameters;
  parameters.set_file_name(argv[2]);
  //Usually angles in FF parameters are specified in degree
  parameters.set_parameters_Martini();
  parameters.load(true);

  //The covalent structure the energy works on, with its parameters. The energies take a vector of
  //covalent structures and a vector of conformations: here, one of each
  const std::vector<Covalent_structure> Ss = {Covalent_structure(S_base, parameters)};

  // Potential_energy_bonded calculator_bonded;
  Bond_length_contribution blc;
  Bond_angle_contribution bac;
  Dihedral_angle_contribution tac;
  Potential_energy_non_bonded calculator_non_bonded;
  for(const Conformation& C : conformation_loader.get_conformations()[0])
    {
      const std::vector<Conformation> Cs(1, C);
      Molar_energy bl = blc(Cs, Ss);
      Molar_energy ba = bac(Cs, Ss);
      Molar_energy ta = tac(Cs, Ss);
      Molar_energy nb = calculator_non_bonded(Cs, Ss);
      std::cout << std::setprecision(20);
      std::cout << "bonds        : " << bl << std::endl;
      std::cout << "angles       : " << ba << std::endl;
      std::cout << "propers      : " << ta << std::endl;
      std::cout << "non-bonded   : " << nb << std::endl;
      std::cout << "Total        : " << (bl + ba + ta + nb) << std::endl;
    }

  return 0;
}
