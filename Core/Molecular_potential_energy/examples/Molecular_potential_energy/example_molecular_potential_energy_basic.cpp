#include <iostream>
#include <vector>

#include <SBL/IO/Molecular_covalent_structure_loader.hpp>
#include <SBL/CSB/Molecular_covalent_structure_instantiations.hpp>
#include <SBL/CSB/Conformation_traits_vector.hpp>
#include <SBL/IO/Conformation_loader.h>
#include <SBL/Models/Unit_system_traits_AKMA.hpp>
#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>
#include <SBL/IO/Potential_energy_parameters_loader.hpp>
#include <SBL/CSB/Molecular_covalent_structure_FF_parameterized_builder.hpp>
#include <SBL/CSB/Molecular_potential_energy.hpp>

// Covalent structure and conformation: a conformation is the vector of the cartesian coordinates
typedef SBL::CSB::MCS_HIT                                                 Covalent_structure_base;
typedef SBL::CSB::MCS_loader_biomols_HIT                                  Covalent_structure_loader;
typedef std::vector<double>                                               Conformation;
typedef SBL::CSB::T_Conformation_builder_cartesian_default<Conformation>  Conformation_builder;
typedef SBL::IO::T_Conformation_loader<Conformation_builder>              Conformations_loader;

// Force field parameters, in the AKMA unit system (angstroms, kcal/mol)
typedef SBL::Models::T_Unit_system_traits_AKMA<double>                    UST_base;
typedef SBL::Models::T_Unit_system_traits_for_potential_energy<UST_base>  Unit_system_traits;
typedef SBL::IO::T_Potential_energy_parameters_loader<Covalent_structure_base, Unit_system_traits, double>  Parameters_loader;

// The covalent structure the energy works on, with the parameters of its tuples of particles, and its builder
typedef SBL::CSB::T_Molecular_covalent_structure_FF_parameterized_builder<Covalent_structure_base, Parameters_loader>  Build_structure_parameters;
typedef Build_structure_parameters::Covalent_structure                                                   Covalent_structure;

// Contributions: the bonded ones, and the Lennard-Jones and Coulomb energies of the non bonded pairs
typedef SBL::CSB::T_Molecular_potential_energy_bonded_contribution<Conformation, Covalent_structure>   Bonded;
typedef SBL::CSB::T_Unbonded_particles_visitor<Covalent_structure>                                     Pairs_visitor;
typedef SBL::CSB::T_Molecular_potential_energy_LJ_and_Coulomb_term<Conformation, Covalent_structure>   LJ_and_Coulomb_term;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Pairs_visitor, LJ_and_Coulomb_term>        Non_bonded;

// The energy: the sum of the contributions
typedef SBL::CSB::T_Molecular_potential_energy<Bonded, Non_bonded>                                     Energy;

// usage: example_molecular_potential_energy_basic.exe structure.pdb amber-ff14sb.xml
int main(int argc, char *argv[])
{
  if(argc < 3) {
    std::cerr << "usage: " << argv[0] << " structure.pdb amber-ff14sb.xml" << std::endl;
    return 1;
  }

  // Load the PDB file: the covalent structure, and the conformation (coordinates)
  Covalent_structure_loader structure_loader;
  structure_loader.set_loaded_file_paths({argv[1]});
  structure_loader.set_loaded_hydrogens(true);
  structure_loader.load(false, std::cout);

  Conformations_loader conformation_loader;
  conformation_loader.get_molecular_system_loader().set_loaded_file_paths({argv[1]});
  conformation_loader.get_molecular_system_loader().set_loaded_hydrogens(true);
  conformation_loader.load(false, std::cout);

  // Load the force field, then build the structure with its parameters
  Parameters_loader parameters_loader;
  parameters_loader.set_file_name(argv[2]);
  parameters_loader.set_parameters_amber();
  parameters_loader.load(false);

  const std::vector<Covalent_structure> Ss = {Covalent_structure(structure_loader.get_molecular_covalent_structures()[0], parameters_loader)};
  const std::vector<Conformation> Cs(1, conformation_loader.get_conformations()[0][0]);

  // Compute the energy and its gradient
  Energy energy;
  Energy::Molar_energy_gradients gradients;  // one vector per structure: 3 derivatives per particle
  Energy::Molar_energy_quantity e = energy(Cs, Ss, gradients);

  std::cout << "energy: " << e << std::endl;
  std::cout << "bonds: " << energy.get_contribution<0>().get_contribution<0>()(Cs, Ss) << std::endl;
  std::cout << "gradient of the first particle (kcal/mol/angstrom):";
  for(unsigned i = 0; i < 3; i++)
    std::cout << " " << Unit_system_traits::value(gradients[0][i]);
  std::cout << std::endl;
  return 0;
}
