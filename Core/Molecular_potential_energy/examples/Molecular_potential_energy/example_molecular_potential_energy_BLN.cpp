#include <iostream>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include "Covalent_structure_builder_for_BLN69.hpp"


#include <SBL/Models/Geometric_conformation_traits.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>

#include <SBL/CSB/Molecular_potential_energy_linear_structure.hpp>
#include <SBL/IO/Potential_energy_parameters.hpp>

//Conformation definition
typedef SBL::Models::T_Geometric_conformation_traits<>         Conformation_traits;
typedef Conformation_traits::Conformation                      Conformation;
typedef SBL::Models::T_Conformations_file_loader<Conformation> Conformations_loader;

//Covalent Structure definition
typedef SBL::CSB::T_Molecular_covalent_structure<>                 Covalent_structure;
typedef T_Covalent_structure_builder_for_BLN69<Covalent_structure> Covalent_structure_builder;

//Potential energy
typedef SBL::IO::T_Potential_energy_parameters<Covalent_structure>                      Potential_energy_parameters;
typedef SBL::CSB::T_Molecular_potential_energy_linear_structure_bonded_contribution
<Conformation, Covalent_structure, Potential_energy_parameters>                         Potential_energy_bonded;

typedef SBL::CSB::T_Unbonded_particles_visitor<Covalent_structure>                      Non_bonded_visitor;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
<Conformation, Covalent_structure, Potential_energy_parameters>                         Lennard_Jones_term;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<Non_bonded_visitor, Lennard_Jones_term>                                                Potential_energy_non_bonded;

int main(int argc, char *argv[])
{
  if(argc < 3)
    return -1;
  
  //Loads a a conformation file.
  Conformations_loader conformation_loader;
  conformation_loader.add_input_points_file_name(argv[1]);
  conformation_loader.load(true, std::cout);
    
  //Creates the linear covalent structure from knowledge of it.
  Covalent_structure S;
  Covalent_structure_builder()(S);
  
  //Loads BLN parameters.
  Potential_energy_parameters parameters;
  parameters.set_file_name(argv[2]);
  parameters.load(true);
  
  Potential_energy_bonded calculator_bonded;
  Potential_energy_non_bonded calculator_non_bonded;
  for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {
      double b1 = calculator_bonded.get_bond_lengths_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
      double b2 = calculator_bonded.get_bond_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
      double b3 = calculator_bonded.get_dihedral_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
      double nb = calculator_non_bonded(conformation_loader.get_geometric_model_ensemble()[i], S);
      std::cout << b1;
      std::cout << " " << b2 << " ";
      std::cout << " " << b3 << " ";
      std::cout << " = " << (b1  + b2 + b3) << " ";
      std::cout << " + " << nb << " = ";
      std::cout << (b1 + b2 + b3 + nb);
      std::cout << std::endl;
    }

  return 0;
}
