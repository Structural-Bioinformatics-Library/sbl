#include <iostream>

#include "Force_field_coarse_BLN.hpp"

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
  parameters.set_is_degree(false);
  parameters.set_is_nanometer(false);
  parameters.set_is_kilojoule(false);
  parameters.load(true);
  
  Potential_energy_bonded calculator_bonded;
  Potential_energy_non_bonded calculator_non_bonded;
  for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {
      Molar_energy b1 = calculator_bonded.get_bond_lengths_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
      Molar_energy b2 = calculator_bonded.get_bond_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
      Molar_energy b3 = calculator_bonded.get_dihedral_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
      Molar_energy nb = calculator_non_bonded(conformation_loader.get_geometric_model_ensemble()[i], S);
      std::cout << "bonds        : " << b1 << std::endl;
      std::cout << "angles       : " << b2 << std::endl;
      std::cout << "dihedrals    : " << b3 << std::endl;
      std::cout << "non-bonded   : " << nb << std::endl;
      std::cout << "Total        : " << (b1 + b2 + b3 + nb) << std::endl;
      std::cout << std::endl;
    }

  return 0;
}
