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
  
  int num_p = 30;
  if(argc > 3)
    num_p = atoi(argv[3]);
  
  Potential_energy_bonded calculator_bonded;
  Potential_energy_non_bonded calculator_non_bonded;
  for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {
      FT eps = 0.000001;
      Conformation C1 = conformation_loader.get_geometric_model_ensemble()[i];
      Conformation C2 = conformation_loader.get_geometric_model_ensemble()[i];
      C2[3*num_p] += eps;
      Conformation C3 = conformation_loader.get_geometric_model_ensemble()[i];
      C3[3*num_p+1] += eps;
      Conformation C4 = conformation_loader.get_geometric_model_ensemble()[i];
      C4[3*num_p+2] += eps;

      //Bond length
      Molar_energy blx = (calculator_bonded.get_bond_lengths_contribution(C2, S) - calculator_bonded.get_bond_lengths_contribution(C1, S))/eps;
      Molar_energy bly = (calculator_bonded.get_bond_lengths_contribution(C3, S) - calculator_bonded.get_bond_lengths_contribution(C1, S))/eps;
      Molar_energy blz = (calculator_bonded.get_bond_lengths_contribution(C4, S) - calculator_bonded.get_bond_lengths_contribution(C1, S))/eps;

      //Bond angles
      Molar_energy bax = (calculator_bonded.get_bond_angles_contribution(C2, S) - calculator_bonded.get_bond_angles_contribution(C1, S))/eps;
      Molar_energy bay = (calculator_bonded.get_bond_angles_contribution(C3, S) - calculator_bonded.get_bond_angles_contribution(C1, S))/eps;
      Molar_energy baz = (calculator_bonded.get_bond_angles_contribution(C4, S) - calculator_bonded.get_bond_angles_contribution(C1, S))/eps;
      
      //Torsion angles
      Molar_energy dax = (calculator_bonded.get_dihedral_angles_contribution(C2, S) - calculator_bonded.get_dihedral_angles_contribution(C1, S))/eps;
      Molar_energy day = (calculator_bonded.get_dihedral_angles_contribution(C3, S) - calculator_bonded.get_dihedral_angles_contribution(C1, S))/eps;
      Molar_energy daz = (calculator_bonded.get_dihedral_angles_contribution(C4, S) - calculator_bonded.get_dihedral_angles_contribution(C1, S))/eps;
      
      //Non bonded
      Molar_energy nbx =  (calculator_non_bonded(C2, S) - calculator_non_bonded(C1, S))/eps;
      Molar_energy nby =  (calculator_non_bonded(C3, S) - calculator_non_bonded(C1, S))/eps;
      Molar_energy nbz =  (calculator_non_bonded(C4, S) - calculator_non_bonded(C1, S))/eps;
      std::cout << "bonds        : (" << blx << ", " << bly << ", " << blz << ")" << std::endl;
      std::cout << "angles       : (" << bax << ", " << bay << ", " << baz << ")" << std::endl;
      std::cout << "dihedrals    : (" << dax << ", " << day << ", " << daz << ")" << std::endl;
      std::cout << "non-bonded   : (" << nbx << ", " << nby << ", " << nbz << ")" << std::endl;
      std::cout << "Total        : (" << blx+bax+dax+nbx << ", " << bly+bay+day+nby << ", " << blz+baz+daz+nbz << ")" << std::endl;
      std::cout << std::endl;
    }

  return 0;
}
