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
  
  FT eps = 0.000001;
  Molecular_potential_energy_numerical_gradient calculator;
  for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {
      Conformation C = conformation_loader.get_geometric_model_ensemble()[i];
      std::vector<Molar_energy_gradient> gradient;
      calculator(C, S, gradient, eps);
      
      std::cout << "Total        : (" << gradient[3*num_p] << ", " << gradient[3*num_p+1] << ", " << gradient[3*num_p+2] << ")" << std::endl;
    }

  return 0;
}
