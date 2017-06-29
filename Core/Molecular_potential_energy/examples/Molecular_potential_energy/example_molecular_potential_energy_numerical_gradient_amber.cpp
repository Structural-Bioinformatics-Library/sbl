#include <iostream>
#include "Force_field_atomic_amber_gradient.hpp"
#include <chrono>

int main(int argc, char *argv[])
{
  if(argc < 4)
    return -1;
      
  //! [Creating the covalent structure]
  Covalent_structure_loader structure_loader;
  structure_loader.add_input_file_name(argv[1]);
  structure_loader.set_coarse_level(0);
  structure_loader.load(false, std::cout); 
  //! [Creating the covalent structure]
  
  
  //! [Loading conformations]
  Conformations_loader conformation_loader;
  conformation_loader.set_loaded_hydrogen(true);
  conformation_loader.add_input_pdb_file_name(argv[2]);
  conformation_loader.load(false, std::cout);
  //! [Loading conformations]
  
  //! [Loading force field parameters]
  Potential_energy_parameters_loader parameters_loader;
  parameters_loader.set_file_name(argv[3]);
  parameters_loader.set_is_nanometer(true);//Amber metric scale in nanometer
  parameters_loader.set_is_degree(false);//Amber angles in radian
  parameters_loader.set_is_kilojoule(true);//Amber constants are for joule, not calories
  parameters_loader.set_is_coulomb(true);
  parameters_loader.set_ignore_1_3_interactions(true);
  parameters_loader.load(true);
  
  if(argc > 4)
    Non_bonded_visitor::set_threshold(atof(argv[4]));

  Covalent_structure S;
  Build_structure_parameters()(structure_loader.get_covalent_structure(0), S);
  
  FT eps = 0.000001;
  Molecular_potential_energy_numerical_gradient calculator;
  Molecular_potential_energy energy;
  std::ofstream out("gradient.txt");
  for(std::size_t i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {      
      Non_bonded_visitor::set_geometry(conformation_loader.get_geometric_model_ensemble()[i]);
      std::vector<Molar_energy_gradient_quantity> C;
      calculator(conformation_loader.get_geometric_model_ensemble()[i], S, C, eps);
      out << C.size();
      for(std::size_t j = 0; j < C.size(); j++)
	out << " " << Unit_system_traits::value(C[j]);
      out << std::endl;
      std::cout << energy(conformation_loader.get_geometric_model_ensemble()[i], S) << std::endl;
    }
  out.close();
  //! [Computing gradient of potential energy]

  return 0;
}
