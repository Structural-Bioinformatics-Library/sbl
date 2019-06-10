#include <iostream>
#include "Force_field_atomic_amber_hessian.hpp"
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
  Unit_system_traits::Length_quantity eps; eps *= 0.000001;
  
  //! [Loading force field parameters]
  //! [Computing hessian of potential energy]
  Molecular_potential_energy_numerical_hessian calculator;
  Molecular_potential_energy energy;
  
  unsigned nb_repeat = 1000;
  std::ofstream out("hessian.txt");
  for(std::size_t i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {      

      int num_atoms = conformation_loader.get_geometric_model_ensemble()[i].size();
      Non_bonded_visitor::set_geometry(conformation_loader.get_geometric_model_ensemble()[i]);
      SBL::CSB::Matrix<Molar_energy_hessian_quantity> H(num_atoms,num_atoms);
      calculator(conformation_loader.get_geometric_model_ensemble()[i], S, H, eps);
      out << num_atoms << std::endl;
      for(std::size_t j = 0; j < num_atoms; j++)
	{
	  for(std::size_t k = 0; k < num_atoms; k++)
	    {
	      out << " " << H.at(j, k);
	    }
	  out << std::endl;
	}
    }
  out.close();
  //! [Computing hessian of potential energy]

  return 0;
}
