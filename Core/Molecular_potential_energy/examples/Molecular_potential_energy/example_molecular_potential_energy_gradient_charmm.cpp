#include <iostream>
#include "Force_field_atomic_charmm_gradient.hpp"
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
  parameters_loader.set_is_nanometer(false);//Amber metric scale in nanometer
  parameters_loader.set_is_degree(true);//Amber angles in radian
  parameters_loader.set_is_kilojoule(false);//Amber constants are for joule, not calories
  parameters_loader.set_is_coulomb(true);
  //parameters_loader.set_ignore_1_3_interactions(true);
  parameters_loader.load(true);
  
  if(argc > 4)
    Non_bonded_visitor::set_threshold(atof(argv[4]));

  Covalent_structure S;
  Build_structure_parameters()(structure_loader.get_covalent_structure(0), S);
  
  //! [Loading force field parameters]
  //! [Computing gradient of potential energy]
  Bond_length_gradient_contribution bg;
  Bond_angle_gradient_contribution ag;
  Torsion_angle_gradient_contribution tg;
  Lennard_Jones_gradient_contribution ljg;
  Electrostatic_gradient_contribution eg;
  UB_gradient_contribution ub;
  Molecular_potential_energy energy;
  
  unsigned nb_repeat = 1000;
  std::ofstream out("gradient.txt");
  for(std::size_t i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {      

      Non_bonded_visitor::set_geometry(conformation_loader.get_geometric_model_ensemble()[i]);
      auto start = std::chrono::steady_clock::now();
      for(std::size_t j = 0; j < nb_repeat; j++){
            std::vector<Molar_energy_gradient_quantity> C;
	    bg(conformation_loader.get_geometric_model_ensemble()[i], S, C);
	    ag(conformation_loader.get_geometric_model_ensemble()[i], S, C);
	    tg(conformation_loader.get_geometric_model_ensemble()[i], S, C);
	    ljg(conformation_loader.get_geometric_model_ensemble()[i], S, C);
	    eg(conformation_loader.get_geometric_model_ensemble()[i], S, C);
	    ub(conformation_loader.get_geometric_model_ensemble()[i], S, C);
      }
      
      auto finish = std::chrono::steady_clock::now();
      double elapsed_seconds = std::chrono::duration_cast<std::chrono::duration<double> >(finish - start).count();
      std::cout << "time: " << elapsed_seconds/nb_repeat << "s" << std::endl;

      std::vector<Molar_energy_gradient_quantity> C;
      bg(conformation_loader.get_geometric_model_ensemble()[i], S, C);
      ag(conformation_loader.get_geometric_model_ensemble()[i], S, C);
      tg(conformation_loader.get_geometric_model_ensemble()[i], S, C);
      ljg(conformation_loader.get_geometric_model_ensemble()[i], S, C);
      eg(conformation_loader.get_geometric_model_ensemble()[i], S, C);
      ub(conformation_loader.get_geometric_model_ensemble()[i], S, C);
      std::vector<FT> Cp;
      out << C.size();
      for(std::size_t j = 0; j < C.size(); j++)
	{
	  Cp.push_back(Unit_system_traits::value(C[j]));
	  out << " " << Unit_system_traits::value(C[j]);
	}
      std::cout << energy(conformation_loader.get_geometric_model_ensemble()[i], S) << std::endl;
      std::cout << energy(Cp, S) << std::endl;

      Molecular_potential_energy_numerical_gradient numeric;
      C.clear();
      numeric(conformation_loader.get_geometric_model_ensemble()[i], S, C);
      Cp.clear();
      for(std::size_t j = 0; j < C.size(); j++)
	{
	  Cp.push_back(Unit_system_traits::value(C[j]));
	}
      std::cout << energy(Cp, S) << std::endl;
      
      
    }
  out.close();
  //! [Computing gradient of potential energy]

  return 0;
}
