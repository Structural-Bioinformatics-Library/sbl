#include <iostream>
#include "Force_field_atomic_amber_hessian.hpp"
#include <chrono>
#include <SBL/CSB/Matrix.hpp>
typedef SBL::CSB::T_Matrix<FT> Matrix;
//typedef SBL::CSB::T_Matrix_sparse<FT> Matrix;
//typedef SBL::CSB::T_Matrix_sym<FT> Matrix;
//typedef SBL::CSB::T_Matrix_sym_sparse<FT> Matrix;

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
  
  //! [Loading force field parameters]
  //! [Computing hessian of potential energy]
  Bond_length_hessian_contribution bg;
  Bond_angle_hessian_contribution ag;
  Torsion_angle_hessian_contribution tg;
  Lennard_Jones_hessian_contribution ljg;
  Electrostatic_hessian_contribution eg;
  Molecular_potential_energy energy;
  
  unsigned num_atoms = conformation_loader.get_geometric_model_ensemble()[0].size();
  unsigned nb_repeat = 1000;
  std::ofstream out("hessian.txt");
  for(std::size_t i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {      

      Non_bonded_visitor::set_geometry(conformation_loader.get_geometric_model_ensemble()[i]);
      auto start = std::chrono::steady_clock::now();
      Matrix hess(num_atoms);
      for(std::size_t j = 0; j < nb_repeat; j++){
            std::vector<Molar_energy_hessian_quantity> C;
	    bg(conformation_loader.get_geometric_model_ensemble()[i], S, hess);
	    ag(conformation_loader.get_geometric_model_ensemble()[i], S, hess);
	    tg(conformation_loader.get_geometric_model_ensemble()[i], S, hess);
	    ljg(conformation_loader.get_geometric_model_ensemble()[i], S, hess);
	    eg(conformation_loader.get_geometric_model_ensemble()[i], S, hess);
      }
      
      auto finish = std::chrono::steady_clock::now();
      double elapsed_seconds = std::chrono::duration_cast<std::chrono::duration<double> >(finish - start).count();
      std::cout << "time: " << elapsed_seconds/nb_repeat << "s" << std::endl;
      out << hess << std::endl;
    }
  out.close();
  //! [Computing hessian of potential energy]

  return 0;
}
