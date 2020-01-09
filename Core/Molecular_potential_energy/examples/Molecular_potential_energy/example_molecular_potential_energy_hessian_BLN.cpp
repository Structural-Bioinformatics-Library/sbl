#include <iostream>

#include "Force_field_coarse_hessian_BLN.hpp"
#include <SBL/CSB/Matrix.hpp>
typedef SBL::CSB::T_Matrix<FT> Matrix;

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
  // Non_bonded_visitor::Is_under_threshold::ignore_angle_bonds(true);

  int num_p = 30;
  if(argc > 3)
    num_p = atoi(argv[3]);
  
  Bond_length_hessian_contribution bg;
  Bond_angle_hessian_contribution ag;
  Torsion_angle_hessian_contribution tg;
  Lennard_Jones_hessian_contribution ljg;
  unsigned num_atoms = conformation_loader.get_geometric_model_ensemble()[0].size();
  std::ofstream out("hessian.txt");
  for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {
      Non_bonded_visitor::set_geometry(conformation_loader.get_geometric_model_ensemble()[i]);
      Matrix hess(num_atoms);
      bg(conformation_loader.get_geometric_model_ensemble()[i], S, hess);
      ag(conformation_loader.get_geometric_model_ensemble()[i], S, hess);
      tg(conformation_loader.get_geometric_model_ensemble()[i], S, hess);
      ljg(conformation_loader.get_geometric_model_ensemble()[i], S, hess);
      out << hess << std::endl;
    }

  return 0;
}

