#include <iostream>

#include "Force_field_coarse_gradient_BLN.hpp"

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
  
  Bond_length_gradient_contribution bg;
  Bond_angle_gradient_contribution ag;
  Torsion_angle_gradient_contribution tg;
  Lennard_Jones_gradient_contribution ljg;
  std::ofstream out("gradient.txt");
  std::ofstream out0("gradient0.txt");
  std::ofstream out1("gradient1.txt");
  std::ofstream out2("gradient2.txt");
  std::ofstream out3("gradient3.txt");
  for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {
      std::vector<Molar_energy_gradient_quantity> C;
      std::vector<Molar_energy_gradient_quantity> C0;
      std::vector<Molar_energy_gradient_quantity> C1;
      std::vector<Molar_energy_gradient_quantity> C2;
      std::vector<Molar_energy_gradient_quantity> C3;
      bg(conformation_loader.get_geometric_model_ensemble()[i], S, C);
      ag(conformation_loader.get_geometric_model_ensemble()[i], S, C);
      tg(conformation_loader.get_geometric_model_ensemble()[i], S, C);
      ljg(conformation_loader.get_geometric_model_ensemble()[i], S, C);
      bg(conformation_loader.get_geometric_model_ensemble()[i], S, C0);
      ag(conformation_loader.get_geometric_model_ensemble()[i], S, C1);
      tg(conformation_loader.get_geometric_model_ensemble()[i], S, C2);
      ljg(conformation_loader.get_geometric_model_ensemble()[i], S, C3);
      out << C.size();
      for(std::size_t i = 0; i < C.size(); i++) out << " " << Unit_system_traits::value(C[i]);
      out << std::endl;
      out << std::endl;
      out0 << C0.size();
      for(std::size_t i = 0; i < C0.size(); i++) out0 << " " << Unit_system_traits::value(C0[i]);
      out0 << std::endl;
      out0 << std::endl;
      out1 << C1.size();
      for(std::size_t i = 0; i < C1.size(); i++) out1 << " " << Unit_system_traits::value(C1[i]);
      out1 << std::endl;
      out1 << std::endl;
      out2 << C2.size();
      for(std::size_t i = 0; i < C2.size(); i++) out2 << " " << Unit_system_traits::value(C2[i]);
      out2 << std::endl;
      out2 << std::endl;
      out3 << C3.size();
      for(std::size_t i = 0; i < C3.size(); i++) out3 << " " << Unit_system_traits::value(C3[i]);
      out3 << std::endl;
      out3 << std::endl;
      std::cout << "bonds        : (" << C0[3*num_p] << ", " << C0[3*num_p+1] << ", " << C0[3*num_p+2] << ")" << std::endl;
      std::cout << "angles       : (" << C1[3*num_p] << ", " << C1[3*num_p+1] << ", " << C1[3*num_p+2] << ")" << std::endl;
      std::cout << "dihedrals    : (" << C2[3*num_p] << ", " << C2[3*num_p+1] << ", " << C2[3*num_p+2] << ")" << std::endl;
      std::cout << "non-bonded   : (" << C3[3*num_p] << ", " << C3[3*num_p+1] << ", " << C3[3*num_p+2] << ")" << std::endl;
      std::cout << "Total        : (" << C[3*num_p] << ", " << C[3*num_p+1] << ", " << C[3*num_p+2] << ")" << std::endl;
      std::cout << std::endl;
    }
  out.close();
  out0.close();
  out1.close();
  out2.close();
  out3.close();

  return 0;
}

