#include <iostream>


#include "Force_field_atomic_amber_gradient.hpp"

int main(int argc, char *argv[])
{
  if(argc < 4)
    return -1;
      
  //! [Creating the covalent structure]
  Covalent_structure_loader structure_loader;
  structure_loader.add_input_file_name(argv[1]);
  structure_loader.set_coarse_level(0);
  structure_loader.load(false, std::cout); 
  Covalent_structure S = structure_loader.get_covalent_structure(0);
  //! [Creating the covalent structure]
  
  
  //! [Loading conformations]
  Conformations_loader conformation_loader;
  conformation_loader.set_loaded_hydrogen(true);
  conformation_loader.add_input_pdb_file_name(argv[2]);
  conformation_loader.load(false, std::cout);
  //! [Loading conformations]
  
  //! [Loading force field parameters]
  Potential_energy_parameters parameters;
  parameters.set_file_name(argv[3]);
  parameters.set_is_nanometer(true);//Amber metric scale in nanometer
  parameters.set_is_degree(false);//Amber angles in radian
  parameters.set_is_kilojoule(true);//Amber constants are for joule, not calories
  parameters.set_is_coulomb(true);
  parameters.load(true);
  //! [Loading force field parameters]
  //! [Computing potential energy]
  Bond_length_gradient_contribution bg;
  Bond_angle_gradient_contribution ag;
  Torsion_angle_gradient_contribution tg;
  Lennard_Jones_gradient_contribution ljg;
  Electrostatic_gradient_contribution eg;
  Non_bonded_visitor::Is_under_threshold::ignore_angle_bonds(true);


  //create optimal structures
  auto res = SBL::IO::build_optimal_structures<Covalent_structure,Potential_energy_parameters, Particle_info_optimal>(S,parameters);
  auto S_optimal = res.first;
  Bond_length_gradient_contribution_optimal bg_optimal;
  Bond_angle_gradient_contribution_optimal ag_optimal;
  Torsion_angle_gradient_contribution_optimal tg_optimal;
  Lennard_Jones_gradient_contribution_optimal ljg_optimal;
  Electrostatic_gradient_contribution_optimal eg_optimal;
  Non_bonded_visitor_optimal::Is_under_threshold::ignore_angle_bonds(true);

  
  std::ofstream out("gradient.txt");
  std::ofstream out0("gradient0.txt");
  std::ofstream out1("gradient1.txt");
  std::ofstream out2("gradient2.txt");
  std::ofstream out3("gradient3.txt");
  std::ofstream out_opti("gradient_opti.txt");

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
      eg(conformation_loader.get_geometric_model_ensemble()[i], S, C);


      std::vector<Molar_energy_gradient_quantity> C_optimal;
      bg_optimal(conformation_loader.get_geometric_model_ensemble()[i], S_optimal, C_optimal);
      ag_optimal(conformation_loader.get_geometric_model_ensemble()[i], S_optimal, C_optimal);
      tg_optimal(conformation_loader.get_geometric_model_ensemble()[i], S_optimal, C_optimal);
      ljg_optimal(conformation_loader.get_geometric_model_ensemble()[i], S_optimal, C_optimal);
      eg_optimal(conformation_loader.get_geometric_model_ensemble()[i], S_optimal, C_optimal);

      bg(conformation_loader.get_geometric_model_ensemble()[i], S, C0);
      ag(conformation_loader.get_geometric_model_ensemble()[i], S, C1);
      tg(conformation_loader.get_geometric_model_ensemble()[i], S, C2);
      ljg(conformation_loader.get_geometric_model_ensemble()[i], S, C3);
      eg(conformation_loader.get_geometric_model_ensemble()[i], S, C3);
      out << C.size();
      for(std::size_t i = 0; i < C.size(); i++) out << " " << Unit_system_traits::value(C[i]);
      out << std::endl;
      out0 << C0.size();
      for(std::size_t i = 0; i < C0.size(); i++) out0 << " " << Unit_system_traits::value(C0[i]);
      out0 << std::endl;
      out1 << C1.size();
      for(std::size_t i = 0; i < C1.size(); i++) out1 << " " << Unit_system_traits::value(C1[i]);
      out2 << std::endl;
      out2 << C2.size();
      for(std::size_t i = 0; i < C2.size(); i++) out2 << " " << Unit_system_traits::value(C2[i]);
      out2 << std::endl;
      out3 << C3.size();
      for(std::size_t i = 0; i < C3.size(); i++) out3 << " " << Unit_system_traits::value(C3[i]);
      out3 << std::endl;
      out_opti << C_optimal.size();
      for(std::size_t i = 0; i < C_optimal.size(); i++) out_opti << " " << Unit_system_traits::value(C_optimal[i]);
      out_opti << std::endl;
    }
  out.close();
  out0.close();
  out1.close();
  out2.close();
  out3.close();
  out_opti.close();
  //! [Computing potential energy]

  return 0;
}
