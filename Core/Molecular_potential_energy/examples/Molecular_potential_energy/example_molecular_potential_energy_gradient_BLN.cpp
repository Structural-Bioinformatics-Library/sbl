#include <iostream>

#include "Force_field_coarse_gradient_BLN.hpp"
#include "BLN69_potential_energy_gradient.hpp"

typedef SBL::CSB::T_Molecular_potential_energy_gradient<Covalent_structure, Potential_energy_parameters> Gradient;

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
  
  Bond_length_gradient_contribution bg;
  Bond_angle_gradient_contribution ag;
  Torsion_angle_gradient_contribution tg;
  Lennard_Jones_gradient_contribution ljg;
  std::ofstream out("gradient.txt");
  for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {
      std::vector<FT> C;
      bg(conformation_loader.get_geometric_model_ensemble()[i], S, C);
      ag(conformation_loader.get_geometric_model_ensemble()[i], S, C);
      tg(conformation_loader.get_geometric_model_ensemble()[i], S, C);
      ljg(conformation_loader.get_geometric_model_ensemble()[i], S, C);
      out << C.size();
      for(std::size_t i = 0; i < C.size(); i++) out << " " << C[i];
      out << std::endl;
    }
  out.close();

  Gradient g;
  std::ofstream out2("gradient2.txt");
  for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {
      std::size_t n = conformation_loader.get_geometric_model_ensemble()[i].dimension();
      FT* C = new FT[n];     
      for(std::size_t j = 0; j < n; j++)
	C[j] = conformation_loader.get_geometric_model_ensemble()[i][j];
      FT* G = new FT[n];
      for(std::size_t j = 0; j < n; j++)
	G[j] = 0;
      
      g(C, G);
      out2 << n;
      for(std::size_t j = 0; j < n; j++) out2 << " " << G[i];
      out2 << std::endl;

      delete C;
      delete G;
    }
  out.close();
  

  return 0;
}

