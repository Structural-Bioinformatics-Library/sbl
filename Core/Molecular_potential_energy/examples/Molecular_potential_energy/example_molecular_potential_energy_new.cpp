#include <iostream>

#include <SBL/CSB/Molecular_potential_energy_linear_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>
#include <SBL/Models/Conformation_with_covalent_structure_traits.hpp>
#include <SBL/Models/Geometric_particle_traits.hpp>
#include <SBL/Models/Potential_energy_parameters_BLN.hpp>

//Load a PDB file
#include <SBL/Models/Conformations_file_loader.hpp>

typedef SBL::Models::T_Geometric_particle_traits<> Particle_traits;
typedef Particle_traits::Geometric_kernel          K;

typedef SBL::CSB::T_Molecular_covalent_structure<> Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder<Covalent_structure> Covalent_structure_builder;

typedef SBL::Models::T_Conformation_with_covalent_structure_traits<Covalent_structure> Conformation_traits;

typedef Conformation_traits::Conformation                                          Conformation;

typedef SBL::Models::T_Conformations_file_loader<Conformation>      Molecular_geometry_loader;

typedef SBL::Models::T_Potential_energy_parameters_BLN<Covalent_structure>  Potential_energy_parameters;

typedef SBL::CSB::T_Molecular_potential_energy_linear_structure_bonded_contribution
<Conformation, Conformation::Covalent_structure, Potential_energy_parameters>                         Potential_energy_bonded;

typedef SBL::CSB::T_Unbounded_particles_visitor<Conformation::Covalent_structure>       Non_bonded_visitor;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
<Conformation, Conformation::Covalent_structure, Potential_energy_parameters>                         Lennard_Jones_term;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<Non_bonded_visitor, Lennard_Jones_term>                                                Potential_energy_non_bonded;

int main(int argc, char *argv[])
{
  if(argc < 3)
    return -1;
  
  //Loads a Conformation ensemble file.
  Molecular_geometry_loader loader;
  loader.add_input_points_file_name(argv[1]);
  loader.load(true, std::cout);
  Potential_energy_parameters parameters;
  parameters.set_file_name(argv[2]);
  parameters.load();
  
  Covalent_structure S;
  for(int i = 0; i < 69; i++)
    {
      S.add_particle("P");
      if(i > 0)
	S.add_bond(i-1, i);
    }
  Potential_energy_bonded calculator_bonded;
  Potential_energy_non_bonded calculator_non_bonded;
  for(unsigned i = 0; i < loader.get_geometric_model_ensemble().size(); i++)
    {
      loader.get_geometric_model_ensemble()[i].set_covalent_structure(S);
      
      double b = calculator_bonded(loader.get_geometric_model_ensemble()[i]);
      double nb = calculator_non_bonded(loader.get_geometric_model_ensemble()[i]);
      std::cout << b;
      std::cout << " " << nb << " ";
      std::cout << (b + nb);
      std::cout << std::endl;
    }

  return 0;
}
