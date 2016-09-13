#include <iostream>

#include <SBL/CSB/Molecular_potential_energy_linear_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/Models/Conformation_with_covalent_structure_traits.hpp>
#include <SBL/Models/Geometric_particle_traits.hpp>
#include <SBL/Models/Potential_energy_parameters_BLN.hpp>

//Load a PDB file
#include <SBL/Models/Conformations_file_loader.hpp>

typedef SBL::Models::T_Geometric_particle_traits<> Particle_traits;
typedef Particle_traits::Geometric_kernel          K;

typedef SBL::CSB::T_Molecular_covalent_structure<Particle_traits::Particle_type, K::FT> Covalent_structure;

class Covalent_structure_builder
{
public:
  template <class ConformationType>
  inline void operator()(ConformationType& C)
  {
    for(unsigned i = 0; i < C.dimension()/3; i++)
      {
	Particle_traits::Particle_type p(C[i*3], C[i*3+1], C[i*3+2]);
	C.get_covalent_structure().add_particle(p);
	if(i > 0)
	  C.get_covalent_structure().add_bond(i-1, i);
      }
  }
};

typedef SBL::Models::T_Conformation_with_covalent_structure_traits<Covalent_structure, Covalent_structure_builder> Conformation_traits;
typedef Conformation_traits::Conformation                                          Conformation;

typedef SBL::Models::T_Conformations_file_loader<Conformation>      Molecular_geometry_loader;

typedef SBL::Models::T_Potential_energy_parameters_BLN<Covalent_structure>  Potential_energy_parameters;
typedef SBL::CSB::T_Molecular_potential_energy_linear_structure_bonded_contribution
<Conformation::Covalent_structure, Potential_energy_parameters>                         Potential_energy_bonded;

typedef SBL::CSB::T_All_pairs_of_particles_visitor<Conformation::Covalent_structure>    Non_bonded_visitor;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
<Conformation::Covalent_structure, Potential_energy_parameters>                         Lennard_Jones_term;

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
  
  Potential_energy_bonded calculator_bonded;
  Potential_energy_non_bonded calculator_non_bonded;
  for(unsigned i = 0; i < loader.get_geometric_model_ensemble().size(); i++)
    {
      double b = calculator_bonded(loader.get_geometric_model_ensemble()[i].get_covalent_structure());
      std::cout << b;
      double nb = calculator_non_bonded(loader.get_geometric_model_ensemble()[i].get_covalent_structure());
      std::cout << " " << nb << " ";
      std::cout << (b + nb);
      std::cout << std::endl;
    }

  return 0;
}
