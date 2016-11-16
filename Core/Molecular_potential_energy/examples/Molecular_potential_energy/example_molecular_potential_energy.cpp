#include <iostream>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_internal_coordinates.hpp>

#include <SBL/Models/Geometric_conformation_traits.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>

#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/IO/Potential_energy_parameters.hpp>

//Conformation definition
typedef SBL::Models::T_Geometric_conformation_traits<>         Conformation_traits;
typedef Conformation_traits::Conformation                      Conformation;
typedef SBL::Models::T_Conformations_file_loader<Conformation> Conformations_loader;

//Covalent Structure definition
typedef SBL::CSB::T_Molecular_covalent_structure<>             Covalent_structure;

//Internal Coordinates
typedef SBL::CSB::T_Molecular_internal_coordinates
<Conformation, Covalent_structure>                             Internal_coordinates;

typedef SBL::IO::T_Potential_energy_parameters<Covalent_structure>  Potential_energy_parameters;

typedef SBL::CSB::T_Molecular_potential_energy_bonded_contribution
<Conformation, Covalent_structure, Potential_energy_parameters>     Potential_energy_bonded;

typedef SBL::CSB::T_Unbounded_particles_visitor<Covalent_structure> Non_bonded_visitor;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
<Conformation, Covalent_structure, Potential_energy_parameters>     Lennard_Jones_term;
typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_term
<Conformation, Covalent_structure, Potential_energy_parameters>     Electrostatic_term;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<Non_bonded_visitor, Lennard_Jones_term, Electrostatic_term>        Potential_energy_non_bonded;

int main(int argc, char *argv[])
{
  if(argc < 3)
    return -1;
  
  //Loads a a conformation file.
  Conformations_loader conformation_loader;
  conformation_loader.add_input_points_file_name(argv[1]);
  conformation_loader.load(true, std::cout);
    
  //Creates the linear covalent structure from the loaded conformations.
  Covalent_structure S;
  for(int i = 0; i < conformation_loader.get_geometric_model_ensemble()[0].dimension()/3; i++)
    {
      if(i < 9 || i == 13 || i == 15 || i == 17 || i == 19 || (i > 22 && i < 32) || i == 36 || i == 38 || i == 40 || i == 42 || (i > 45 && i < 55) || i == 59 || i == 61 || i == 63 || i == 65 || i == 67)
	S.add_particle("B");
      if(i == 12 || i == 14 || i == 16 || i == 18 || i == 35 || i == 37 || i == 39 || i == 41 || i == 58 || i == 60 || i == 62 || i == 64 || i == 66 || i == 68)
	S.add_particle("L");
      if(i == 9 || i == 10 || i == 11 || i == 20 || i == 21 || i == 22 || i == 32 || i == 33 || i == 34 || i == 43 || i == 44 || i == 45 || i == 55 || i == 56 || i == 57)
	S.add_particle("N");
      if(i > 0)
	S.add_bond(i-1, i);
    }
  
  //Loads BLN parameters.
  Potential_energy_parameters parameters;
  parameters.set_file_name(argv[2]);
  parameters.load();
  
  Potential_energy_bonded calculator_bonded;
  Potential_energy_non_bonded calculator_non_bonded;
  for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {
      double b = calculator_bonded( conformation_loader.get_geometric_model_ensemble()[i], S);
      double nb = calculator_non_bonded( conformation_loader.get_geometric_model_ensemble()[i], S);
      std::cout << b;
      std::cout << " " << nb << " ";
      std::cout << (b + nb);
      std::cout << std::endl;
    }

  return 0;
}
