#include <iostream>

#include <SBL/Models/Geometric_conformation_traits.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>

#include <SBL/CSB/Particle_info_for_force_field.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader_from_PDB.hpp>

#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/IO/Potential_energy_parameters.hpp>

//Conformation definition
typedef SBL::Models::T_Geometric_conformation_traits<>         Conformation_traits;
typedef Conformation_traits::Conformation                      Conformation;
typedef SBL::Models::T_Conformations_file_loader<Conformation> Conformations_loader;

//Covalent Structure definition
typedef SBL::CSB::Particle_info_for_force_field                                                                 Particle_info;
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                                                 Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure>                       Covalent_structure_builder;
typedef SBL::IO::T_Molecular_covalent_structure_loader_from_PDB<Covalent_structure, Covalent_structure_builder> Covalent_structure_loader;

//Potential Energy definition
typedef SBL::IO::T_Potential_energy_parameters<Covalent_structure>                                     Potential_energy_parameters;

typedef SBL::CSB::T_Molecular_potential_energy_bonded_contribution
<Conformation, Covalent_structure, Potential_energy_parameters>                                        Bonded_contributions;

typedef SBL::CSB::T_Unbonded_particles_with_threshold_visitor<Covalent_structure, Conformation>        Non_bonded_visitor;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
<Conformation, Covalent_structure, Potential_energy_parameters>                                        Lennard_Jones_term;
//typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_term
//<Conformation, Covalent_structure, Potential_energy_parameters>                                      Electrostatic_term;

//typedef SBL::CSB::T_Molecular_potential_energy_contribution
//<Non_bonded_visitor, Lennard_Jones_term, Electrostatic_term>                                         Non_bonded_contributions;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<Non_bonded_visitor, Lennard_Jones_term>                                                               Non_bonded_contributions;

int main(int argc, char *argv[])
{
  if(argc < 4)
    return -1;
  
  //Loads a a conformation file.
  Conformations_loader conformation_loader;
  conformation_loader.set_loaded_hydrogen(true);
  conformation_loader.add_input_pdb_file_name(argv[1]);
  conformation_loader.load(true, std::cout);
  
  //Loads force field parameters.
  Potential_energy_parameters parameters;
  parameters.set_file_name(argv[2]);

  parameters.set_metric_scale_factor(1);//CHARMM metric scale in Angstrom
  parameters.set_is_degree(true);//CHARMM angles in degree

  //parameters.set_metric_scale_factor(.1);//Amber metric scale in nanometer
  //parameters.set_is_degree(false);//Amber angles in radian
  
  parameters.load(true);
    
  //Creates the linear covalent structure from the loaded conformations.
  Covalent_structure_loader structure_loader;
  structure_loader.add_input_file_name(argv[3]);
  structure_loader.set_coarse_level(0);
  structure_loader.load(true, std::cout);
  Covalent_structure S = structure_loader.get_covalent_structure(0);
  
  // Potential_energy_bonded calculator_bonded;
  Bonded_contributions bc_funct;
  Non_bonded_contributions nbc_funct;
  //Do not consider pairs over 5 Angstroms
  if(argc > 4)
    Non_bonded_visitor::set_threshold(atof(argv[4]));
 else
    Non_bonded_visitor::set_threshold(5);
  
  for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {
      Non_bonded_visitor::set_geometry(conformation_loader.get_geometric_model_ensemble()[i]);
      double bc = bc_funct(conformation_loader.get_geometric_model_ensemble()[i], S);
      double nbc = nbc_funct(conformation_loader.get_geometric_model_ensemble()[i], S);
      std::cout << bc_funct.get_bond_lengths_contribution(conformation_loader.get_geometric_model_ensemble()[i], S)
		<< " + "
		<< bc_funct.get_bond_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S)
		<< " + "
		<< bc_funct.get_dihedral_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S)
		<< " + " << nbc
		<< " = " << (bc + nbc) << std::endl;
    }

  return 0;
}
