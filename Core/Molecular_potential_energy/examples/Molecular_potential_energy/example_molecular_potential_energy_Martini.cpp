#include <iostream>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>
#include <SBL/CSB/Molecular_internal_coordinates.hpp>

#include <SBL/Models/Geometric_conformation_traits.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>

#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/IO/Potential_energy_parameters.hpp>

#include "Conformation_builder_for_Martini.hpp"

//Custom information attached to a particle in the covalent structure
struct Particle_info
{
  int         res_id;
  std::string res_name;
  std::string atom_name;
  char        chain_id;
  Particle_info()
  {
  }
  bool operator<(const Particle_info& info)const
  {
    if(this->chain_id < info.chain_id)
      return true;
    if(this->chain_id > info.chain_id)
      return false;
    if(this->res_id < info.res_id)
      return true;
    if(this->res_id > info.res_id)
      return false;
    return this->atom_name < info.atom_name;
  }
  friend std::ostream& operator<<(std::ostream& out, const Particle_info& info)
  {
    out << info.atom_name + "-" + info.res_name;
    return out;
  }
};
namespace SBL { namespace CSB {
    template <>
    class T_Particle_info_builder<Particle_info>
    {
    public:
      Particle_info operator()(char chain_id, int res_id, const std::string& res_name, const std::string& atom_name)const
      {
	Particle_info info;
	info.chain_id = chain_id;
	info.res_id = res_id;
	info.res_name = res_name;
	info.atom_name = atom_name;
	return info;
      }
    };
  }}

//Covalent Structure definition
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                                        Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder<Covalent_structure>                           Covalent_structure_builder;
typedef SBL::IO::T_Molecular_covalent_structure_loader<Covalent_structure, Covalent_structure_builder> Covalent_structure_loader;

//Conformation definition
typedef SBL::Models::T_Geometric_conformation_traits<>                               Conformation_traits;
typedef Conformation_traits::Conformation                                            Conformation;
typedef T_Conformation_builder_for_Martini<Conformation, Covalent_structure>         Conformation_builder;
typedef SBL::Models::T_Conformations_file_loader<Conformation, Conformation_builder> Conformations_loader;

//Internal Coordinates
typedef SBL::CSB::T_Molecular_internal_coordinates<Conformation, Covalent_structure>                   Internal_coordinates;

typedef SBL::IO::T_Potential_energy_parameters<Covalent_structure>                                    Potential_energy_parameters;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<SBL::CSB::T_Bonded_particles_visitor<Covalent_structure>,
 SBL::CSB::T_Molecular_potential_energy_bond_length_term_harmonic
 <Conformation, Covalent_structure, Potential_energy_parameters>
 >                                                                                                    Bond_length_contribution;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<SBL::CSB::T_Bond_angles_visitor<Covalent_structure>,
 SBL::CSB::T_Molecular_potential_energy_bond_angle_term_harmonic
 <Conformation, Covalent_structure, Potential_energy_parameters>
 >                                                                                                    Bond_angle_contribution;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<SBL::CSB::T_Torsion_angles_visitor<Covalent_structure>,
 SBL::CSB::T_Molecular_potential_energy_torsion_angle_term_periodic
 <Conformation, Covalent_structure, Potential_energy_parameters>
 >                                                                                                    Torsion_angle_contribution;

typedef SBL::CSB::T_Unbonded_particles_visitor<Covalent_structure>                                   Non_bonded_visitor;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
<Conformation, Covalent_structure, Potential_energy_parameters>                                       Lennard_Jones_term;
typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_term
<Conformation, Covalent_structure, Potential_energy_parameters>                                       Electrostatic_term;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<Non_bonded_visitor, Lennard_Jones_term, Electrostatic_term>                                          Potential_energy_non_bonded;

int main(int argc, char *argv[])
{
  if(argc < 4)
    return -1;

  //First loads the full covalent structure for computing the Martini coarse grain model.
  Covalent_structure_loader structure_loader_full;
  structure_loader_full.add_input_file_name(argv[3]);
  structure_loader_full.set_coarse_level(0);//Full structure
  structure_loader_full.load(false);
  Conformation_builder::set_atom_names(structure_loader_full.get_covalent_structure(0));

  //Then loads the covalent structure for Martini model.
  Covalent_structure_loader structure_loader;
  structure_loader.set_coarse_level(3);//Martini coarse grain mode
  structure_loader.load(true, std::cout);
  Covalent_structure S = structure_loader.get_covalent_structure(0);
  
  //Loads a conformation file.
  Conformations_loader conformation_loader;
  conformation_loader.add_input_pdb_file_name(argv[1]);
  conformation_loader.set_loaded_hydrogen(true);
  conformation_loader.load(true, std::cout);
  
  //Loads force field parameters.
  Potential_energy_parameters parameters;
  parameters.set_file_name(argv[2]);
  //Usually angles in FF parameters arespecified in degree
  parameters.set_is_degree(true);
  //Usually PDB are in Angstrom, while force fields are in 
  if(argc > 4)
    parameters.set_metric_scale_factor(atof(argv[4]));
  parameters.load(true);
  
  // Potential_energy_bonded calculator_bonded;
  Bond_length_contribution blc;
  Bond_angle_contribution bac;
  Torsion_angle_contribution tac;
  Potential_energy_non_bonded calculator_non_bonded;
  for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {
      double bl = blc(conformation_loader.get_geometric_model_ensemble()[i], S);
      double ba = bac(conformation_loader.get_geometric_model_ensemble()[i], S);
      double ta = tac(conformation_loader.get_geometric_model_ensemble()[i], S);
      //double nb = calculator_non_bonded(conformation_loader.get_geometric_model_ensemble()[i], S);
      std::cout << bl << " + " << ba << " + " << ta;
      //std::cout << " + " << nb;
      std::cout << " = " << (bl + ba + ta);
      //std::cout << " + " << nb << " = " << (bl + ba + ta + nb);
      std::cout << std::endl;
    }

  return 0;
}
