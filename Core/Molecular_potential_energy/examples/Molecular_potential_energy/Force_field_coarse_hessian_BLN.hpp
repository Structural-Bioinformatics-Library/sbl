#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>
#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>
#include <SBL/Models/Unit_system_traits_AKMA.hpp>
#include <SBL/Models/Unit_system_traits_none_AKMA.hpp>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/CSB/Molecular_potential_energy_hessian.hpp>
#include <SBL/IO/Potential_energy_parameters.hpp>
#include <SBL/CSB/Particle_info_string.hpp>
#include <CGAL/Interval_nt.h>
#include "Covalent_structure_builder_for_BLN69.hpp"

typedef double                                                 FT;
//typedef CGAL::Interval_nt<>                                    FT;

//Covalent Structure definition
typedef SBL::CSB::T_Molecular_covalent_structure<std::string>                 Covalent_structure;
typedef T_Covalent_structure_builder_for_BLN69<Covalent_structure> Covalent_structure_builder;

//Conformation definition
typedef std::vector<FT>                                        Conformation;
typedef SBL::Models::T_Conformation_traits<Conformation>       Conformation_traits;
typedef SBL::Models::T_Conformations_file_loader<Conformation> Conformations_loader;

//Potential Energy definition
//typedef SBL::Models::T_Unit_system_traits_none_AKMA<FT> UST_base;
typedef SBL::Models::T_Unit_system_traits_AKMA<FT> UST_base;
typedef SBL::Models::T_Unit_system_traits_for_potential_energy<UST_base> Unit_system_traits;
//Potential energy
typedef SBL::IO::T_Potential_energy_parameters<Covalent_structure, Unit_system_traits>                      Potential_energy_parameters;


//Visitors

typedef SBL::CSB::T_Bonded_particles_visitor<Covalent_structure>   Bonds_visitor;
typedef SBL::CSB::T_Bond_angles_visitor<Covalent_structure>        Bond_angles_visitor;
typedef SBL::CSB::T_Dihedral_angles_visitor<Covalent_structure>    Proper_angles_visitor;
//typedef SBL::CSB::T_Unbonded_particles_visitor<Covalent_structure> Non_bonded_visitor;
typedef SBL::CSB::T_Unbonded_particles_with_threshold_visitor<Covalent_structure, Conformation> Non_bonded_visitor;

//Terms

typedef SBL::CSB::T_Molecular_potential_energy_bond_length_hessian_harmonic
<Conformation, Covalent_structure, Potential_energy_parameters>                                        Bond_length_hessian_term;
typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_hessian_harmonic
<Conformation, Covalent_structure, Potential_energy_parameters>                                        Bond_angle_hessian_term;
typedef SBL::CSB::T_Molecular_potential_energy_torsion_angle_hessian_in_linear_structure
<Conformation, Covalent_structure, Potential_energy_parameters>                                        Torsion_angle_hessian_term;

typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_hessian
<Conformation, Covalent_structure, Potential_energy_parameters>                                        Lennard_Jones_hessian_term;

//Contributions



typedef SBL::CSB::T_Molecular_potential_energy_hessian_contribution<Bonds_visitor, Bond_length_hessian_term> Bond_length_hessian_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_hessian_contribution<Bond_angles_visitor, Bond_angle_hessian_term> Bond_angle_hessian_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_hessian_contribution<Proper_angles_visitor, Torsion_angle_hessian_term> Torsion_angle_hessian_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_hessian_contribution<Non_bonded_visitor, Lennard_Jones_hessian_term> Lennard_Jones_hessian_contribution;


typedef Lennard_Jones_hessian_contribution::Molar_energy_hessian_quantity Molar_energy_hessian_quantity;
