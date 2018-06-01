#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>
#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>
#include <SBL/Models/Unit_system_traits_AKMA.hpp>
#include <SBL/Models/Unit_system_traits_none_AKMA.hpp>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader_from_PDB.hpp>

#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/IO/Potential_energy_parameters.hpp>
#include <CGAL/Interval_nt.h>
#include "Conformation_builder_for_Martini.hpp"

typedef double                                                 FT;
//typedef CGAL::Interval_nt<>                                    FT;

//Covalent Structure definition
typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>     Particle_traits;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                                                                 Particle_info;
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                                                 Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure>                       Covalent_structure_builder;
typedef SBL::IO::T_Molecular_covalent_structure_loader_from_PDB<Particle_traits, Covalent_structure, Covalent_structure_builder> Covalent_structure_loader;

//Conformation definition
typedef std::vector<FT>                                        Conformation;
typedef SBL::Models::T_Conformation_traits<Conformation>       Conformation_traits;
typedef T_Conformation_builder_for_Martini<Conformation, Covalent_structure>         Conformation_builder;
typedef SBL::Models::T_Conformations_file_loader<Conformation, Conformation_builder> Conformations_loader;

//Potential Energy definition
//typedef SBL::Models::T_Unit_system_traits_none_AKMA<FT> UST_base;
typedef SBL::Models::T_Unit_system_traits_AKMA<FT> UST_base;
typedef SBL::Models::T_Unit_system_traits_for_potential_energy<UST_base> Unit_system_traits;
typedef SBL::IO::T_Potential_energy_parameters<Covalent_structure,
					       Unit_system_traits,
					       SBL::IO::T_Get_particle_name_default<Covalent_structure>,
					       FT>                   Potential_energy_parameters;
typedef SBL::CSB::T_Molecular_potential_energy_contribution
<SBL::CSB::T_Bonded_particles_visitor<Covalent_structure>,
 SBL::CSB::T_Molecular_potential_energy_bond_length_term_harmonic
 <Conformation, Covalent_structure, Potential_energy_parameters>
 >                                                                                   Bond_length_contribution;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<SBL::CSB::T_Bond_angles_visitor<Covalent_structure>,
 SBL::CSB::T_Molecular_potential_energy_bond_angle_term_harmonic
 <Conformation, Covalent_structure, Potential_energy_parameters>
 >                                                                                   Bond_angle_contribution;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<SBL::CSB::T_Dihedral_angles_visitor<Covalent_structure>,
 SBL::CSB::T_Molecular_potential_energy_torsion_angle_term_periodic
 <Conformation, Covalent_structure, Potential_energy_parameters>
 >                                                                                   Dihedral_angle_contribution;

typedef SBL::CSB::T_Unbonded_particles_visitor<Covalent_structure>                   Non_bonded_visitor;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
<Conformation, Covalent_structure, Potential_energy_parameters>                      Lennard_Jones_term;
typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_term
<Conformation, Covalent_structure, Potential_energy_parameters>                      Electrostatic_term;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<Non_bonded_visitor, Lennard_Jones_term, Electrostatic_term>                         Potential_energy_non_bonded;

typedef Unit_system_traits::Molar_energy_quantity                                                      Molar_energy;

