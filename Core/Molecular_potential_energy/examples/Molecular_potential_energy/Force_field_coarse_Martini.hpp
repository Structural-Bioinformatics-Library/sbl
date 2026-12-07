#include <SBL/CSB/Conformation_traits_vector.hpp>
#include <SBL/IO/Conformation_loader.h>
#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>
#include <SBL/Models/Unit_system_traits_AKMA.hpp>
#include <SBL/Models/Unit_system_traits_none_AKMA.hpp>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/CSB/Particle_info_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>
#include <SBL/CSB/Molecular_covalent_structure_instantiations.hpp>

#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/IO/Potential_energy_parameters_loader.hpp>
#include <SBL/CSB/Molecular_covalent_structure_FF_parameterized_builder.hpp>
#include <CGAL/Interval_nt.h>
#include "Conformation_builder_for_Martini.hpp"

typedef double                                                 FT;
//typedef CGAL::Interval_nt<>                                    FT;

//Covalent Structure definition: the full structure (all atoms), which gives the positions of
//the Martini beads, and the Martini structure have the same type
typedef SBL::CSB::MCS_HIT                       Covalent_structure_base;
typedef SBL::CSB::MCS_loader_biomols_HIT        Covalent_structure_loader;

//Conformation definition
typedef std::vector<FT>                                        Conformation;
typedef SBL::CSB::T_Conformation_traits<Conformation>       Conformation_traits;
typedef T_Conformation_builder_for_Martini<Conformation, Covalent_structure_base> Conformation_builder;
typedef SBL::IO::T_Conformation_loader<Conformation_builder> Conformations_loader;

//Potential Energy definition
//typedef SBL::Models::T_Unit_system_traits_none_AKMA<FT> UST_base;
typedef SBL::Models::T_Unit_system_traits_AKMA<FT> UST_base;
typedef SBL::Models::T_Unit_system_traits_for_potential_energy<UST_base> Unit_system_traits;

//Parameters: the loader reads the XML file; Build_structure_parameters makes from the Martini structure
//as loaded the covalent structure the energy works on, and its parameters
typedef SBL::IO::T_Potential_energy_parameters_loader<Covalent_structure_base, Unit_system_traits, FT> Potential_energy_parameters_loader;
typedef SBL::CSB::T_Molecular_covalent_structure_FF_parameterized_builder
<Covalent_structure_base, Potential_energy_parameters_loader>                        Build_structure_parameters;
typedef Build_structure_parameters::Covalent_structure                              Covalent_structure;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<SBL::CSB::T_Bonded_particles_visitor<Covalent_structure>,
 SBL::CSB::T_Molecular_potential_energy_bond_length_term_harmonic
 <Conformation, Covalent_structure>
 >                                                                                   Bond_length_contribution;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<SBL::CSB::T_Bond_angles_visitor<Covalent_structure>,
 SBL::CSB::T_Molecular_potential_energy_bond_angle_term_harmonic
 <Conformation, Covalent_structure>
 >                                                                                   Bond_angle_contribution;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<SBL::CSB::T_Dihedral_angles_visitor<Covalent_structure>,
 SBL::CSB::T_Molecular_potential_energy_torsion_angle_term_periodic
 <Conformation, Covalent_structure>
 >                                                                                   Dihedral_angle_contribution;

typedef SBL::CSB::T_Unbonded_particles_visitor<Covalent_structure>                   Non_bonded_visitor;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
<Conformation, Covalent_structure>                      Lennard_Jones_term;
typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_term
<Conformation, Covalent_structure>                      Electrostatic_term;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<Non_bonded_visitor, Lennard_Jones_term, Electrostatic_term>                         Potential_energy_non_bonded;

typedef Unit_system_traits::Molar_energy_quantity                                                      Molar_energy;

