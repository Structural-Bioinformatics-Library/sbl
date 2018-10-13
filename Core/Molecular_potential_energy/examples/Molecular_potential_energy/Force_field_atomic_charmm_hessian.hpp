#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>
#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>
#include <SBL/Models/Unit_system_traits_AKMA.hpp>
#include <SBL/Models/Unit_system_traits_none_AKMA.hpp>

//#include <SBL/CSB/Particle_info_for_force_field.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader_from_PDB.hpp>

#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/CSB/Molecular_potential_energy_hessian.hpp>
#include <SBL/IO/Potential_energy_parameters.hpp>
#include <CGAL/Interval_nt.h>

#include <SBL/CSB/Molecular_potential_energy_structure_parameters_traits_default.hpp>
#include <SBL/CSB/Molecular_potential_energy_structure_parameters_traits_optimal.hpp>


//Conformation definition
typedef double                                                 FT;
//typedef CGAL::Interval_nt<>                                    FT;

//typedef SBL::Models::T_Unit_system_traits_none_AKMA<FT> UST_base;
typedef SBL::Models::T_Unit_system_traits_AKMA<FT> UST_base;
typedef SBL::Models::T_Unit_system_traits_for_potential_energy<UST_base> Unit_system_traits;
typedef Unit_system_traits::Molar_energy_quantity                                                 Molar_energy;

typedef std::vector<FT>                                        Conformation;
typedef SBL::Models::T_Conformation_traits<Conformation>       Conformation_traits;
typedef SBL::Models::T_Conformations_file_loader<Conformation> Conformations_loader;

//Covalent Structure definition
typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>           Particle_traits;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>       Particle_info;
//typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                                                 Covalent_structure_base;
//typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure_base>                       Covalent_structure_builder;
//typedef SBL::IO::T_Molecular_covalent_structure_loader_from_PDB<Covalent_structure_base, Covalent_structure_builder> Covalent_structure_loader;
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>       Covalent_structure_base;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins
<Covalent_structure_base>                                             Covalent_structure_builder;
typedef SBL::IO::T_Molecular_covalent_structure_loader_from_PDB
<Particle_traits, Covalent_structure_base, Covalent_structure_builder>Covalent_structure_loader;


typedef SBL::IO::T_Potential_energy_parameters<Covalent_structure_base,
                                               Unit_system_traits,
                                               FT> Potential_energy_parameters_loader;


//typedef SBL::CSB::T_Molecular_potential_energy_structure_parameters_traits_default
//<Covalent_structure_base, Potential_energy_parameters_loader>                          Structure_parameters_traits;
typedef SBL::CSB::T_Molecular_potential_energy_structure_parameters_traits_optimal
<Covalent_structure_base, Potential_energy_parameters_loader>                          Structure_parameters_traits;

typedef Structure_parameters_traits::Covalent_structure          Covalent_structure;
typedef Structure_parameters_traits::Potential_energy_parameters Potential_energy_parameters;
typedef Structure_parameters_traits::Build_structure_parameters  Build_structure_parameters;


//Visitors

typedef SBL::CSB::T_Bonded_particles_visitor<Covalent_structure>   Bonds_visitor;
typedef SBL::CSB::T_Bond_angles_visitor<Covalent_structure>        Bond_angles_visitor;
typedef SBL::CSB::T_Dihedral_angles_visitor<Covalent_structure>    Proper_angles_visitor;
typedef SBL::CSB::T_Unbonded_particles_with_threshold_visitor<Covalent_structure, Conformation>        Non_bonded_visitor;

//Terms

typedef SBL::CSB::T_Molecular_potential_energy_bonded_contribution
<Conformation, Covalent_structure, Potential_energy_parameters>                                   Bonded_contributions;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
<Conformation, Covalent_structure, Potential_energy_parameters>                                        Lennard_Jones_term;
typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_term
<Conformation, Covalent_structure, Potential_energy_parameters>                                      Electrostatic_term;

typedef SBL::CSB::T_Molecular_potential_energy_bond_length_hessian_harmonic
<Conformation, Covalent_structure, Potential_energy_parameters>                                        Bond_length_hessian_term;
typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_hessian_harmonic
<Conformation, Covalent_structure, Potential_energy_parameters>                                        Bond_angle_hessian_term;
typedef SBL::CSB::T_Molecular_potential_energy_torsion_angle_hessian_periodic
<Conformation, Covalent_structure, Potential_energy_parameters>                                        Torsion_angle_hessian_term;

typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_hessian
<Conformation, Covalent_structure, Potential_energy_parameters>                                        Lennard_Jones_hessian_term;
typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_hessian
<Conformation, Covalent_structure, Potential_energy_parameters>                                      Electrostatic_hessian_term;

//Contributions


typedef SBL::CSB::T_Molecular_potential_energy_bonded_contribution
<Conformation, Covalent_structure, Potential_energy_parameters>                                   Bonded_contributions;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<Non_bonded_visitor, Lennard_Jones_term, Electrostatic_term>                                     Non_bonded_contributions;

typedef SBL::CSB::T_Molecular_potential_energy_hessian_contribution<Bonds_visitor, Bond_length_hessian_term> Bond_length_hessian_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_hessian_contribution<Bond_angles_visitor, Bond_angle_hessian_term> Bond_angle_hessian_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_hessian_contribution<Proper_angles_visitor, Torsion_angle_hessian_term> Torsion_angle_hessian_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_hessian_contribution<Non_bonded_visitor, Lennard_Jones_hessian_term> Lennard_Jones_hessian_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_hessian_contribution<Non_bonded_visitor, Electrostatic_hessian_term> Electrostatic_hessian_contribution;



typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_hessian_Urey_Bradley
<Conformation, Covalent_structure, Potential_energy_parameters>                                      UB_hessian_term;
typedef SBL::CSB::T_Molecular_potential_energy_hessian_contribution<Bond_angles_visitor, UB_hessian_term> UB_hessian_contribution;


typedef Electrostatic_hessian_contribution::Molar_energy_hessian_quantity Molar_energy_hessian_quantity;

typedef SBL::CSB::T_Molecular_potential_energy_hessian
<Bond_length_hessian_contribution,
 Bond_angle_hessian_contribution,
 Torsion_angle_hessian_contribution,
 Lennard_Jones_hessian_contribution,
 Electrostatic_hessian_contribution,
 UB_hessian_contribution>                    Molecular_potential_energy_hessian;

typedef SBL::CSB::T_Molecular_potential_energy<Bonded_contributions,
                                               Non_bonded_contributions> Molecular_potential_energy;


typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_term_harmonic<Conformation, Covalent_structure, Potential_energy_parameters> Bond_angle_term;
typedef SBL::CSB::T_Molecular_potential_energy_bond_length_term_harmonic<Conformation, Covalent_structure, Potential_energy_parameters> Bond_length_term;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Bonds_visitor,Bond_length_term>  Bond_length_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Bond_angles_visitor,Bond_angle_term>  Bond_angles_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Non_bonded_visitor,Lennard_Jones_term>  LJ_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Non_bonded_visitor,Electrostatic_term>  Electrostatic_contribution;

typedef SBL::CSB::T_Molecular_potential_energy_numerical_hessian
<Molecular_potential_energy, Potential_energy_parameters>                               Molecular_potential_energy_numerical_hessian_angles;


