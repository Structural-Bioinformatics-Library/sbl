#include <SBL/CSB/Conformation_traits_vector.hpp>
#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>
#include <SBL/Models/Unit_system_traits_AKMA.hpp>
#include <SBL/Models/Unit_system_traits_none_AKMA.hpp>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>

#include <SBL/IO/Conformation_loader.h>
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>

#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/IO/Potential_energy_parameters.hpp>
#include <CGAL/Interval_nt.h>

#include <SBL/CSB/Molecular_potential_energy_structure_parameters_traits_default.hpp>
#include <SBL/CSB/Molecular_potential_energy_structure_parameters_traits_optimal.hpp>

typedef double                                                 FT;

//Potential Energy definition
typedef SBL::Models::T_Unit_system_traits_AKMA<FT>                                                UST_base;
typedef SBL::Models::T_Unit_system_traits_for_potential_energy<UST_base>                          Unit_system_traits;

typedef Unit_system_traits::Molar_energy_quantity                                                 Molar_energy;


//Conformation definition
typedef std::vector<FT>                                        Conformation;
typedef SBL::CSB::T_Conformation_traits<Conformation>       Conformation_traits;
typedef SBL::CSB::T_Conformation_builder_cartesian_default<Conformation> Conformation_builder;
typedef SBL::IO::T_Conformation_loader<Conformation_builder> Conformations_loader;

//Covalent Structure definition
typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>     Particle_traits;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                                                                 Particle_info;

typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                                                 Covalent_structure_base;

typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure_base>                       Covalent_structure_builder;
typedef SBL::IO::T_Molecular_covalent_structure_loader<Covalent_structure_builder> Covalent_structure_loader;

//Parameters definition
typedef SBL::IO::T_Potential_energy_parameters<Covalent_structure_base, Unit_system_traits, FT>                        Potential_energy_parameters_loader;
typedef Unit_system_traits::Molar_energy_quantity                                                                      Molar_energy;

//typedef SBL::CSB::T_Molecular_potential_energy_structure_parameters_traits_optimal
typedef SBL::CSB::T_Molecular_potential_energy_structure_parameters_traits_default<Covalent_structure_base, Potential_energy_parameters_loader> PE_structure_parameters_traits;

typedef PE_structure_parameters_traits::Covalent_structure          Covalent_structure;
typedef PE_structure_parameters_traits::Potential_energy_parameters Potential_energy_parameters;
typedef PE_structure_parameters_traits::Build_structure_parameters  PE_build_structure_parameters;

typedef SBL::CSB::T_Molecular_potential_energy_bonded_contribution<Conformation, Covalent_structure, Potential_energy_parameters_loader>                                        Bonded_contributions;



typedef SBL::CSB::T_Bond_angles_visitor<Covalent_structure>                                                                                       Bond_angles_visitor;
typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_term_Urey_Bradley<Conformation, Covalent_structure, Potential_energy_parameters_loader>  Urey_Bradley_term;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Bond_angles_visitor, Urey_Bradley_term>                                                Urey_Bradley_contribution;

typedef SBL::CSB::T_Unbonded_particles_with_threshold_visitor<Covalent_structure, Conformation>                                                    Non_bonded_visitor;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term<Conformation, Covalent_structure, Potential_energy_parameters_loader>            Lennard_Jones_term;


typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_term<Conformation, Covalent_structure, Potential_energy_parameters_loader>            Electrostatic_term;

typedef SBL::CSB::T_Molecular_potential_energy_contribution<Non_bonded_visitor, Lennard_Jones_term>                                                LJ_contributions;
typedef SBL::CSB::T_Molecular_potential_energy_contribution<Non_bonded_visitor, Lennard_Jones_term, Electrostatic_term>                            Non_bonded_contributions;

typedef SBL::CSB::T_Molecular_potential_energy<Bonded_contributions, Non_bonded_contributions>                                                     Molecular_potential_energy;
