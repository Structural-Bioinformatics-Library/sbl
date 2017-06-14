#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>
#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>
#include <SBL/Models/Unit_system_traits_AKMA.hpp>
#include <SBL/Models/Unit_system_traits_none_AKMA.hpp>

#include <SBL/CSB/Particle_info_for_force_field.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader_from_PDB.hpp>

#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/CSB/Molecular_potential_energy_gradient.hpp>
#include <SBL/IO/Potential_energy_parameters.hpp>
#include <CGAL/Interval_nt.h>

#include <SBL/IO/Potential_energy_parameters_optimal.hpp>
#include <SBL/CSB/Molecular_covalent_structure_optimal.hpp>

//Conformation definition
typedef double                                                 FT;
//typedef CGAL::Interval_nt<>                                    FT;
typedef std::vector<FT>                                        Conformation;
typedef SBL::Models::T_Conformation_traits<Conformation>       Conformation_traits;
typedef SBL::Models::T_Conformations_file_loader<Conformation> Conformations_loader;

//Covalent Structure definition
typedef SBL::CSB::Particle_info_for_force_field                                                                 Particle_info;
typedef SBL::CSB::Particle_info_for_force_field_optimal                                                         Particle_info_optimal;
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                                                 Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_optimal<Particle_info_optimal>                                 Covalent_structure_optimal;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure>                       Covalent_structure_builder;
typedef SBL::IO::T_Molecular_covalent_structure_loader_from_PDB<Covalent_structure, Covalent_structure_builder> Covalent_structure_loader;

//Potential Energy definition
//typedef SBL::Models::T_Unit_system_traits_none_AKMA<FT>                                           UST_base;
typedef SBL::Models::T_Unit_system_traits_AKMA<FT>                                                UST_base;
typedef SBL::Models::T_Unit_system_traits_for_potential_energy<UST_base>                          Unit_system_traits;
typedef SBL::IO::T_Potential_energy_parameters
<Covalent_structure,
 Unit_system_traits,
 SBL::IO::T_Get_particle_name_default<Covalent_structure>, FT>                                    Potential_energy_parameters;
typedef SBL::IO::T_Potential_energy_parameters_optimal
<Covalent_structure_optimal,
 Unit_system_traits>                                                                              Potential_energy_parameters_optimal;

typedef SBL::CSB::T_Molecular_potential_energy_bonded_contribution
<Conformation, Covalent_structure, Potential_energy_parameters>                                   Bonded_contributions;

typedef Unit_system_traits::Molar_energy_quantity                                                 Molar_energy;

typedef SBL::CSB::T_Phi_psi_dihedral_angles_visitor<Covalent_structure>                          CMap_visitor;
typedef SBL::CSB::T_Molecular_potential_energy_cmap_term
<Conformation, Covalent_structure, Potential_energy_parameters>                                  CMap_term;
typedef SBL::CSB::T_Molecular_potential_energy_contribution
<CMap_visitor, CMap_term>                                                                        CMap_contribution;

typedef SBL::CSB::T_Unbonded_particles_with_threshold_visitor<Covalent_structure, Conformation>  Non_bonded_visitor;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
<Conformation, Covalent_structure, Potential_energy_parameters>                                  Lennard_Jones_term;
typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_term
<Conformation, Covalent_structure, Potential_energy_parameters>                                  Electrostatic_term;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<Non_bonded_visitor, Lennard_Jones_term, Electrostatic_term>                                     Non_bonded_contributions;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<Non_bonded_visitor, Electrostatic_term>                                                         QQ_contributions;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<Non_bonded_visitor, Lennard_Jones_term>                                                         LJ_contributions;



typedef SBL::CSB::T_Molecular_potential_energy_bonded_contribution
<Conformation, Covalent_structure_optimal, Potential_energy_parameters_optimal>                  Bonded_contributions_optimal;


typedef SBL::CSB::T_Unbonded_particles_with_threshold_visitor
<Covalent_structure_optimal, Conformation>                                                       Non_bonded_visitor_optimal;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
<Conformation, Covalent_structure_optimal, Potential_energy_parameters_optimal>                  Lennard_Jones_term_optimal;
typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_term
<Conformation, Covalent_structure_optimal, Potential_energy_parameters_optimal>                  Electrostatic_term_optimal;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<Non_bonded_visitor, Lennard_Jones_term_optimal, Electrostatic_term_optimal>                           Non_bonded_contributions_optimal;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<Non_bonded_visitor_optimal, Electrostatic_term_optimal>                                         QQ_contributions_optimal;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<Non_bonded_visitor_optimal, Lennard_Jones_term_optimal>                                         LJ_contributions_optimal;



