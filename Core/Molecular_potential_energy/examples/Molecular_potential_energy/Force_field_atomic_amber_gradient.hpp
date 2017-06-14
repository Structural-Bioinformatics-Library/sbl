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
//typedef SBL::Models::T_Unit_system_traits_none_AKMA<FT> UST_base;
typedef SBL::Models::T_Unit_system_traits_AKMA<FT> UST_base;
typedef SBL::Models::T_Unit_system_traits_for_potential_energy<UST_base> Unit_system_traits;
typedef SBL::IO::T_Potential_energy_parameters<Covalent_structure,
					       Unit_system_traits,
					       SBL::IO::T_Get_particle_name_default<Covalent_structure>,
					       FT> Potential_energy_parameters;

//Visitors

typedef SBL::CSB::T_Bonded_particles_visitor<Covalent_structure>   Bonds_visitor;
typedef SBL::CSB::T_Bond_angles_visitor<Covalent_structure>        Bond_angles_visitor;
typedef SBL::CSB::T_Dihedral_angles_visitor<Covalent_structure>    Proper_angles_visitor;
typedef SBL::CSB::T_Unbonded_particles_with_threshold_visitor<Covalent_structure, Conformation>        Non_bonded_visitor;

//Terms

typedef SBL::CSB::T_Molecular_potential_energy_bond_length_gradient_harmonic
<Conformation, Covalent_structure, Potential_energy_parameters>                                        Bond_length_gradient_term;
typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_gradient_harmonic
<Conformation, Covalent_structure, Potential_energy_parameters>                                        Bond_angle_gradient_term;
typedef SBL::CSB::T_Molecular_potential_energy_torsion_angle_gradient_periodic
<Conformation, Covalent_structure, Potential_energy_parameters>                                        Torsion_angle_gradient_term;

typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_gradient
<Conformation, Covalent_structure, Potential_energy_parameters>                                        Lennard_Jones_gradient_term;
typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_gradient
<Conformation, Covalent_structure, Potential_energy_parameters>                                      Electrostatic_gradient_term;


//Contributions

typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution<Bonds_visitor, Bond_length_gradient_term> Bond_length_gradient_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution<Bond_angles_visitor, Bond_angle_gradient_term> Bond_angle_gradient_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution<Proper_angles_visitor, Torsion_angle_gradient_term> Torsion_angle_gradient_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution<Non_bonded_visitor, Lennard_Jones_gradient_term> Lennard_Jones_gradient_contribution;
typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution<Non_bonded_visitor, Electrostatic_gradient_term> Electrostatic_gradient_contribution;

typedef Electrostatic_gradient_contribution::Molar_energy_gradient_quantity Molar_energy_gradient_quantity;





//optimal structures:
typedef SBL::IO::T_Potential_energy_parameters_optimal<Covalent_structure_optimal, Unit_system_traits>  Potential_energy_parameters_optimal;

typedef SBL::CSB::T_Bonded_particles_visitor<Covalent_structure_optimal>   Bonds_visitor_optimal;
typedef SBL::CSB::T_Bond_angles_visitor<Covalent_structure_optimal>        Bond_angles_visitor_optimal;
typedef SBL::CSB::T_Dihedral_angles_visitor<Covalent_structure_optimal>    Proper_angles_visitor_optimal;
typedef SBL::CSB::T_Unbonded_particles_with_threshold_visitor<Covalent_structure_optimal, Conformation>        Non_bonded_visitor_optimal;

//Terms

typedef SBL::CSB::T_Molecular_potential_energy_bond_length_gradient_harmonic
<Conformation, Covalent_structure_optimal, Potential_energy_parameters_optimal>                                        Bond_length_gradient_term_optimal;
typedef SBL::CSB::T_Molecular_potential_energy_bond_angle_gradient_harmonic
<Conformation, Covalent_structure_optimal, Potential_energy_parameters_optimal>                                        Bond_angle_gradient_term_optimal;
typedef SBL::CSB::T_Molecular_potential_energy_torsion_angle_gradient_periodic
<Conformation, Covalent_structure_optimal, Potential_energy_parameters_optimal>                                        Torsion_angle_gradient_term_optimal;

typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_gradient
<Conformation, Covalent_structure_optimal, Potential_energy_parameters_optimal>                                        Lennard_Jones_gradient_term_optimal;
typedef SBL::CSB::T_Molecular_potential_energy_electrostatic_gradient
<Conformation, Covalent_structure_optimal, Potential_energy_parameters_optimal>                                      Electrostatic_gradient_term_optimal;


//Contributions

typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution<Bonds_visitor_optimal, Bond_length_gradient_term_optimal> Bond_length_gradient_contribution_optimal;
typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution<Bond_angles_visitor_optimal, Bond_angle_gradient_term_optimal> Bond_angle_gradient_contribution_optimal;
typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution<Proper_angles_visitor_optimal, Torsion_angle_gradient_term_optimal> Torsion_angle_gradient_contribution_optimal;
typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution<Non_bonded_visitor_optimal, Lennard_Jones_gradient_term_optimal> Lennard_Jones_gradient_contribution_optimal;
typedef SBL::CSB::T_Molecular_potential_energy_gradient_contribution<Non_bonded_visitor_optimal, Electrostatic_gradient_term_optimal> Electrostatic_gradient_contribution_optimal;

