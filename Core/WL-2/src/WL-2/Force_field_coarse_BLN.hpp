#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>
#include <SBL/Models/Unit_system_traits_for_potential_energy.hpp>
#include <SBL/Models/Unit_system_traits_AKMA.hpp>
#include <SBL/Models/Unit_system_traits_none_AKMA.hpp>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_potential_energy_linear_structure.hpp>

#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/CSB/Molecular_potential_energy_gradient.hpp>
#include <SBL/IO/Potential_energy_parameters.hpp>
#include <CGAL/Interval_nt.h>
#include "Covalent_structure_builder_for_BLN69.hpp"
#include <SBL/CSB/Molecular_potential_energy_structure_parameters_traits_optimal.hpp>


typedef double                                                 FT;
//typedef CGAL::Interval_nt<>                                    FT;

//Covalent Structure definition
typedef SBL::CSB::T_Molecular_covalent_structure<>                 Covalent_structure_base;
typedef T_Covalent_structure_builder_for_BLN69<Covalent_structure_base> Covalent_structure_builder;


//Conformation definition
typedef std::vector<FT>                                        Conformation;
typedef SBL::Models::T_Conformation_traits<Conformation>       Conformation_traits;
typedef SBL::Models::T_Conformations_file_loader<Conformation> Conformations_loader;

//Potential Energy definition
//typedef SBL::Models::T_Unit_system_traits_none_AKMA<FT> UST_base;
typedef SBL::Models::T_Unit_system_traits_AKMA<FT> UST_base;
typedef SBL::Models::T_Unit_system_traits_for_potential_energy<UST_base> Unit_system_traits;
//Potential energy
typedef SBL::IO::T_Potential_energy_parameters<Covalent_structure_base, Unit_system_traits>  Potential_energy_parameters_loader;



//defining optimized structures
typedef SBL::CSB::T_Molecular_potential_energy_structure_parameters_traits_optimal
<Covalent_structure_base, Potential_energy_parameters_loader>                          Structure_parameters_traits;

typedef Structure_parameters_traits::Covalent_structure          Covalent_structure;
typedef Structure_parameters_traits::Potential_energy_parameters Potential_energy_parameters;
typedef Structure_parameters_traits::Build_structure_parameters  Build_structure_parameters;




typedef SBL::CSB::T_Molecular_potential_energy_linear_structure_bonded_contribution
<Conformation, Covalent_structure, Potential_energy_parameters>                         Potential_energy_bonded;




typedef SBL::CSB::T_Unbonded_particles_visitor<Covalent_structure>                      Non_bonded_visitor_e;
typedef SBL::CSB::T_Molecular_potential_energy_Lennard_Jones_term
<Conformation, Covalent_structure, Potential_energy_parameters>                         Lennard_Jones_term;

typedef SBL::CSB::T_Molecular_potential_energy_contribution
<Non_bonded_visitor_e, Lennard_Jones_term>                                                Potential_energy_non_bonded;

typedef SBL::CSB::T_Molecular_potential_energy
<Potential_energy_bonded, Potential_energy_non_bonded>                                  Molecular_potential_energy;
typedef SBL::CSB::T_Molecular_potential_energy_numerical_gradient
<Molecular_potential_energy, Potential_energy_parameters>                               Molecular_potential_energy_numerical_gradient;

typedef Unit_system_traits::Molar_energy_quantity                                       Molar_energy;
typedef Unit_system_traits::Molar_energy_gradient_quantity                              Molar_energy_gradient;

