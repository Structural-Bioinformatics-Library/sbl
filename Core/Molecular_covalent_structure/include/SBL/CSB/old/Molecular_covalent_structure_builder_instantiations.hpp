#pragma once

#include <SBL/CSB/Molecular_covalent_structure_builder_biomolecules.hpp>
#include <SBL/CSB/Molecular_covalent_structure_instantiations.hpp>

// Instantiate the generic builders for proteins and nucleic acids


//typedef T_Molecular_covalent_structure_builder_for_proteins<SBL::CSB::Default_molecular_covalent_structure>      Cov_struct_builder_proteins;
//typedef T_Molecular_covalent_structure_builder_for_nucleic_acids<SBL::CSB::Default_molecular_covalent_structure> Cov_struct_builder_nucleic_acids;

typedef T_Molecular_covalent_structure_builder_for_proteins<SBL::CSB::MCS_HIT_EPIC>      Cov_struct_builder_proteins;
typedef T_Molecular_covalent_structure_builder_for_nucleic_acids<SBL::CSB::MCS_HIT_EPIC> Cov_struct_builder_nucleic_acids;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_biomolecules<Cov_struct_builder_proteins, Cov_struct_builder_nucleic_acids> Default_molecular_covalent_structure_builder;
