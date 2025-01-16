#pragma once

#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

#include <boost/serialization/list.hpp>
#include <boost/serialization/serialization.hpp>
#include <boost/serialization/nvp.hpp>

// Various Atom models
#include <SBL/Models/Atom_with_flat_info_traits.hpp>                         // FIT
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>         // FIAT
#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>                 // HIT
#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp> // HIAT

#include <SBL/CSB/Molecular_covalent_structure.hpp>


namespace SBL {
  namespace CSB {

    // XFC: formerly in Molecular_covalent_structure.hpp
    typedef SBL::CSB::T_Molecular_covalent_structure<
      SBL::CSB::T_Particle_info_for_biomolecules<
	SBL::Models::T_Atom_with_hierarchical_info_traits<CGAL::Exact_predicates_inexact_constructions_kernel, SBL::CSB::Default_system_items>>
      > Default_molecular_covalent_structure;

    // NEW

    typedef SBL::Models::T_Atom_with_flat_info_traits<>                                                                Atom_FIT;
    typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>                                                Atom_FIAT;
    typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                                                        Atom_HIT;
    typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>                                        Atom_HIAT;
    
    typedef SBL::Models::T_Atom_with_flat_info_traits<CGAL::Exact_predicates_inexact_constructions_kernel, SBL::CSB::Default_system_items>                         Atom_FIT_EPIC;
    typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<CGAL::Exact_predicates_inexact_constructions_kernel, SBL::CSB::Default_system_items>         Atom_FIAT_EPIC;
    typedef SBL::Models::T_Atom_with_hierarchical_info_traits<CGAL::Exact_predicates_inexact_constructions_kernel, SBL::CSB::Default_system_items>                 Atom_HIT_EPIC;
    typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<CGAL::Exact_predicates_inexact_constructions_kernel, SBL::CSB::Default_system_items> Atom_HIAT_EPIC;
    

    typedef SBL::CSB::T_Molecular_covalent_structure< SBL::CSB::T_Particle_info_for_biomolecules<Atom_FIT>      MCS_FIT;
    typedef SBL::CSB::T_Molecular_covalent_structure< SBL::CSB::T_Particle_info_for_biomolecules<Atom_FIAT>     MCS_FIAT;
    typedef SBL::CSB::T_Molecular_covalent_structure< SBL::CSB::T_Particle_info_for_biomolecules<Atom_HIT>      MCS_HIT;
    typedef SBL::CSB::T_Molecular_covalent_structure< SBL::CSB::T_Particle_info_for_biomolecules<Atom_HIAT>     MCS_HIAT;
    
    typedef SBL::CSB::T_Molecular_covalent_structure< SBL::CSB::T_Particle_info_for_biomolecules<Atom_FIT_EPIC>      MCS_FIT_EPIC;
    typedef SBL::CSB::T_Molecular_covalent_structure< SBL::CSB::T_Particle_info_for_biomolecules<Atom_FIAT_EPIC>     MCS_FIAT_EPIC;
    typedef SBL::CSB::T_Molecular_covalent_structure< SBL::CSB::T_Particle_info_for_biomolecules<Atom_HIT_EPIC>      MCS_HIT_EPIC;
    typedef SBL::CSB::T_Molecular_covalent_structure< SBL::CSB::T_Particle_info_for_biomolecules<Atom_HIAT_EPIC>     MCS_HIAT_EPIC;


  } // namespace SBL
} // namespace CSB

