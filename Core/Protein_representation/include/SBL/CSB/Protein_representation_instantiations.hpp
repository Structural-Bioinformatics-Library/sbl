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

#include <SBL/CSB/Molecular_covalent_structure_builder_biomolecules.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>

#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#include <SBL/CSB/Protein_representation.hpp>
#include <SBL/IO/Protein_representation_loader.hpp>

#include <SBL/CSB/Molecular_covalent_structure_instantiations.hpp>

//#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
//#include <SBL/CSB/Conformation_traits_vector.hpp>



//todo: in Protein_represenation: make it possible to recover the Molecular_system from the Particle_traits
// typedef typename Particle_traits::Molecular_system                                                         Molecular_system;


namespace SBL {
  namespace CSB {
    // // ParticleTraits = SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>,
    // typedef SBL::CSB::T_Protein_representation<
    //   SBL::CSB::T_Polypeptide_chain_representation<
    // 	SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>,
    // 	SBL::CSB::T_Molecular_covalent_structure<SBL::CSB::T_Particle_info_for_biomolecules<SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>>>,
    // 	std::vector<double>>
    //   >     Default_protein_representation_old;

    // Recall the following
    // template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>        class T_Polypeptide_chain_representation;

    // NEW
    // Particle traits: SBL::Models::T_Atom_with_flat_info_traits<>
    /*
    typedef SBL::CSB::T_Protein_representation<
      SBL::CSB::T_Polypeptide_chain_representation<
	SBL::Models::T_Atom_with_flat_info_traits<>,
	SBL::CSB::T_Molecular_covalent_structure<SBL::CSB::T_Particle_info_for_biomolecules<SBL::Models::T_Atom_with_flat_info_traits<>>>,
	std::vector<double>>
      >     Protein_representation_FIT;
    typedef SBL::IO::T_Protein_representation_loader<Protein_representation_FIT>                                 Protein_loader_FIT;


    // Particle traits: SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>
    typedef SBL::CSB::T_Protein_representation<
      SBL::CSB::T_Polypeptide_chain_representation<
	SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>,
	SBL::CSB::T_Molecular_covalent_structure<SBL::CSB::T_Particle_info_for_biomolecules<SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>>>,
	std::vector<double>>
      >     Protein_representation_FIAT;
    typedef SBL::IO::T_Protein_representation_loader<Protein_representation_FIAT>                                 Protein_loader_FIAT;

    // Particle traits: SBL::Models::T_Atom_with_hierarchical_info_traits<>
    typedef SBL::CSB::T_Protein_representation<
      SBL::CSB::T_Polypeptide_chain_representation<
	SBL::Models::T_Atom_with_hierarchical_info_traits<>,
	SBL::CSB::T_Molecular_covalent_structure<SBL::CSB::T_Particle_info_for_biomolecules<SBL::Models::T_Atom_with_hierarchical_info_traits<>>>,
	std::vector<double>>
      >     Protein_representation_HIT_old;
    */
    typedef SBL::CSB::T_Protein_representation<SBL::CSB::T_Polypeptide_chain_representation<Atom_FIT, MCS_FIT, std::vector<double>>>     Protein_representation_FIT;
    typedef SBL::IO::T_Protein_representation_loader<Protein_representation_FIT, MCS_loader_biomols_FIT>                                 Protein_loader_FIT;

    typedef SBL::CSB::T_Protein_representation<SBL::CSB::T_Polypeptide_chain_representation<Atom_FIAT, MCS_FIAT, std::vector<double>>>   Protein_representation_FIAT;
    typedef SBL::IO::T_Protein_representation_loader<Protein_representation_FIAT, MCS_loader_biomols_FIAT>                               Protein_loader_FIAT;
    
    typedef SBL::CSB::T_Protein_representation<SBL::CSB::T_Polypeptide_chain_representation<Atom_HIT, MCS_HIT, std::vector<double>>>     Protein_representation_HIT;
    typedef SBL::IO::T_Protein_representation_loader<Protein_representation_HIT, MCS_loader_biomols_HIT>                                 Protein_loader_HIT;
   
    typedef SBL::CSB::T_Protein_representation<SBL::CSB::T_Polypeptide_chain_representation<Atom_HIAT, MCS_HIAT, std::vector<double>>>     Protein_representation_HIAT;
    typedef SBL::IO::T_Protein_representation_loader<Protein_representation_HIAT, MCS_loader_biomols_HIAT>                                 Protein_loader_HIAT;


/*
    // Particle traits: SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>
    typedef SBL::CSB::T_Protein_representation<
      SBL::CSB::T_Polypeptide_chain_representation<
	SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>,
	SBL::CSB::T_Molecular_covalent_structure<SBL::CSB::T_Particle_info_for_biomolecules<SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>>>,
	std::vector<double>>
      >     Protein_representation_HIAT;
    typedef SBL::IO::T_Protein_representation_loader<Protein_representation_HIAT>                                 Protein_loader_HIAT;
*/

  } // namespace SBL
} // namespace CSB
