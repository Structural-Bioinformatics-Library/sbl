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

#include <SBL/CSB/Polynucleotide_chain_representation.hpp>
#include <SBL/CSB/Nucleic_acid_representation.hpp>
#include <SBL/IO/Nucleic_acid_representation_loader.hpp>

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


    typedef SBL::CSB::T_Nucleic_acid_representation<SBL::CSB::T_Polynucleotide_chain_representation<Atom_FIT, MCS_FIT, std::vector<double>>>     Nucleic_acid_representation_FIT;
    typedef SBL::IO::T_Nucleic_acid_representation_loader<Nucleic_acid_representation_FIT, MCS_loader_biomols_FIT>                                 Nucleic_acid_loader_FIT;

    typedef SBL::CSB::T_Nucleic_acid_representation<SBL::CSB::T_Polynucleotide_chain_representation<Atom_FIAT, MCS_FIAT, std::vector<double>>>   Nucleic_acid_representation_FIAT;
    typedef SBL::IO::T_Nucleic_acid_representation_loader<Nucleic_acid_representation_FIAT, MCS_loader_biomols_FIAT>                               Nucleic_acid_loader_FIAT;
    
    typedef SBL::CSB::T_Nucleic_acid_representation<SBL::CSB::T_Polynucleotide_chain_representation<Atom_HIT, MCS_HIT, std::vector<double>>>     Nucleic_acid_representation_HIT;
    typedef SBL::IO::T_Nucleic_acid_representation_loader<Nucleic_acid_representation_HIT, MCS_loader_biomols_HIT>                                 Nucleic_acid_loader_HIT;
   
    typedef SBL::CSB::T_Nucleic_acid_representation<SBL::CSB::T_Polynucleotide_chain_representation<Atom_HIAT, MCS_HIAT, std::vector<double>>>     Nucleic_acid_representation_HIAT;
    typedef SBL::IO::T_Nucleic_acid_representation_loader<Nucleic_acid_representation_HIAT, MCS_loader_biomols_HIAT>                                 Nucleic_acid_loader_HIAT;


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
