//! \addExecutableToApplications{sbl-structural-motifs-chains-apurva.exe, Compares two protein structures and searches for regions of increased rigidity, Structural_motifs}

/*

#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>
*/
#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
// MCS
#include <SBL/CSB/Molecular_covalent_structure.hpp>
// Builder
#include <SBL/CSB/Molecular_covalent_structure_builder_biomolecules.hpp>
// Loader
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>

#include <SBL/CSB/Protein_representation.hpp>
#include <SBL/IO/Protein_representation_loader.hpp>



#include <SBL/Models/Domain_annotator_for_particles.hpp>

#include "Local_structural_motifs_apurva_traits.hpp"
#include "Structural_motifs_workflow.hpp"


struct Annotations
{
  string domain;

  template<class Archive>
  void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("Domain", domain);
  }
};

//typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<Annotations>                                  Particle_traits;


typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<Annotations>                                   Atom_HIAT;
typedef SBL::CSB::T_Molecular_covalent_structure< SBL::CSB::T_Particle_info_for_biomolecules<Atom_HIAT>>                  MCS_HIAT;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<SBL::CSB::MCS_HIAT>                                 MCS_builder_proteins_HIAT;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_nucleic_acids<SBL::CSB::MCS_HIAT>                            MCS_builder_NA_HIAT;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_biomolecules<MCS_builder_proteins_HIAT, MCS_builder_NA_HIAT> MCS_builder_biomols_HIAT;
typedef SBL::IO::T_Molecular_covalent_structure_loader<MCS_builder_biomols_HIAT>                                          MCS_loader_biomols_HIAT;

typedef SBL::CSB::T_Protein_representation<SBL::CSB::T_Polypeptide_chain_representation<Atom_HIAT, MCS_HIAT, std::vector<double>>>     Protein_representation_HIAT;
typedef SBL::IO::T_Protein_representation_loader<Protein_representation_HIAT, MCS_loader_biomols_HIAT>                                 Protein_loader_HIAT;

typedef typename Protein_representation_HIAT::Particle_traits                                                           Particle_traits;
typedef Particle_traits::Annotator_default                                                                              Annotator_default;

typedef SBL::Models::T_Domain_annotator_for_particles<Annotations>                                                      Domain_annotator;
typedef SBL::Models::T_Particle_annotator_collector<Annotator_default, Domain_annotator>                                Annotations_loader;

typedef T_Structural_motifs_traits<Annotations_loader, Protein_representation_HIAT, Protein_loader_HIAT>                Traits;
typedef T_Structural_motifs_workflow<Traits>                                                                            Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-structural-motifs-chains-apurva", "This executable takes as input two PDB files.");
  workflow.start(argc, argv);
  workflow.report_persistent_motifs();
  return 0;
}

