//! \addExecutableToApplications{sbl-structural-motifs-chains-apurva.exe, Compares two protein structures and searches for regions of increased rigidity, Structural_motifs}

#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
// MCS
#include <SBL/CSB/Molecular_covalent_structure.hpp>
// Builder
#include <SBL/CSB/Molecular_covalent_structure_builder_biomolecules.hpp>
// Loader
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>
// Protein rep
#include <SBL/CSB/Protein_representation.hpp>
#include <SBL/IO/Protein_representation_loader.hpp>
// Domain annotations
#include <SBL/Models/Domain_annotator_for_particles.hpp>

#include "Local_structural_motifs_apurva_traits.hpp"
#include "Structural_motifs_workflow.hpp"

// Annotation used for domains
struct Annotations
{
  string domain;
  template<class Archive>
  void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("Domain", domain);
  }
};

// NB: due to Annotation above: we cannot reuse types from Protein_representation_instantiations.hpp and I to rederive all types
// Annotated atom
typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<Annotations>                                   Atom_HIATloc;
// MCS with that atom
typedef SBL::CSB::T_Molecular_covalent_structure< SBL::CSB::T_Particle_info_for_biomolecules<Atom_HIATloc>>              MCS_HIATloc;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<MCS_HIATloc>                                       MCS_builder_proteins_HIATloc;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_nucleic_acids<MCS_HIATloc>                                  MCS_builder_NA_HIATloc;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_biomolecules<MCS_builder_proteins_HIATloc, MCS_builder_NA_HIATloc> MCS_builder_biomols_HIATloc;
typedef SBL::IO::T_Molecular_covalent_structure_loader<MCS_builder_biomols_HIATloc>                                      MCS_loader_biomols_HIATloc;
// Protein rep
typedef SBL::CSB::T_Protein_representation<SBL::CSB::T_Polypeptide_chain_representation<Atom_HIATloc, MCS_HIATloc, std::vector<double>>>     Protein_representation_HIATloc;
typedef SBL::IO::T_Protein_representation_loader<Protein_representation_HIATloc, MCS_loader_biomols_HIATloc>                                 Protein_loader_HIATloc;

// Annotations
typedef typename Protein_representation_HIATloc::Particle_traits                                                        Particle_traits;
typedef Particle_traits::Annotator_default                                                                              Annotator_default;
typedef SBL::Models::T_Domain_annotator_for_particles<Annotations>                                                      Domain_annotator;
typedef SBL::Models::T_Particle_annotator_collector<Annotator_default, Domain_annotator>                                Annotations_loader;

typedef T_Structural_motifs_traits<Annotations_loader, Protein_representation_HIATloc, Protein_loader_HIATloc>                Traits;
typedef T_Structural_motifs_workflow<Traits>                                                                            Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-structural-motifs-chains-apurva", "This executable takes as input two PDB files.");
  workflow.start(argc, argv);
  workflow.report_persistent_motifs();
  return 0;
}

