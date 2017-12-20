//! \addExecutableToApplications{rigid_blocks_conformations.exe, Compares two conformations of a protein structure and searches for regions of increased rigidity, Rigid_blocks}


#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>
#include <SBL/Models/Domain_annotator_for_particles.hpp>

#include "Rigid_blocks_conformations_traits.hpp"
#include "Rigid_blocks_conformations_workflow.hpp"

struct Annotations
{
  string domain;

  template<class Archive>
  void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("Domain", domain);
  }
};

typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<Annotations>                             Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>                                          File_loader;
typedef Particle_traits::Annotator_default                                                                         Annotator_default;
typedef SBL::Models::T_Domain_annotator_for_particles<Annotations>                                                 Domain_annotator;
typedef SBL::Models::T_Particle_annotator_collector
<Annotator_default, Domain_annotator>                                                                              Annotations_loader;



typedef T_Rigid_blocks_conformations_traits<File_loader, Annotations_loader, Particle_traits, Annotations>         Traits;
typedef T_Rigid_blocks_conformations_workflow<Traits>                                                              Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-rigid-blocks-conformations", "This executable takes as input two PDB files.");
  workflow.start(argc, argv);
  workflow.report_persistent_motifs();
  return 0;
}

