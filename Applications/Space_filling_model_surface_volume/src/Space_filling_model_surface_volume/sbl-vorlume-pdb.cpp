//! \sbl_add_executable_to_Applications{sbl-vorlume-pdb.exe, Computes the volume of a molecular complex from a PDB file, Space_filling_model_surface_volume}

#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

//! [annotations]
//Make annotations with a name, a radius, and a list of optional annotations
typedef SBL::Models::T_Name_and_radius_annotations<double>                          Name_and_radius_annotations;
typedef SBL::Models::T_Dynamic_annotator_for_atoms<>::T_Annotations_with_dynamic
<Name_and_radius_annotations>                                                       Annotations;
//! [annotations]

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits_epick<Annotations>Particle_traits;

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>           Molecular_geometry_loader;

//! [annotators]
//Defining the base annotators for the name, radius and optional annotations
typedef SBL::Models::T_Name_annotator_for_atoms<>                                   Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name<double>   Radius_annotator;
typedef SBL::Models::T_Dynamic_annotator_for_atoms<>                                Dynamic_annotator;

//Combining all the annotators with the collector
typedef SBL::Models::T_Particle_annotator_collector
<Name_annotator, Radius_annotator>                                                  Name_and_radius_annotator;
typedef SBL::Models::T_Particle_annotator_collector
<Name_and_radius_annotator, Dynamic_annotator>                                      Particle_annotator;
//! [annotators]

struct Particles_builder
{
  template <class OutputIterator>
  OutputIterator operator()(Molecular_geometry_loader& loader, OutputIterator out)const
  {
    assert(loader.get_data(i).has_model(loader.get_model_number()));
    typename Particle_traits::Atom_with_flat_infos_builder()(loader.get_data().get_model(loader.get_model_number()), out);
  }
};//end struct Particles_builder

typedef T_Space_filling_model_surface_volume_traits<Particle_traits, Molecular_geometry_loader,
						    Particle_annotator, Particles_builder>  Traits;
//hierarchical used for skipping useless info on particles in the xml file
//typedef T_Space_filling_model_surface_volume_workflow<Traits>                             Workflow;
typedef T_Space_filling_model_surface_volume_workflow
<Traits, SBL::IO::T_Hierarchical_serialization_xml_oarchive<Traits::Alpha_complex::Vertex> > Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-vorlume-pdb", "This executable takes as input a PDB file.");
  workflow.start(argc, argv);

  return 0;
}

