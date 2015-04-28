//! \sbl_add_executable_to_Applications{sbl-vorlume-pdb-sse.exe, Computes the volume of a molecular complex from a PDB file, and stores SSE information per atom in the output files, Space_filling_model_surface_volume}

#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
#include <SBL/Models/Generic_annotator.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

//! [annotations]
//Annotation for checking if an atom is in a secondary structure element
struct SSE_annotation
{
  bool is_in_sse;
  friend class access;
  template <class Archive>
  void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {ar & boost::serialization::make_nvp("is_in_sse", is_in_sse);}
};

//Add to the annotations a name, a radius, and a list of optional annotations
typedef SBL::Models::T_Name_and_radius_annotations<double, SSE_annotation>                  Name_and_radius_and_SSE_annotations;
typedef SBL::Models::T_Dynamic_annotator_for_atoms<>::T_Annotations_with_dynamic
<Name_and_radius_and_SSE_annotations>                                                       Annotations;
//! [annotations]

typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits_epick<Annotations>Particle_traits;

typedef Particle_traits::Particle_type                                                      Particle_type;

//! [annotators]

//Defining the annotator for the SSE by defining the name of the annotator and how to set the annotation.
struct Get_SSE_annotator_name
{std::string operator()(void)const{return "SSE Annotator";}};
struct Set_SSE_annotation{void operator()(Particle_type& p)const
  {p.get_annotations().is_in_sse = (p.residue().chain().model().system().get_secondary_structure_element_of(p) != NULL);}};
typedef SBL::Models::T_Generic_annotator_without_file<SSE_annotation, 
						      Set_SSE_annotation,
						      Get_SSE_annotator_name>               SSE_annotator;

//Defining the other base annotators for the name, radius and optional annotations
typedef SBL::Models::T_Name_annotator_for_atoms<>                                           Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name <double>          Radius_annotator;
typedef SBL::Models::T_Dynamic_annotator_for_atoms<>                                        Dynamic_annotator;

//Combining all the annotators with the collector
typedef SBL::Models::T_Particle_annotator_collector
<SSE_annotator, Dynamic_annotator>                                                          SSE_and_dynamic_annotator;
typedef SBL::Models::T_Particle_annotator_collector
<Name_annotator, Radius_annotator>                                                          Name_and_radius_annotator;
typedef SBL::Models::T_Particle_annotator_collector
<SSE_and_dynamic_annotator, Name_and_radius_annotator>                                      Particle_annotator;
//! [annotators]

//Annotator for SSE from the generic annotator
    

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>                   Molecular_geometry_loader;

struct Particles_builder
{
  template <class OutputIterator>
  OutputIterator operator()(Molecular_geometry_loader& loader, OutputIterator out)const
  {
    assert(loader.get_data().has_model(loader.get_model_number()));
    return Particle_traits::Atom_with_hierarchical_infos_builder()(loader.get_data().get_model(loader.get_model_number()), out);
  }
};//end struct Particles_builder
  
  
typedef T_Space_filling_model_surface_volume_traits<Particle_traits, Molecular_geometry_loader,
						    Particle_annotator, Particles_builder>  Traits;
//hierarchical used for skipping useless info on particles in the xml file
typedef T_Space_filling_model_surface_volume_workflow<Traits>                               Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-vorlume-pdb-sse", "This executable takes as input a PDB file.");
  workflow.start(argc, argv);

  return 0;
}

