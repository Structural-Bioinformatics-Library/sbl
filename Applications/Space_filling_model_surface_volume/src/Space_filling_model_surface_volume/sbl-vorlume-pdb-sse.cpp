//! \sbl_add_executable_to_Applications{sbl-vorlume-pdb-sse.exe, Computes the volume of a molecular complex from a PDB file, and stores SSE information per atom in the output files, Space_filling_model_surface_volume}

#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
#include <SBL/Models/Generic_annotator.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/IO/Alpha_complex_of_molecular_model_molecular_draw.hpp>
#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

//! [sse-annotations]
//Annotation: contains at tag checking if the associated atom is in a SSE
struct SSE_annotation
{
  bool is_in_sse;
  friend class access;
  template <class Archive>
  void serialize(Archive& ar, const unsigned BOOST_PFTO int version){ar & boost::serialization::make_nvp("is_in_sse", is_in_sse);}
};
//! [sse-annotations]

//! [base-annotations]
typedef SBL::Models::T_Name_and_radius_annotations<double, SSE_annotation>        Name_and_radius_and_SSE_annotations;
typedef SBL::Models::T_Dynamic_annotator_for_atoms<>::T_Annotations_with_dynamic
<Name_and_radius_and_SSE_annotations>                                             Annotations;
//! [base-annotations]
//! [particle-and-base-annotations]


//! [base-annotators]
typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<Annotations>  Particle_traits;

//! [base-annotators]

//Use default annotator (for name, radius and optional annotations)
typedef Particle_traits::Annotator_default                                     Particle_annotator_base;
//! [particle-and-base-annotations]

//! [sse-annotations]

//Annotator: functor setting the SSE tag in the annotation of an atom.
class Set_SSE_annotation
{
public:
  template <class Particle>
  void operator()(Particle& p)const
  {
    p.get_annotations().is_in_sse = (p.residue().chain().model().system().get_secondary_structure_element_of(p) != NULL);
  }
};

//Annotator: functor returning a name specific to this annotator
class Get_SSE_annotator_name
{
public:
  std::string operator()(void)const{return "SSE Annotator";}
};

//Annotator for SSE from the generic annotator
typedef SBL::Models::T_Generic_annotator_without_file<SSE_annotation, 
						      Set_SSE_annotation,
						      Get_SSE_annotator_name>  Annotator_SSE;
    
//Collector of all used annotators
typedef SBL::Models::T_Particle_annotator_collector<Particle_annotator_base,
						    Annotator_SSE>             Particle_annotator;
//! [sse-annotations]


typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>      Molecular_geometry_loader;

typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>          Alpha_complex;

struct Particles_builder
{
  template <class OutputIterator>
  OutputIterator operator()(Molecular_geometry_loader& loader, OutputIterator out)const
  {
    assert(loader.get_data().has_model(loader.get_model_number()));
    Particle_traits::Atom_with_flat_infos_builder()(loader.get_data().get_model(loader.get_model_number()), 
					     std::back_inserter(*module.get_particles())); 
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

