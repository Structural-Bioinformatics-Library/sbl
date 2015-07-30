//! \sbl_add_program_to_Applications{sbl-vorlume-pdb-sse.exe, Computes the volume of a molecular complex from a PDB file, and stores SSE information per atom in the output files, Space_filling_model_surface_volume}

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
  
//Make a particle type with default annotations (name, radius and optional annotations) and SSE annotations
typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<SSE_annotation>Particle_traits;
typedef Particle_traits::Particle_type                                                   Particle_type;
//! [annotations]

//! [annotators]
//Defining the annotator for the SSE by defining the name of the annotator and how to set the annotation.
struct Get_SSE_annotator_name
{std::string operator()(void)const{return "SSE Annotator";}};

struct Set_SSE_annotation{void operator()(Particle_type& p)const
  {p.get_annotations().is_in_sse = (p.residue().chain().model().system().get_secondary_structure_element_of(p) != NULL);}};

typedef SBL::Models::T_Generic_annotator_without_file<SSE_annotation, 
						      Set_SSE_annotation,
						      Get_SSE_annotator_name>               SSE_annotator;

//Combining the default annotator of the particle type with this annotator
typedef Particle_traits::Annotator_default                                                  Annotator_default;
typedef SBL::Models::T_Particle_annotator_collector<SSE_annotator, Annotator_default>       Particle_annotator;
//! [annotators]

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>                   Molecular_geometry_loader;

class Particles_container
{
public:
  //iteration over atoms of the input model
  Particle_traits::Molecular_system::Model* model;
  Particle_traits::Molecular_system::Model::Atoms_iterator begin(void){return this->model->atoms_begin();}
  Particle_traits::Molecular_system::Model::Atoms_iterator end(void){return this->model->atoms_end();}
  //definitions for using back inserter for initializing this container.
  typedef Particle_traits::Molecular_system::Model&       reference;
  typedef const Particle_traits::Molecular_system::Model& const_reference;
  typedef Particle_traits::Molecular_system::Model  value_type;
  void push_back(reference m){this->model = &m;}
  void push_back(const_reference m){this->model = const_cast<Particle_traits::Molecular_system::Model*>(&m);}
};//end class Particles_container

class Particles_builder
{
public:
  template <class OutputIterator>
  OutputIterator operator()(Molecular_geometry_loader& loader, OutputIterator out)const
  {
    *out = loader.get_geometric_model();
    return out;
  }
};//end class Particles_builder
  


  
typedef T_Space_filling_model_surface_volume_traits<Particle_traits, Molecular_geometry_loader,
						    Particle_annotator, Particles_container, Particles_builder>  Traits;
//hierarchical used for skipping useless info on particles in the xml file
typedef T_Space_filling_model_surface_volume_workflow<Traits>                               Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-vorlume-pdb-sse", "This program takes as input a PDB file.");
  workflow.start(argc, argv);

  return 0;
}

