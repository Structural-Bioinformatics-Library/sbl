#include <iostream>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

//Particles definition: a simple atom
#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>

//Adding an annotation
#include <SBL/Models/Generic_annotator.hpp>

//Alpha-complex for particles
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

//Modules
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>

//Traits and Modules
class Traits
{
public:

  //Annotation: is the atom in a SSE ?
  struct SSE_annotation
  {
    bool is_in_sse;
    friend class access;
    template <class Archive>
    void serialize(Archive& ar, const unsigned BOOST_PFTO int version){ ar & boost::serialization::make_nvp("is_in_sse", is_in_sse);}
  };

  //Annotator: functor setting the annotation of an atom.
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

  //Annotator for SSE
  typedef SBL::Models::T_Generic_annotator_without_file<SSE_annotation, 
							Set_SSE_annotation,
							Get_SSE_annotator_name>         Annotator_SSE;
    
  //Traits class defining the particle types
  typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits_epick<SSE_annotation>         Particle_traits;

  //Definition of the loaders and annotators
  typedef Particle_traits::Annotator_default                                            Annotator_default;
  typedef SBL::Models::T_Particle_annotator_collector<Annotator_default, Annotator_SSE> Annotator;
  typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>             Molecular_geometry_loader;

  //Requirements of the alpha-complex module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>                 Alpha_complex;
  typedef std::vector<Particle_traits::Particle_type>                                   Particles_container;
};

//Alpha-complex module
typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>  Alpha_complex_module;

int main(int argc, char *argv[]){

  //create an empty workflow
  SBL::Modules::Module_based_workflow workflow;

  //add the loaders
  Traits::Molecular_geometry_loader* file_loader = workflow.register_loader<Traits::Molecular_geometry_loader>("File Loader");
  Traits::Annotator* annotator = workflow.register_loader<Traits::Annotator>("Annotator");

  //add the module, and link it to the start vertex (first module) and to the end vertex (report module)
  SBL::Modules::Module_based_workflow::Vertex alpha_complex_vertex = workflow.register_module<Alpha_complex_module>("Alpha Complex");
  workflow.set_start_module(alpha_complex_vertex);
  workflow.set_end_module(alpha_complex_vertex);

  //parse the command line options and load the data
  workflow.parse_command_line(argc, argv);
  workflow.load();

  //initialize the modules with the loaded data
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)workflow.get_module(alpha_complex_vertex);
  alpha_complex_module.get_particles() = new Alpha_complex_module::Particles_container();
  std::copy(file_loader->get_data().get_model(file_loader->get_model_number()).atoms_begin(),
	    file_loader->get_data().get_model(file_loader->get_model_number()).atoms_end(),
	    std::back_inserter(*alpha_complex_module.get_particles()));
  for(unsigned i = 0; i < alpha_complex_module.get_particles()->size(); i++)
    (*annotator)((*alpha_complex_module.get_particles())[i]);

  //run the workflow
  workflow.start();

  return 0;
}

