#include <iostream>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

//Particles definition: a simple atom
#include <SBL/Models/Default_annotated_atom_traits.hpp>

//Alpha-complex for particles
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

//Modules
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>

//Traits and Modules
class Traits
{
public:

  //Traits class defining the particle types
  typedef SBL::Models::Default_annotated_atom_with_epick_traits             Particle_traits;

  //Definition of the loaders
  typedef Particle_traits_base::Annotator_default                           Annotator;
  typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system> File_loader;

  //Requirements of the alpha-complex module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>     Alpha_complex;
  typedef std::vector<Particle_traits::Particle_type>                       Particles_container;
};

//Alpha-complex module
typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>     Alpha_complex_module;

int main(int argc, char *argv[]){

  //create an empty workflow
  SBL::Modules::Module_based_workflow workflow;

  //add the loaders
  Traits::File_loader* file_loader = workflow.register_loader<Traits::File_loader>("File Loader");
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

