#include <iostream>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

//Annotations as radius
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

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
  typedef SBL::Models::Default_annotated_atom_with_epick_traits                       Particle_traits;

  typedef SBL::Models::T_Name_annotator_for_atoms<>                                              Name_annotator;
  typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name<Particle_traits::FT> Radius_annotator;
  typedef SBL::Models::T_Particle_annotator_collector<Name_annotator, Radius_annotator>          Annotations_loader;

  typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system> Molecular_geometric_model_loader;
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>     Alpha_complex;

  typedef std::vector<Particle_traits::Particle_type>                       Particles_container;
};

typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>     Alpha_complex_module;

int main(int argc, char *argv[]){

  SBL::Modules::Module_based_workflow workflow;

  Traits::Molecular_geometric_model_loader* file_loader = workflow.register_loader<Traits::Molecular_geometric_model_loader>("File Loader");
  Traits::Annotations_loader* annotations_loader = workflow.register_loader<Traits::Annotations_loader>("Annotations Loader");

  SBL::Modules::Module_based_workflow::Vertex alpha_complex_vertex = workflow.register_module<Alpha_complex_module>("Alpha Complex");
  workflow.set_start_module(alpha_complex_vertex);
  workflow.set_end_module(alpha_complex_vertex);

  workflow.parse_command_line(argc, argv);
  workflow.load();

  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)workflow.get_module(alpha_complex_vertex);
  alpha_complex_module.get_particles() = new Alpha_complex_module::Particles_container();
  std::copy(file_loader->get_data().get_model(file_loader->get_model_number()).atoms_begin(),
	    file_loader->get_data().get_model(file_loader->get_model_number()).atoms_end(),
	    std::back_inserter(*alpha_complex_module.get_particles()));
  for(unsigned i = 0; i < alpha_complex_module.get_particles()->size(); i++)
    (*annotations_loader)((*alpha_complex_module.get_particles())[i]);

  workflow.start();

  return 0;
}

