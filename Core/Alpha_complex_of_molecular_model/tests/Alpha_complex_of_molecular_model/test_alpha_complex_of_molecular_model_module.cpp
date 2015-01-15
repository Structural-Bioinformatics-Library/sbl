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

  typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system> File_loader;
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits, 
						       CGAL::Alpha_shape_vertex_base_3, 
						       CGAL::Alpha_shape_cell_base_3,
						       CGAL::Alpha_shape_3>     Alpha_complex;
  typedef std::vector<Particle_traits::Particle_base>                       Particles_container;
};
typedef SBL::Modules::T_Module_conjunction<Traits::File_loader, Traits::Annotations_loader>     Molecule_and_annotations_module;
typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>            Alpha_complex_module;

//Joints
void set_annotated_particles(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Molecule_and_annotations_module& and_module = (Molecule_and_annotations_module&)module_in;
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_out;
  
  std::copy(and_module.get_conjunction_1()->get_data().get_model(and_module.get_conjunction_1()->get_model_number()).atoms_begin(),
	    and_module.get_conjunction_1()->get_data().get_model(and_module.get_conjunction_1()->get_model_number()).atoms_end(),
	    std::back_inserter(alpha_complex_module.get_particles()));
  
  alpha_complex_module.get_triangulation().set_added_radius(and_module.get_conjunction_1()->get_radius_of_water_probe());    

  for(unsigned i = 0; i < alpha_complex_module.get_particles().size(); i++)
    (*and_module.get_conjunction_2())(alpha_complex_module.get_particles()[i]);
}

int main(int argc, char *argv[]){

  SBL::Modules::Module_based_workflow workflow;
  SBL::Modules::Module_based_workflow::Vertex file_loader = workflow.register_loader<Traits::File_loader>("File Loader");
  SBL::Modules::Module_based_workflow::Vertex annotations_loader = workflow.register_loader<Traits::Annotations_loader>("Annotations Loader");
  SBL::Modules::Module_based_workflow::Vertex file_and_annotations = workflow.make_conjunction<Traits::File_loader, Traits::Annotations_loader>(file_loader, annotations_loader);

  SBL::Modules::Module_based_workflow::Vertex alpha_complex_module = workflow.register_module<Alpha_complex_module>("Alpha Complex");
  workflow.make_module_flow(file_and_annotations, alpha_complex_module, &set_annotated_particles, "annotated particles");

  workflow.set_end_module(alpha_complex_module);

  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}

