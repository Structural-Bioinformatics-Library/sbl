#include <iostream>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>
//Particles definition: a simple atom
#include <SBL/Models/Default_atom_traits.hpp>
//Alpha-complex for particles
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
//Modules
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>

//Traits and Modules
struct Traits
{
  typedef SBL::Models::Default_atom_with_epick_traits                       Particle_traits;
  typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system> File_loader;
typedef SBL::CSB::T_Alpha_complex_of_molecular_model
<SBL::Models::Default_atom_with_epick_traits, 
 CGAL::Alpha_shape_vertex_base_3, CGAL::Alpha_shape_cell_base_3, 
 CGAL::Alpha_shape_3>                                                       Alpha_complex;
  typedef std::vector<Particle_traits::Particle_base>                       Particles_container;
};
typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>     Alpha_complex_module;

//Joints
void set_particles_and_radius(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  Traits::File_loader& file_loader = (Traits::File_loader&)loader;
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module;
  
  std::copy(file_loader.get_data().get_model(file_loader.get_model_number()).atoms_begin(),
	    file_loader.get_data().get_model(file_loader.get_model_number()).atoms_end(),
	    std::back_inserter(alpha_complex_module.get_particles()));
  
  alpha_complex_module.get_triangulation().set_added_radius(file_loader.get_radius_of_water_probe());    
}

int main(int argc, char *argv[]){

  SBL::Modules::Module_based_workflow workflow;
  SBL::Modules::Module_based_workflow::Vertex file_loader = workflow.register_loader<Traits::File_loader>("File Loader");
  SBL::Modules::Module_based_workflow::Vertex alpha_complex_module = workflow.register_module<Alpha_complex_module>("Alpha Complex");
  workflow.make_loader_flow(file_loader, alpha_complex_module, &set_particles_and_radius, "particles and radius");

  workflow.set_end_module(alpha_complex_module);

  workflow.parse_command_line(argc, argv);
  workflow.start();

  return 0;
}

