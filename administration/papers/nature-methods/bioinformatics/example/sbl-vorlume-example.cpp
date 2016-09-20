//Loading the input file listing the 3D spheres.
#include <SBL/Models/Spheres_3_file_loader.hpp>

//Modules required for computing the volume of the union of balls.
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>

//Workflow
#include <SBL/Modules/Module_based_workflow.hpp>

//Models to be used for defining the context of the application.
#include <SBL/Models/Geometric_particle_traits.hpp>
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
//Alpha-complex module requirements for dumping VMD and PyMOL
//visualization files.
#include <SBL/IO/Alpha_complex_of_molecular_model_molecular_view.hpp>

//Traits class defining the types used by the modules
struct Traits
{   
  typedef SBL::Models::T_Geometric_particle_traits<>   Particle_traits;
  typedef std::vector<Particle_traits::Particle_type>  Particles_container;
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model
  <Particle_traits>                                    Alpha_complex;
};

//Definition of the loaders and modules to be used.
typedef SBL::Models::T_Spheres_3_file_loader
<Traits::Particle_traits::Particle_type>                        Loader;
typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module
<Traits>                                                        Alpha_complex_module;
typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module
<Traits>                                                        Surface_volume_module;

//Updating the alpha complex of the volume module from the previous
//module.
void set_alpha_complex(Alpha_complex_module* alpha_complex_module, 
		       Surface_volume_module* surface_volume_module)
{surface_volume_module->get_alpha_complex() = &alpha_complex_module->get_alpha_complex();}

int main(int argc, char *argv[]){
  if(argc < 2)
      return -1;


  //Build the workflow :
  SBL::Modules::Module_based_workflow workflow("sbl-vorlume-example");

  //-- add the loader.
  Loader* loader = workflow.add_loader<Loader>("Spheres Loader");

  //-- add the first module (alpha-complex)
  SBL::Modules::Module_based_workflow::Vertex u = workflow.register_module<Alpha_complex_module>("Alpha Complex");
  workflow.set_start_module(u);

  //-- add the second and last module (surface / volume)
  SBL::Modules::Module_based_workflow::Vertex v = workflow.register_module<Surface_volume_module>("Surface / Volume");
  workflow.set_end_module(v);

  //-- make a flow from the first to the second module, specifying how
  //to update the input of the second module from the output of the
  //first modue.
  workflow.make_module_flow(u, v, &set_alpha_complex, "alpha-complex");

  //Read command lines and initializee module's parameters.
  workflow.parse_command_line(argc, argv);

  //Load the data and initializes the alpha complex with the input 3D
  //spheres.
  workflow.load();
  ((Alpha_complex_module&)workflow.get_module(u)).get_particles() = &loader->get_geometric_model();

  //Starts the workflow
  workflow.start(); 

  return 0;
}
