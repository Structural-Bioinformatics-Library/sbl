#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>

#include <SBL/Modules/Module_based_workflow.hpp>
  
//First, we declare the types used in the Traits class of the modules
struct Traits
{

  //Traits class defining types about atoms
  typedef SBL::Models::Default_atom_with_epick_traits                   Particle_traits;
  
  //Representation of a molecular system in ESBTL
  typedef Particle_traits::Molecular_system                             Molecular_system;

  //Input of alpha-complex-module
  typedef std::vector<Particle_traits::Atom>                            Particles_container;

  //Output of alpha-complex module, Input of volume module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits> Alpha_complex;
  
};//end struct Traits

//Second, we instantiate the modules
typedef SBL::Modules::Module_based_workflow                             Workflow;

//File loader for PDB files
typedef SBL::Models::T_PDB_file_loader<Traits::Molecular_system>        PDB_file_loader;

typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits> Alpha_complex_module;

typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits>  Volume_module;

//Third, we define how to link the loaders and the modules in the workflow
void set_particles_for_alpha_complex(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{std::copy(((PDB_file_loader&)loader).get_data().get_model(((PDB_file_loader&)loader).get_model_number()).atoms_begin(),
	    ((PDB_file_loader&)loader).get_data().get_model(((PDB_file_loader&)loader).get_model_number()).atoms_end(),
	    std::back_inserter(((Alpha_complex_module&)module).get_particles()));}

void set_radius_for_alpha_complex(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{((Alpha_complex_module&)module).get_triangulation().set_added_radius(((PDB_file_loader&)loader).get_radius_of_water_probe());}

void set_alpha_complex_for_volume(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{((Volume_module&)module_out).get_alpha_complex() = &((Alpha_complex_module&)module_in).get_alpha_complex();}

//Fourth, we define the workflow itself and start it
int main(int argc, char *argv[])
{
  Workflow workflow("example-vorlume-pdb");

  Workflow::Vertex pdb_loader = workflow.register_loader<PDB_file_loader>("PDB File Loader");

  Workflow::Vertex acomplex = workflow.register_module<Alpha_complex_module>("Alpha Complex");
  //The order of insertion of edges is important: insert first optional input, then mandatory input
  workflow.join_loader_to_module(pdb_loader, acomplex, &set_radius_for_alpha_complex, "water probe radius");
  workflow.join_loader_to_module(pdb_loader, acomplex, &set_particles_for_alpha_complex, "particles");

  Workflow::Vertex volume = workflow.register_module<Volume_module>("Volume");
  workflow.join_modules(acomplex, volume, &set_alpha_complex_for_volume, "alpha-complex");

  workflow.set_end_module(volume);
  
  workflow.parse_command_line(argc, argv);
  workflow.start();
  
  return 0;
}
