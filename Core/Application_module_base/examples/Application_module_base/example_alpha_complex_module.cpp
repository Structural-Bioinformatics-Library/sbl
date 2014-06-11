//TODO: the particles should inherit from the ESBTL ones for a more canonical form

#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>

#include <SBL/Modules/Application_manager_base.hpp>

//Traits class defining types about atoms
typedef SBL::Models::Default_atom_with_epick_traits Particle_traits;

//Representation of a molecular system in ESBTL
typedef Particle_traits::Molecular_system           Molecular_system;
  
//File loader for PDB files
typedef SBL::Models::T_PDB_file_loader<Molecular_system> File_loader;

//Traits class used as parameter of all modules
struct Traits
{

  struct Alpha_complex_of_molecular_model_module_input : public SBL::Modules::Application_module_base::Module_input
  {
    Molecular_system::Model::Atoms_iterator* particles_begin;
    Molecular_system::Model::Atoms_iterator* particles_end;
    Particle_traits::FT                     added_radius;
    File_loader*                            file_loader_ptr;
    Alpha_complex_of_molecular_model_module_input(File_loader& file_loader)
      : file_loader_ptr(&file_loader),
	particles_begin(NULL),
	particles_end(NULL)
    {
    }
    ~Alpha_complex_of_molecular_model_module_input(void)
    {
      if(particles_begin != NULL)
	delete particles_begin;
      if(particles_end != NULL)
	delete particles_end;
    }
    void build(void)
    {
      particles_begin = new Molecular_system::Model::Atoms_iterator(file_loader_ptr->get_data().get_or_create_model(file_loader_ptr->get_model_number()).atoms_begin());
      particles_end   = new Molecular_system::Model::Atoms_iterator(file_loader_ptr->get_data().get_or_create_model(file_loader_ptr->get_model_number()).atoms_end());
      added_radius = file_loader_ptr->get_radius_of_water_probe();
    }
  };//end struct Alpha_complex_of_molecular_model_module_input

  //Output of Alpha_complex_of_molecular_model module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model
  <Particle_traits>                                        Alpha_complex_of_molecular_model;

};//end struct Traits





//Manager of the application
struct Manager : public SBL::Modules::Application_manager_base
{
  typedef SBL::Modules::Application_manager_base           Base;

  //Module for loading a file
  File_loader                                             file_loader;

  Traits::Alpha_complex_of_molecular_model_module_input   alpha_complex_input;

  //Module for building the alpha-complex
  SBL::Modules::T_Alpha_complex_of_molecular_model_module
  <Traits>                                                alpha_complex_module;

  //Initializes the manager by adding the modules
  inline Manager(const std::string& application_name): 
    Base(application_name),
    alpha_complex_input(file_loader)
  {
    Base::add_file_loader(file_loader);
    Base::add_module(alpha_complex_module, "Building the alpha-complex", alpha_complex_input);
  }

};//end struct Manager

int main(int argc, char *argv[])
{
  Manager app("sbl-alpha-complex-pdb");
  app.parse_command_line(argc, argv);
  if(!app.file_loader.load(app.verbose(), app.log()))
    return 1;

  app.run();
  app.statistics();

  return 0;
}
