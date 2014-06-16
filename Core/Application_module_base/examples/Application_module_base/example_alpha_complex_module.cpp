#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Application_manager_base.hpp>

//Traits class defining types about atoms
typedef SBL::Models::Default_atom_with_epick_traits Particle_traits;

//Representation of a molecular system in ESBTL
typedef Particle_traits::Molecular_system           Molecular_system;
  
//File loader for PDB files
typedef SBL::Models::T_PDB_file_loader<Molecular_system> PDB_file_loader;




// First, we declare the types used in the Traits class of the module
//Traits class used as parameter of all modules
struct Traits
{
  //Input of Alpha_complex_of_molecular_model module
  template <class ModuleInputBase> struct Alpha_complex_of_molecular_model_module_input;

  //Output of Alpha_complex_of_molecular_model module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits> Alpha_complex;

  typedef Particle_traits::Atom                                         Alpha_complex_point;
};//end struct Traits



// Second, we define the input classes of the different modules
//Input of Alpha_complex_of_molecular_model module
template <class ModuleInputBase>
struct Traits::Alpha_complex_of_molecular_model_module_input :   public ModuleInputBase
{
  //The input of the module is infered from the file loader
  File_loader*                             file_loader_ptr;

  
  Alpha_complex_of_molecular_model_module_input(File_loader& file_loader)
    : ModuleInputBase(), file_loader_ptr(&file_loader)
  {}

  //Before running the module, the input is constructed: at this step, the file loader is assumed to be full of atoms.
  void build(void)
  {
    std::copy(this->file_loader_ptr->get_data().get_or_create_model(this->file_loader_ptr->get_model_number()).atoms_begin(),
	      this->file_loader_ptr->get_data().get_or_create_model(this->file_loader_ptr->get_model_number()).atoms_end(),
	      std::back_inserter(ModuleInputBase::particles));
    ModuleInputBase::triangulation.set_added_radius(this->file_loader_ptr->get_radius_of_water_probe());
  }
};//end struct Alpha_complex_of_molecular_model_module_input


// Third, we create the manager for this application
//Manager of the application
struct Manager : public SBL::Modules::Application_manager_base
{

public:

  //All managers should inherit from this base.
  typedef SBL::Modules::Application_manager_base                          Base;

  //Module type for computing the alpha-complex of a molecular model.
  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits> Alpha_complex_module;

private:

  //Module for loading a file
  PDB_file_loader                         file_loader;

  //Input of the alpha-complex module.
  Alpha_complex_module::Module_input  alpha_complex_input;

  //Module for building the alpha-complex
  Alpha_complex_module                alpha_complex_module;

public:

  //Initializes the manager by adding the file loader and the  module
  inline Manager(const std::string& application_name): 
    Base(application_name),
    alpha_complex_input(file_loader)
  {
    Base::add_loader(file_loader);
    Base::add_module(alpha_complex_module, "Building the alpha-complex", &alpha_complex_input, false);
  }

};//end struct Manager


// Four, we assemble the application
int main(int argc, char *argv[])
{
  Manager app("sbl-alpha-complex-pdb");

  //Parses the command line options and set the values of attributes of file loaders and modules.
  app.parse_command_line(argc, argv);
  //Runs the modules sequentially, make the stats and report.
  app.run_application();

  return 0;
}
