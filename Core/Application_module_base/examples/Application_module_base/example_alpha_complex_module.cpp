//TODO: add a file loader inserter in the Application_manager_base class (we decoupled the file loader from the modules)

//TODO: the particles should inherit from the ESBTL ones for a more canonical form

#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

#include <SBL/Modules/File_loader_module.hpp>
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>

#include <SBL/Modules/Application_manager_base.hpp>

//Traits class defining types about atoms
typedef SBL::Models::Default_atom_with_epick_traits Particle_traits;

//Representation of a molecular system in ESBTL
typedef Particle_traits::Molecular_system           Molecular_system;

//Traits class used as parameter of all modules
struct Traits
{
  
  //File loader for PDB files
  typedef SBL::Models::T_PDB_file_loader<Molecular_system> File_loader;
  
  //Builds a vector of atoms from the molecular systems loaded from the input PDB file.
  struct Input_data_builder
  {
    typedef std::vector<Particle_traits::Atom> result_type;

    void operator()(File_loader& file_loader, result_type& data)const
    {
      Particle_traits::Default_atoms_builder particles_builder;
      for(unsigned i = 0; i < file_loader.get_data().size(); i++)
	particles_builder(file_loader.get_data()[i].
			  get_or_create_model(file_loader.get_model_number()),
			  std::back_inserter(data));
    }
  };//end struct Input_data_builder

  //Alpha complex for molecular models.
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model
  <Particle_traits>                                        Alpha_complex;

};//end struct Traits

//Manager of the application
struct Manager : public SBL::Modules::Application_manager_base
{
  typedef SBL::Modules::Application_manager_base                  Base;

  //Module for loading a file
  SBL::Modules::T_File_loader_module<Traits>              file_loader_module;

  //Module for building the alpha-complex
  SBL::Modules::T_Alpha_complex_of_molecular_model_module
  <Traits>                                                alpha_complex_module;

  //Initializes the manager by adding the modules
  inline Manager(const std::string& application_name): 
    Base(application_name)
  {
    Base::add_module(file_loader_module);
    Base::add_module(alpha_complex_module);
  }
  
  //main function ofthe manager
  inline void run_application(void)
  {   
    //loads the PDB file
    Base::step_begin("Loading File");
    file_loader_module.run();
    Base::step_end();

    //builds the alpha-complex
    Base::step_begin("Building Alpha-complex");
    alpha_complex_module.run(file_loader_module.get_input_data().begin(),
			     file_loader_module.get_input_data().end(),
			     file_loader_module.get_file_loader().get_radius_of_water_probe());
    Base::step_end();
    
    //show the statistics
    Base::statistics();
  }

};//end struct Manager

int main(int argc, char *argv[])
{
  Manager app("sbl-alpha-complex-pdb");
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
