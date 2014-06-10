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
      particles_builder(file_loader.get_data().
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
  typedef SBL::Modules::Application_manager_base           Base;

  //Module for loading a file
  Traits::File_loader                                     file_loader;

  //Module for building the alpha-complex
  SBL::Modules::T_Alpha_complex_of_molecular_model_module
  <Traits>                                                alpha_complex_module;

  //Initializes the manager by adding the modules
  inline Manager(const std::string& application_name): 
    Base(application_name)
  {
    Base::add_file_loader(file_loader);
    Base::add_module(alpha_complex_module);
  }
  
  //main function ofthe manager
  inline void run_application(void)
  {   
    //loads the PDB file
    if(!file_loader.load(Base::verbose(), Base::log()))
      return;

    //constructs the input data
    Traits::Input_data_builder::result_type particles;
    Traits::Input_data_builder()(file_loader, particles);

    //builds the alpha-complex
    Base::step_begin("Building the alpha-complex");
    alpha_complex_module.run(particles.begin(), particles.end(),
			     file_loader.get_radius_of_water_probe());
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
