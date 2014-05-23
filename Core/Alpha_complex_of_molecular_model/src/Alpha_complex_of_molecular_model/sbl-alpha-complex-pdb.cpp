//! \addExecutableToApplications{sbl-alpha-complex.exe, Alpha-complex application test}

#include <SBL/Models/Default_application.hpp>
#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/Modules/File_loader_module.hpp>
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>

typedef SBL::Models::Default_atom_with_epick_traits::
Default_atoms_builder                                              ESBTL_particles_builder;

struct Traits
{
  typedef SBL::Models::Default_atom_with_epick_traits                Particle_traits;

  typedef SBL::Models::T_PDB_file_loader
  <SBL::Models::Default_atom_with_epick_traits::Molecular_system>    File_loader;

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
  };


  typedef SBL::CSB::T_Alpha_complex_of_molecular_model
  <Particle_traits>                                                  Alpha_complex;
};


typedef SBL::Modules::T_File_loader_module<Traits>                      File_loader_module;
typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits> Alpha_complex_of_molecular_model_module;

struct Manager : public SBL::Models::Default_application
{
  typedef SBL::Models::Default_application Base;

  File_loader_module*                      file_loader_module;
  Alpha_complex_of_molecular_model_module* alpha_complex_module;

  inline Manager(const std::string& application_name): 
    Base(application_name),
    file_loader_module(new File_loader_module()),
    alpha_complex_module(new Alpha_complex_of_molecular_model_module())
  {
    Base::add_module(file_loader_module);
    Base::add_module(alpha_complex_module);
  }

  inline ~Manager() 
  {
    if(file_loader_module != NULL)
      delete file_loader_module;
    file_loader_module = NULL;
    if(alpha_complex_module != NULL)
      delete alpha_complex_module;
    alpha_complex_module = NULL;
  }
  
  inline void run_application(void)
  {   
    Base::open_log();
    this->add_step_name("Step 1: Loading File");
    Base::start_timer();
    file_loader_module->run();
    Base::stop_timer();
    Base::reset_timer();

    this->add_step_name("Step 2: Building Alpha-complex");
    Base::start_timer();
    alpha_complex_module->run(file_loader_module->get_input_data().begin(),
			      file_loader_module->get_input_data().end(),
			      file_loader_module->get_file_loader().get_radius_of_water_probe());
    Base::stop_timer();
    Base::reset_timer();

    Base::statistics();
    Base::close_log();
  }

};

int main(int argc, char *argv[])
{
  Manager app("sbl-alpha-complex-pdb");
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
