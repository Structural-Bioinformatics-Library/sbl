//! \addExecutableToApplications{sbl-alpha-complex.exe, Alpha-complex application test}

#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/GT/Alpha_complex_of_molecular_model.hpp>
#include "Alpha_complex_of_molecular_model_module.hpp"

typedef SBL::Models::Default_atom_with_epick_traits::
Default_atoms_builder                                              ESBTL_particles_builder;

struct Traits
{
  typedef SBL::Models::Default_atom_with_epick_traits                Particle_traits;
  typedef SBL::Models::T_PDB_file_loader
  <Particle_traits::Molecular_system>                                PDB_file_loader;
  typedef SBL::GT:T_Alpha_complex_of_molecular_model
  <Particle_traits>                                                  Alpha_complex;
};

typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits> Alpha_complex_of_molecular_model_module;

typedef T_Space_filling_model_shelling_diagram_surface_encoding_traits
<Particle_traits, ESBTL_particles_builder>                                Space_filling_model_shelling_diagram_surface_encoding_traits;

typedef T_Space_filling_model_shelling_diagram_surface_encoding_manager
<Space_filling_model_shelling_diagram_surface_encoding_traits>            Space_filling_model_shelling_diagram_surface_encoding_manager;

int main(int argc, char *argv[])
{
  std::string helper = "";
  Space_filling_model_shelling_diagram_surface_encoding_manager app("sbl-vorshell-bp", helper);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
