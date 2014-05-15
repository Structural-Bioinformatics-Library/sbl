//! \addExecutableToApplications{sbl-vorshell-bp.exe, Compute the Atom Shelling Trees of atoms at a binary molecular interface, Space_filling_model_shelling_diagram_surface_encoding}

#include <SBL/Models/Default_atom_traits.hpp>

#include "Space_filling_model_shelling_diagram_surface_encoding_traits.hpp"
#include "Space_filling_model_shelling_diagram_surface_encoding_manager.hpp"

typedef SBL::Models::Default_atom_with_epick_traits::
Default_atoms_builder                                              ESBTL_particles_builder;
typedef SBL::Models::Default_atom_with_epick_traits                 Particle_traits;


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
