//! \addExecutableToApplications{vorshell-bp.exe, Compute the Atom Shelling Trees of atoms at a binary molecular interface, Space_filling_model_shelling_diagram_surface_encoding}

#include <SBL/Models/Default_atom_traits.hpp>

#include "Vorpatch_traits.hpp"
#include "Vorpatch_manager.hpp"

typedef SBL::Models::Default_atom_with_epick_traits::
Default_atoms_builder                                  ESBTL_particles_builder;
typedef SBL::Models::Default_atom_with_epick_traits                 Particle_traits;


typedef T_Vorpatch_traits<Particle_traits, 
			  ESBTL_particles_builder>     Vorpatch_traits;

typedef T_Vorpatch_manager<Vorpatch_traits>            Vorpatch_manager;

int main(int argc, char *argv[])
{
  Vorpatch_manager app("vorshell-bp");
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
