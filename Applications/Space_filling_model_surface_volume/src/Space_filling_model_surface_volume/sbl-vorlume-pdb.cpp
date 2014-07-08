//! \addExecutableToApplications{sbl-vorlume-pdb.exe, Computes the volume of a molecular complex from a PDB file, Space_filling_model_surface_volume}

#include <SBL/Models/Default_atom_traits.hpp>

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_manager.hpp"

typedef SBL::Models::Default_atom_with_epick_traits Particle_traits;
typedef Particle_traits::Default_atoms_builder      Particles_builder;

typedef T_Space_filling_model_surface_volume_traits_for_particles<Particle_traits, Particles_builder>  Traits;
typedef T_Space_filling_model_surface_volume_manager<Traits>                                           Manager;

int main(int argc, char *argv[])
{
  Manager manager("sbl-vorlume-pdb", "This executable takes as input a PDB file.");
  manager.init();
  manager.parse_command_line(argc, argv);
  manager.run_application();

  return 0;
}

