//! \addExecutableToApplications{sbl-vorlume-pdb-fastest.exe, Compute the volume of a molecular complex from a PDB file, Space_filling_model_surface_volume}

#include <SBL/Models/Default_atom_traits.hpp>

#include "Space_filling_model_surface_volume_traits_for_PDB.hpp"
#include "Space_filling_model_surface_volume_manager.hpp"

typedef SBL::Models::Default_atom_with_epick_traits::Default_atoms_builder ESBTL_particles_builder;

typedef T_Space_filling_model_surface_volume_traits_for_PDB<SBL::Models::Default_atom_with_epick_traits, 
							    ESBTL_particles_builder>   Space_filling_model_surface_volume_traits;
typedef T_Space_filling_model_surface_volume_manager<Space_filling_model_surface_volume_traits> Space_filling_model_surface_volume_manager;

int main(int argc, char *argv[])
{
  std::string helper = "This version takes as input a PDB file.";
  Space_filling_model_surface_volume_manager app("sbl-vorlume-pdb", helper);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
