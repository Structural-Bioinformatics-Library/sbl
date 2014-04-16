//! \addExecutableToApplications{sbl-vorlume-pdb-fastest.exe, Compute the volume of a molecular complex from a PDB file, Space_filling_model_surface_volume}

#include <SBL/Models/Default_atom_traits.hpp>

#include "Conformational_clustering_traits_for_PDB.hpp"
#include "Conformational_clustering_manager.hpp"

typedef SBL::Models::Default_atom_with_epick_traits::Default_atoms_builder ESBTL_particles_builder;

typedef T_Conformational_clustering_traits_for_PDB<SBL::Models::Default_atom_with_epick_traits, 
						   ESBTL_particles_builder>   Conformational_clustering_traits;
typedef T_Conformational_clustering_manager<Conformational_clustering_traits> Conformational_clustering_manager;

int main(int argc, char *argv[])
{
  Conformational_clustering_manager app("sbl-vorlume-pdb");
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
