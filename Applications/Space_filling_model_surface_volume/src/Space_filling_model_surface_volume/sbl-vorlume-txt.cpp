//! \addExecutableToApplications{sbl-vorlume-txt.exe, Computes the volume of a molecular complex from a txt file listing 3D spheres, Space_filling_model_surface_volume}


#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_manager.hpp"

//Alpha complex definition
typedef CGAL::Exact_predicates_inexact_constructions_kernel   K;

typedef T_Space_filling_model_surface_volume_traits_for_spheres<K> Traits;
typedef T_Space_filling_model_surface_volume_manager<Traits>                                        Manager;

int main(int argc, char *argv[])
{
  Manager manager("sbl-vorlume-txt", "This executable takes as input a txt file listing 3D spheres.");
  manager.parse_command_line(argc, argv);
  manager.run_application();

  return 0;
}
