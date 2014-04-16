//! \addExecutableToApplications{sbl-vorlume-txt.exe, Compute the volume of an union of balls from a plain txt file, Space_filling_model_surface_volume}

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include "Space_filling_model_surface_volume_traits_for_spheres.hpp"
#include "Space_filling_model_surface_volume_manager.hpp"

typedef CGAL::Exact_predicates_inexact_constructions_kernel IK;

typedef T_Space_filling_model_surface_volume_traits_for_spheres<IK>                             Space_filling_model_surface_volume_traits;
typedef T_Space_filling_model_surface_volume_manager<Space_filling_model_surface_volume_traits> Space_filling_model_surface_volume_manager;

int main(int argc, char *argv[])
{
  Space_filling_model_surface_volume_manager app("sbl-vorlume-txt");
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
