//! \addExecutableToApplications{sbl-vorlume-txt-amap-exact.exe, Compute the volume of an union of balls from a plain txt file (as most as posibble exact computation version), Space_filling_model_surface_volume}

#include <CGAL/Simple_cartesian.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>

#include "Vorlume_traits_for_weighted_points.hpp"
#include "Vorlume_manager.hpp"

typedef CGAL::Exact_predicates_exact_constructions_kernel   IK;
typedef CGAL::Exact_spherical_kernel_3                      SK;

typedef T_Vorlume_traits_for_weighted_points<IK, SK>        Vorlume_traits;
typedef T_Vorlume_manager<Vorlume_traits>                   Vorlume_manager;

int main(int argc, char *argv[])
{
  Vorlume_manager app("sbl-vorlume-txt-amap-exact");
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
