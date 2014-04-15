//! \addExecutableToApplications{sbl-vorlume-txt-fastest.exe, Compute the volume of an union of balls from a plain txt file (fastest version), Space_filling_model_surface_volume}

#include <CGAL/Simple_cartesian.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include "Vorlume_traits_for_weighted_points.hpp"
#include "Vorlume_manager.hpp"

typedef CGAL::Exact_predicates_inexact_constructions_kernel IK;
typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >   K;
typedef CGAL::Algebraic_kernel_for_spheres_2_3<K::FT>       AK;
typedef CGAL::Spherical_kernel_3<K, AK>                     SK;

typedef T_Vorlume_traits_for_weighted_points<IK, SK>        Vorlume_traits;
typedef T_Vorlume_manager<Vorlume_traits>                   Vorlume_manager;

int main(int argc, char *argv[])
{
  Vorlume_manager app("sbl-vorlume-txt-fastest");
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
