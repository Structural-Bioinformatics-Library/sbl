//! \addExecutableToApplications{sbl-vorlume-txt.exe, Compute the volume of an union of balls from a plain txt file, Space_filling_model_surface_volume}

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include "Conformational_clustering_traits_for_weighted_points.hpp"
#include "Conformational_clustering_manager.hpp"

typedef CGAL::Exact_predicates_inexact_constructions_kernel IK;

typedef T_Conformational_clustering_traits_for_weighted_points<IK>            Conformational_clustering_traits;
typedef T_Conformational_clustering_manager<Conformational_clustering_traits> Conformational_clustering_manager;

int main(int argc, char *argv[])
{
  Conformational_clustering_manager app("sbl-vorlume-txt");
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
