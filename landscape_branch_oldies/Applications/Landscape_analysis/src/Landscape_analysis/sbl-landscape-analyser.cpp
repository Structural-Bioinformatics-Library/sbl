//! \addExecutableToApplications{sbl-landscape-analyser.exe, Provide statistics on energy landscapes, Landscape_analysis}


#include "Landscape_analysis_traits.hpp"
#include "Landscape_analysis_manager.hpp"

#include <CGAL/Cartesian_d.h>

typedef CGAL::Cartesian_d<double>     K;
typedef K::Point_d                    Conformation;

typedef T_Landscape_analysis_traits<Conformation> Traits;
typedef T_Landscape_analysis_manager<Traits>      Manager;

int main(int argc, char *argv[])
{
  std::string specific_help;
  Manager app("sbl-landscape-analyser", specific_help);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
