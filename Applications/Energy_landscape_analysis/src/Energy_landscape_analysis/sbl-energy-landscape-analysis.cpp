//! \sbl_add_program_to_Applications{sbl-cenergy-landscape-analysis.exe, Analyse the transition graph of an elevated sampled energy landscape , Energy_landscape_analysis}

#include "Energy_landscape_analysis_traits.hpp"
#include "Energy_landscape_analysis_workflow.hpp"

#include <CGAL/Cartesian_d.h>

typedef CGAL::Cartesian_d<double> K;

typedef T_Energy_landscape_analysis_traits<K>        Traits;
typedef T_Energy_landscape_analysis_workflow<Traits> Workflow;


int main(int argc, char *argv[])
{
  Workflow workflow("sbl-energy-landscape-analysis", "");
  workflow.start(argc, argv);
  return 0;
}
