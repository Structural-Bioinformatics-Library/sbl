//! \addExecutableToApplications{sbl-watershed-transform.exe, Computes the watershed transform of an ensemble of d-dimensional points with a given weight, Morse_theory_based_watershed_transform}

#include "Morse_theory_based_watershed_transform_traits.hpp"
#include <SBL/Modules/Module_manager_base.hpp>

class My_manager : public SBL::Modules::Module_manager_base
{

public:

  typedef SBL::Modules::Module_manager_base Base;

  // The file loader used for loading integers
  Points_loader               points_loader;
  NNG_module                  build_nng;
  Watershed_transform_module  clustering_engine;

  My_manager() : Base("sbl-watershed-transform")
  {
    //add the file loader to the manager
    Base::register_loader(points_loader);

    Base::register_module(build_nng, NNG_input(points_loader), 
			  "Building the Nearest Neighbor Graph of the Points Ensemble...", true);
    Base::register_module(clustering_engine, Watershed_transform_input(build_nng), 
			  "Clustering Analysis of the NNG using Watershed Transform...", true);

  }
};//end My_manager

int main(int argc, char *argv[])
{
  My_manager manager;
  manager.parse_command_line(argc, argv);
  manager.run_application();
  return 0;
}

