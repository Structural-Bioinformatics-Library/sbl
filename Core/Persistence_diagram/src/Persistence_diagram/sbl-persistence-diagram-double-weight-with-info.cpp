//! \addExecutableToApplications{sbl-persistence-diagram.exe, Computes the persistence diagram from a collection of weighted edges, and compute the evolution of the connected components, Persistence_diagram}

#include "Persistence_diagram_traits.hpp"
#include <SBL/IO/Disconnectivity_forest_drawer_eps_with_info.hpp>

//weight, index type
typedef T_Persistence_diagram_traits<double, int, 
				     SBL::IO::T_Disconnectivity_forest_embedder, 
				     SBL::IO::T_Disconnectivity_forest_drawer_eps_with_info>   Traits;

#include "Persistence_diagram_manager.hpp"

int main(int argc, char *argv[])
{
  Persistence_diagram_manager manager;
  manager.parse_command_line(argc, argv);
  manager.run_application();
  return 0;
}

