#include "Energy_landscape_analysis_traits.hpp"
#include <SBL/Modules/Module_manager_base.hpp>

// The manager
//i===============================================================================
// First, define the manager of this application, which uses a file
// loader for conformations in a file
class My_manager : public SBL::Modules::Module_manager_base
{

public:

  typedef SBL::Modules::Module_manager_base Base;

  Transition_graph_topology_module transition_graph_topology_module;

  Landmark_paths_module            landmark_paths_module;

  Watershed_transform_module       tomato_module;

  // Initialize the manager by initializing the input of the MST for NNG _module class
  My_manager() : Base("sbl-energy-landscape-analysis")
  {

    Base::register_module(transition_graph_topology_module, Transition_graph_topology_input(), 
			  "Transition Graph topology and paths analysis...", false);

    Base::register_module(landmark_paths_module, Landmark_paths_input(), 
			  "Transition Graph landmark paths analysis...", false);

    Base::register_module(tomato_module, Watershed_transform_input(), 
			  "Persistence Based Topographical Analysis...", false);

  }
};//end My_manager


// Main
//i===============================================================================
int main(int argc, char *argv[])
{
  My_manager manager;
  manager.parse_command_line(argc, argv);
  manager.run_application();
  return 0;
}
