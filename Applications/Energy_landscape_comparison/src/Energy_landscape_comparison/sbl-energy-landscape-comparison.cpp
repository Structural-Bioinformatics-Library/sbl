#include "Energy_landscape_comparison_traits.hpp"
#include <SBL/Modules/Module_manager_base.hpp>

// The manager
//i===============================================================================
// First, define the manager of this application, which uses a file
// loader for conformations in a file
class My_manager : public SBL::Modules::Module_manager_base
{

public:

  typedef SBL::Modules::Module_manager_base Base;

  Transition_graph_loader          transition_graph_loader;

  EMD_module                       emd_module;

  My_manager() :
    Base("sbl-energy-landscape-comparison"), 
    transition_graph_loader("Transition Graph Loader", "Load the compressed transition graph from a XML archive.", "transition-graph")
  {
    Base::add_helper("Compare two energy landscapes through their transition graphs using a Earth Mover Distance algorithm.\nThe input consists of two compressed transition graphs.");

    Base::register_loader(transition_graph_loader);

    Base::register_module(emd_module, EMD_input(&transition_graph_loader), 
			  "Earth Mover Distance analysis...", true);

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
