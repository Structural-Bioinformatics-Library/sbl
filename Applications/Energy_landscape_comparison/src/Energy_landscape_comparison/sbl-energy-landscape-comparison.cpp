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

  Energies_loader                  energies_loader;

  EMD_module                       emd_module;

  My_manager() :
    Base("sbl-energy-landscape-comparison"), 
    transition_graph_loader("Transition Graph Loader", "Load the Transition Graph stored in a XML archive", "transition-graph"), 
    energies_loader("Energies Loader", "Load the energies stored in a file", "energies")
  {

    Base::register_loader(transition_graph_loader);

    Base::register_loader(energies_loader);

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
