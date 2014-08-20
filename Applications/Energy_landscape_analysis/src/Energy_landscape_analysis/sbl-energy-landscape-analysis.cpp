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

  Transition_graph_loader          transition_graph_loader;

  Energies_loader                  energies_loader;

  Transition_graph_topology_module transition_graph_topology_module;

  Landmark_paths_module            landmark_paths_module;

  Watershed_transform_module       tomato_module;

  std::vector<char>                m_modes;

  // Initialize the manager by initializing the input of the MST for NNG _module class
  My_manager() : Base("sbl-energy-landscape-analysis"),
		 transition_graph_loader("Transition Graph Loader", "Load the Transition Graph stored in a XML archive", "transition-graph"), 
		 energies_loader("Energies Loader", "Load the energies stored in a file", "energies")
  {

    Base::get_options()->add_options()
      ("run-mode", boost::program_options::value<std::vector<char> >(&this->m_modes),
       "Analysis to perform:\n t (topology)\n l (landmarks)\n p (persistence)");

    Base::register_loader(transition_graph_loader);

    Base::register_loader(energies_loader);

    Base::register_module(transition_graph_topology_module, Transition_graph_topology_input(&transition_graph_loader, &energies_loader, this->m_modes), 
			  "Transition Graph topology analysis...", true);
    
    Base::register_module(landmark_paths_module, Landmark_paths_input(&transition_graph_loader, this->m_modes), 
			  "Transition Graph landmark paths analysis...", false);

    Base::register_module(tomato_module, Watershed_transform_input(&transition_graph_loader, this->m_modes), 
			  "Persistence Based Topographical Analysis...", true);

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
