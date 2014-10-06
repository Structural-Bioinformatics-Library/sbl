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

private:

  typedef Energy_landscape_analysis_traits::Transition_graph_traits        Transition_graph_traits;

  typedef Transition_graph_traits::Graph                                   Transition_graph;

  typedef Transition_graph_traits::Minimum                                 Transition_graph_minimum;

  typedef Energy_landscape_analysis_traits::Transition_graph_traits_standard Tomato_transition_graph_traits;

  typedef Tomato_transition_graph_traits::Graph                            Tomato_transition_graph;

  typedef Tomato_transition_graph_traits::Vertex                           Tomato_transition_graph_vertex;

  private:

  Transition_graph_loader          transition_graph_loader;

  Transition_graph_topology_module transition_graph_topology_module;

  Landmark_paths_module            landmark_paths_module;

  Watershed_transform_module       tomato_module;

  std::vector<char>                m_modes;

public:

  // Initialize the manager by initializing the input of the MST for NNG _module class
  My_manager() : Base("sbl-energy-landscape-analysis"),
		 transition_graph_loader("Transition Graph Loader", "Load the compressed transition graph from a XML archive.", "transition-graph") 
  {

    Base::add_helper("Various analysis on energy landscapes: graph topology, landmark paths, watershed transform.\nThe input consists of a compressed transition graph.");

    Base::get_options()->add_options()
      ("run-mode", boost::program_options::value<std::vector<char> >(&this->m_modes),
       "Analysis to perform:\n t (topology)\n l (landmarks)\n p (persistence)");

    Base::register_loader(transition_graph_loader);

    Base::register_module(transition_graph_topology_module, Transition_graph_topology_input(&transition_graph_loader, this->m_modes), 
			  "Transition Graph topology analysis...", true);
    
    Base::register_module(landmark_paths_module, Landmark_paths_input(&transition_graph_loader, this->m_modes), 
			  "Transition Graph landmark paths analysis...", false);

    Base::register_module(tomato_module, Watershed_transform_input(&transition_graph_loader, this->m_modes), 
			  "Persistence Based Topographical Analysis...", true);

  }

  void save_new_transition_graph(void)
  {
    bool is_saving = false;
    for(unsigned i = 0; i < this->m_modes.size() && !is_saving; i++)
      if(this->m_modes[i] == 'p')
	is_saving = true;

    if(!is_saving)
      return;

    Tomato_transition_graph& iG = const_cast<Tomato_transition_graph&>(tomato_module.get_watershed_transform_for_minima().get_graph());
    Transition_graph G;
    std::vector<Tomato_transition_graph_vertex> mins;
    tomato_module.get_watershed_transform_for_minima().get_minima(std::back_inserter(mins));

    std::map<Tomato_transition_graph_vertex, Transition_graph_minimum> minima_map;
    std::vector<Tomato_transition_graph_vertex>vertices_to_minima(boost::num_vertices(iG));
    
    for (unsigned i = 0 ; i < mins.size(); i++)
      {
	Transition_graph_minimum m = Transition_graph_traits::add_minimum(iG[mins[i]],G);

	minima_map.insert(std::make_pair(mins[i],m));
      
	std::vector<Tomato_transition_graph_vertex> basin;
	tomato_module.get_watershed_transform_for_minima().get_basin_of(mins[i], std::back_inserter(basin));
	double weight = (double)basin.size() / (double)boost::num_vertices(iG);
	Transition_graph_traits::set_weight(G, m, weight);
	
	for(unsigned j = 0; j < basin.size(); j++)
	  vertices_to_minima[basin[j]] = mins[i];
      }

    std::vector<boost::tuple<Tomato_transition_graph_vertex, 
			     Tomato_transition_graph_vertex,
			     Tomato_transition_graph_vertex> > paths;
    tomato_module.get_watershed_transform_for_minima().get_paths(std::back_inserter(paths));
    
    //Warning: there are duplicated paths. Since they are sorted by
    //increasing value of saddles , we just check that the path
    //already exist.
    for (unsigned j = 0 ; j < paths.size(); j++)
      {
	bool already_added = false;
	for(Transition_graph_traits::Incident_transition_states_iterator
	      it = Transition_graph_traits::transition_states(minima_map[vertices_to_minima[paths[j].get<0>()] ], G).first;
	    it != Transition_graph_traits::transition_states(minima_map[vertices_to_minima[paths[j].get<0>()] ], G).second && !already_added; it++)
	  
	  if(Transition_graph_traits::minima(*it, G).first == minima_map[vertices_to_minima[paths[j].get<2>()]] ||
	     Transition_graph_traits::minima(*it, G).second == minima_map[vertices_to_minima[paths[j].get<2>()]])
	    already_added = true;

	if(!already_added)
	  Transition_graph_traits::add_transition_state(minima_map[vertices_to_minima[paths[j].get<0>()] ], 
							minima_map[ vertices_to_minima[paths[j].get<2>()] ],
							iG[ paths[j].get<1>() ], 
							G);
	
	std::ofstream out((Base::get_output_prefix() + "_weighted_transition_graph.xml").c_str());
	boost::archive::xml_oarchive* archive = new boost::archive::xml_oarchive(out);
	*archive << boost::serialization::make_nvp("transition_graph", G);
	delete archive;
	out.close();

      }
  }

};//end My_manager


// Main
//i===============================================================================
int main(int argc, char *argv[])
{
  My_manager manager;
  manager.parse_command_line(argc, argv);
  manager.run_application();
  manager.save_new_transition_graph();
  return 0;
}
