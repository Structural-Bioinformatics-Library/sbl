#ifndef _SBL_MODULES_ENERGY_LANDSCAPE_TRANSITION_GRAPH_TOPOLOGY_MODULE_HPP_
#define _SBL_MODULES_ENERGY_LANDSCAPE_TRANSITION_GRAPH_TOPOLOGY_MODULE_HPP_

#include <SBL/Modules/Module_base.hpp>

#include <SBL/CADS/Dijkstra_shortest_paths_with_landmarks.hpp>

#include <boost/graph/connected_components.hpp>

#include <SBL/Models/Sample_manipulators.hpp>

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleInput, class ModuleTraits>
    class T_Energy_landscape_transition_graph_landmarks_paths_module;

    template<class ModuleInput, class ModuleTraits>
    class T_Energy_landscape_transition_graph_landmarks_paths_module: public SBL::Modules::Module_base
    {

    public:

      typedef SBL::Modules::Module_base                                                Base;

      typedef typename ModuleTraits::Transition_graph_traits                           Transition_graph_traits;

      typedef typename ModuleTraits::Distance                                          Distance;
  
    private:

      typedef typename Transition_graph_traits::Graph                                  Transition_graph;
      
      typedef typename boost::graph_traits<Transition_graph>::vertex_descriptor        Vertex;
      
      typedef typename boost::graph_traits<Transition_graph>::edge_descriptor          Edge;

      typedef typename Distance::FT                                                    FT;

      struct Is_landmark 
      {

	std::set<Vertex> m_landmarks;
	inline Is_landmark(InputIterator begin, InputIterator end)
	  : m_landmarks(begin, end)
	{
	}
	inline bool operator()(Vertex u, Transition_graph& G)const
	{
	  return (this->m_landmarks.find(u) != this->m_landmarks.end());
	}
      };

      typedef SBL::CADS::T_Dijkstra_shortest_paths_with_landmarks
      <Transition_graph, Is_landmark>                             Shortest_paths;

      //Attributes

    private:

      Is_landmark* m_is_landmark;
  
      std::string  m_paths_landmarks_fn;

      //Output: the paths
      std::vector<std::vector<Edge> >
      

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      //Construction by initializing the Base class: there is no argument given to
      //the constructor of the base class, meaning that there is no command line option associated to this module
      inline T_Energy_landscape_transition_graph_landmarks_paths_module(void);

      inline std::string get_output_prefix(void)const;

      //Reimplement the run method of the base class: the input argument has to be cast to the input type of this module.
      inline void run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out);

      //Reimplement the statistics method of the base class
      inline void statistics(std::ostream& out);

    };//end T_Energy_landscape_transition_graph_landmarks_paths_module

    //Implementation
  
    template<class ModuleInput, class ModuleTraits>
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleInput, ModuleTraits>::
    T_Energy_landscape_transition_graph_landmarks_paths_module(void)  
      : Base("Transition Graph Topology and Paths"), 

    {
      Base::get_options()->add_options()
    ("landmarks,l", boost::program_options::value<string>(&this->m_paths_landmarks), "Compute the paths in a graph for a set of landmarks provided in a file by index");
    }
    
    template<class ModuleInput, class ModuleTraits>
    std::string
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleInput, ModuleTraits>::
    get_output_prefix(void)const
    {
      return "_transition_paths_between_landmarks_";
    
    }    
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleInput, ModuleTraits>::
    run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out)
    {
      Transition_graph& G = ((ModuleInput&)input).get_graph();

      std::vector<Vertex> landmarks;
      Shortest_paths::get_landmarks(G, std::back_inserter(landmarks));
      for(unsigned i = 0; i < landmarks.size(); i++)
	{
	  Shortest_paths shortest_paths;
	  boost::vector_property_map<Vertex> pred(boost::num_vertices(G));
	  boost::vector_property_map<FT>   dist(boost::num_vertices(G));
	  shortest_paths(G, landmarks[i], pred, dist, *this->m_is_landmark);

	  for(unsigned j = i+1; j < landmarks.size(); j++)
	    {
	      this->m_paths.push_back(std::vector<Edge>());
	      Shortest_paths::get_shortest_path_to_landmark(G, landmarks[i], landmarks[j], pred, 
							    *this->m_is_landmark, std::back_inserter(this->m_paths.back()));
	    }
	}
    }
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleInput, ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(!this->m_do_betti)
	return;
      
      out << "Transition Graph topology and paths statistics..." << std::endl;

      out << "Number of connected components: " << this->m_betti_numbers_total.get<0>();
      out << "Number of cycles: " << this->m_betti_numbers_total.get<1>();
      if(this->m_betti_numbers_total.get<0>() > 1)
	out << "Number of cycles per connected component:";
      for(unsigned i = 0; i < this->m_betti_numbers_total.get<0>(); i++)
	out << " " << this->m_nb_cycles_per_ccs[i];
      out << std::endl;


      out << "Distances between samples (min / median / max): " << this->m_min_dist << " "  << this->m_med_dist << " "  << this->m_max_dist << std::endl;
    }

    
  }//end namespace Modules
  
}//end namespace SBL



#endif
