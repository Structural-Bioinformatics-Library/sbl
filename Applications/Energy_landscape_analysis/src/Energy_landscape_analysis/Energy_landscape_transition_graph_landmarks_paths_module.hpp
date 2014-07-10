#ifndef _SBL_MODULES_ENERGY_LANDSCAPE_TRANSITION_GRAPH_LANDMARKS_PATHS_MODULE_HPP_
#define _SBL_MODULES_ENERGY_LANDSCAPE_TRANSITION_GRAPH_LANDMARKS_PATHS_MODULE_HPP_

#include <SBL/Modules/Module_base.hpp>

#include <SBL/CADS/Dijkstra_shortest_paths_with_landmarks.hpp>

#include <boost/graph/connected_components.hpp>

#include <SBL/Models/Sample_manipulators.hpp>

#include <boost/filesystem/path.hpp> 

#include <iterator>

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

      typedef std::map<Edge, FT>                                                       Edge_weight_map;

      struct Is_landmark 
      {

	std::set<Vertex> m_landmarks;

	inline Is_landmark(void)
	{
	  assert(false);
	}
	template<class InputIterator>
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
  
      std::string  m_landmarks_file_name;

      //Input Graph
      Transition_graph* m_G;


      //Output: lrmsdsd for edges and the paths
      Edge_weight_map                 m_edge_weights;

      std::vector<std::vector<Edge> > m_paths;
      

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

      inline void load_landmarks(bool verbose, std::ostream& out);

      inline void build_edge_weights(bool verbose, std::ostream& out);

    };//end T_Energy_landscape_transition_graph_landmarks_paths_module

    //Implementation
  
    template<class ModuleInput, class ModuleTraits>
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleInput, ModuleTraits>::
    T_Energy_landscape_transition_graph_landmarks_paths_module(void)  
      : Base("Transition Graph Landmarks Paths"), 
	m_G(NULL), 
	m_is_landmark(NULL)

    {
      Base::get_options()->add_options()
	("landmarks", boost::program_options::value<std::string>(&this->m_landmarks_file_name), "File listing vertices in a graph that are landmarks");
    }
    
    template<class ModuleInput, class ModuleTraits>
    std::string
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleInput, ModuleTraits>::
    get_output_prefix(void)const
    {
      boost::filesystem::path path(this->m_landmarks_file_name);
      return "_landmarks_" + path.stem().string() + "_";
    }   
    
    template<class ModuleInput, class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleInput, ModuleTraits>::
    load_landmarks(bool verbose, std::ostream& out)
    {
      if(verbose)
	out << "Loading the landmark's indices..." << std::endl;
      std::ifstream in(this->m_landmarks_file_name.c_str());
      assert(in.is_open());
      std::vector<Vertex> landmarks;
      std::copy(std::istream_iterator<Vertex>(in), std::istream_iterator<Vertex>(), std::back_inserter(landmarks));
      this->m_is_landmark = new Is_landmark(landmarks.begin(), landmarks.end());
      in.close();
     
    }  
    
    template<class ModuleInput, class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleInput, ModuleTraits>::
    build_edge_weights(bool verbose, std::ostream& out)
    {
      if(verbose)
	{
	  out << "Computing the edge weights..." << std::endl;
	  boost::progress_display show_progress_weights(boost::num_edges(*this->m_G), out);
	  for(typename boost::graph_traits<Transition_graph>::edge_iterator it = boost::edges(*this->m_G).first;
	      it != boost::edges(*this->m_G).second; it++)
	    {
	      this->m_edge_weights.insert(std::make_pair(*it,
							 Distance()(SBL::Models::get_sample((*this->m_G)[boost::source(*it, *this->m_G)]),
								    SBL::Models::get_sample((*this->m_G)[boost::target(*it, *this->m_G)]))));
	      ++show_progress_weights;
	    }
	}
      else
	{
	  for(typename boost::graph_traits<Transition_graph>::edge_iterator it = boost::edges(*this->m_G).first;
	      it != boost::edges(*this->m_G).second; it++)
	    this->m_edge_weights.insert(std::make_pair(*it,
						       Distance()(SBL::Models::get_sample((*this->m_G)[boost::source(*it, *this->m_G)]),
								  SBL::Models::get_sample((*this->m_G)[boost::target(*it, *this->m_G)]))));
	}
    }    
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleInput, ModuleTraits>::
    run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out)
    {
      this->m_paths.clear();
      if(this->m_is_landmark != NULL)
	delete this->m_is_landmark;
      this->m_edge_weights.clear();

      this->m_G = ((ModuleInput&)input).get_graph();
      if(this->m_G == NULL)
	return;
      
      this->build_edge_weights(verbose, out);

      this->load_landmarks(verbose, out);
      

      std::vector<Vertex> landmarks;
      Shortest_paths::get_landmarks(*this->m_G, *this->m_is_landmark, std::back_inserter(landmarks));


      if(verbose)
	out << "Computing the shortest paths with landmarks..." << std::endl;
      for(unsigned i = 0; i < landmarks.size(); i++)
	{
	  if(verbose)
	    out << "Computing for the " << (i+1) << "th landmark..." << std::endl;
	  Shortest_paths shortest_paths;
	  boost::vector_property_map<Vertex> pred(boost::num_vertices(*this->m_G));
	  boost::vector_property_map<FT>   dist(boost::num_vertices(*this->m_G));
	  shortest_paths(*this->m_G, landmarks[i], pred, dist, *this->m_is_landmark, this->m_edge_weights, 3*landmarks.size());
	  
	  if(verbose)
	    out << "Storing the shortest paths to the " << (i+1) + "th landmark..." << std::endl;
	  for(unsigned j = i+1; j < landmarks.size(); j++)
	    {
	      this->m_paths.push_back(std::vector<Edge>());
	      Shortest_paths::get_shortest_path_to_landmark(*this->m_G, landmarks[i], landmarks[j], pred, 
							    *this->m_is_landmark, std::back_inserter(this->m_paths.back()));
	    }
	}
    }
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleInput, ModuleTraits>::
    statistics(std::ostream& out)
    {
      
      out << "Transition Graph Landmark Paths statistics..." << std::endl;
      std::vector<double> distances;
      for(unsigned i = 0; i < this->m_paths.size(); i++)
	{
	  double dist = 0;
	  for(unsigned j = 0; j < this->m_paths[i].size(); j++)	
	      dist += this->m_edge_weights[this->m_paths[i][j] ];

	  distances.push_back(dist);
	  out << "Path from " << boost::source(this->m_paths[i].front(), (*this->m_G)) 
	      << " to " << boost::target(this->m_paths[i].back(), (*this->m_G)) << ": ";
	  out << "distance: " << dist << ", length: " << this->m_paths[i].size() << std::endl;
	}

      if(distances.empty())
	out << "No path found" << std::endl;
      else
	{
	  std::sort(distances.begin(), distances.end());
	  out << "Distances min / median / max: " << distances.front() << " " << distances[distances.size()/2] << " " << distances.back() << std::endl;
	}
      
    }

    
  }//end namespace Modules
  
}//end namespace SBL



#endif
