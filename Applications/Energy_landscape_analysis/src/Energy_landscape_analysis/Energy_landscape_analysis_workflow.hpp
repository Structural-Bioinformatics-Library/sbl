#include <SBL/Modules/Module_based_workflow.hpp>
#include "Transition_graph_loader.hpp"
#include <SBL/Models/Points_d_file_loader.hpp>

#include "Energy_landscape_transition_graph_topology_module.hpp"
#include "Energy_landscape_transition_graph_landmarks_paths_module.hpp"
#include <SBL/Modules/Morse_theory_based_analyzer_module.hpp>

//List of classes
template <class Traits> 
class T_Energy_landscape_analysis_workflow;

// The manager
//i===============================================================================
// First, define the manager of this application, which uses a file
// loader for conformations in a file
template <class Traits>
class T_Energy_landscape_analysis_workflow
{

public:

  typedef SBL::Models::T_Transition_graph_loader
  <boost::archive::xml_iarchive, typename Traits::Transition_graph_traits>                 Transition_graph_loader;

  typedef SBL::Modules::T_Energy_landscape_transition_graph_topology_module<Traits>        Transition_graph_topology_module;

  typedef SBL::Modules::T_Energy_landscape_transition_graph_landmarks_paths_module<Traits> Landmark_paths_module;

  typedef SBL::Modules::T_Morse_theory_based_analyzer_for_NNG_module<Traits>               MTB_analyzer_module;

private:

  typedef typename SBL::Modules::Module_based_workflow::Vertex                               Workflow_vertex;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::Module_based_workflow         m_workflow;

  Transition_graph_loader                     m_graph_loader;

  Workflow_vertex                             m_topology;
  
  Workflow_vertex                             m_landmarks;

  Workflow_vertex                             m_mtb;

  //! @}
  // \name Constructor
  //! @{

public:

  inline T_Energy_landscape_analysis_workflow(const std::string& application_name, const std::string& specific_help);

  //! @}
  //! \name Workflow
  //! @{

public:

  inline void start(int argc, char *argv[]);

private :

  inline void build(void);

  inline void initialize(void);

  //! @}
  //! \name Others
  //! @{

public:

  inline void save_new_transition_graph(void);

  //! @}

};//end class T_Energy_landscape_analysis_workflow

//Implementation

template <class Traits>
T_Energy_landscape_analysis_workflow<Traits>::
T_Energy_landscape_analysis_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name),
    m_graph_loader("Transition Graph Loader", "Load the compressed transition graph from a XML archive.", "transition-graph")
{
  this->m_workflow.add_helper("Various analysis on energy landscapes: graph topology, landmark paths, watershed transform.\nThe input consists of a compressed transition graph.\n" + specific_help);
  
  this->build();    
}

template <class Traits>
void
T_Energy_landscape_analysis_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);  
  this->m_workflow.load();  
  this->initialize();  
  this->m_workflow.start();  
  this->save_new_transition_graph();
}

template <class Traits>
void
T_Energy_landscape_analysis_workflow<Traits>::
build(void)
{
  this->m_workflow.template register_loader(this->m_graph_loader, "Transition Graph Loader");
  this->m_topology = this->m_workflow.template register_module<Transition_graph_topology_module>("Topology Analysis");
  this->m_landmarks = this->m_workflow.template register_module<Landmark_paths_module>("Landmark Paths Analysis");
  this->m_mtb = this->m_workflow.template register_module<MTB_analyzer_module>("Persistence Based Topographical Analysis");

  this->m_workflow.make_optional_module(this->m_topology, "topology", "Run topology analysis");
  this->m_workflow.make_optional_module(this->m_landmarks, "landmarks", "Run landmark paths analysis");
  this->m_workflow.make_optional_module(this->m_mtb, "Morse", "Run persistence based topographical analysis");

  this->m_workflow.set_start_module(this->m_topology);
  this->m_workflow.set_start_module(this->m_landmarks);
  this->m_workflow.set_start_module(this->m_mtb);
  this->m_workflow.set_end_module(this->m_topology);
  this->m_workflow.set_end_module(this->m_landmarks);
  this->m_workflow.set_end_module(this->m_mtb);
}

template <class Traits>
void
T_Energy_landscape_analysis_workflow<Traits>::
initialize(void)
{
  Transition_graph_topology_module& topology_module = (Transition_graph_topology_module&)this->m_workflow.get_module(this->m_topology); 
  MTB_analyzer_module& mtb_module = (MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb); 
  Landmark_paths_module& landmark_module = (Landmark_paths_module&)this->m_workflow.get_module(this->m_landmarks); 
  if(this->m_graph_loader.get_number_of_data() == 1)
    {
      topology_module.get_transition_graph() = &this->m_graph_loader.get_data();
      landmark_module.get_transition_graph() = &this->m_graph_loader.get_data();
      SBL::CSB::T_Transition_graph_converter<typename Traits::Transition_graph_traits, 
					     typename Traits::Transition_graph_traits_standard> converter;
      
      mtb_module.get_nearest_neighbors_graph() = new typename Traits::Nearest_neighbors_graph();
      converter(this->m_graph_loader.get_data(), *mtb_module.get_nearest_neighbors_graph()); 
      mtb_module.get_Morse_function() = new typename Traits::Morse_function(mtb_module.get_nearest_neighbors_graph());
    }
}

//TODO: move this in transition graph builder !
template <class Traits>
void
T_Energy_landscape_analysis_workflow<Traits>::
save_new_transition_graph(void)
{
  if(((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_nearest_neighbors_graph() == NULL)
    return;
  
  
  typename Traits::Nearest_neighbors_graph& 
    nng = *((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_nearest_neighbors_graph();
  typename Traits::Transition_graph G;

  std::map<typename Traits::Transition_graph_traits_standard::Minimum, typename Traits::Transition_graph_traits::Minimum> 
    minima_map;

  //add one minimum in the transition graph per minimum in the MSW chain complex
  for(typename MTB_analyzer_module::Morse_Smale_Witten_chain_complex::Critical_vertices_of_same_index_iterator 
	it = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->critical_vertices_begin(0);
      it != ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->critical_vertices_end(0);
      it++)
    {
      typename Traits::Transition_graph_traits_standard::Minimum
	m_nng = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->get_critical_point(*it).index();

      typename Traits::Transition_graph_traits::Minimum m = Traits::Transition_graph_traits::add_minimum(nng[m_nng], G);
      minima_map.insert(std::make_pair(m_nng, m));

      double weight = Traits::Transition_graph_traits_standard::get_weight(nng, m_nng);
      std::vector<typename Traits::Morse_function::Point> basin;
      std::copy(((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).
		get_Morse_Smale_Witten_chain_complex()->get_stable_manifold(*it).begin(),
		((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).
		get_Morse_Smale_Witten_chain_complex()->get_stable_manifold(*it).end(),
		std::back_inserter(basin));
      for(unsigned i = 0; i < basin.size(); i++)
	if(Traits::Transition_graph_traits_standard::is_minimum(basin[i].index(), nng))
	  weight += Traits::Transition_graph_traits_standard::get_weight(nng, basin[i].index());
	        
      Traits::Transition_graph_traits::set_weight(G, m, weight);
    }

  //add one transition state in the transition graph per 1-saddle in
  //the MSW chain complex, and link them to the incident minima.
  for(typename MTB_analyzer_module::Morse_Smale_Witten_chain_complex::Critical_vertices_of_same_index_iterator 
	it = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->critical_vertices_begin(1);
      it != ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->critical_vertices_end(1);
      it++)
    {
      typename Traits::Transition_graph_traits_standard::Transition_state
	ts_nng = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->get_critical_point(*it).index();
      
      //check that there are exactly two incident minima to the 1-saddle
      assert(((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->get_number_of_faces(*it) == 2);

      typename Traits::Transition_graph_traits_standard::Minimum
	m1_nng = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->
	get_critical_point(*((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).
			   get_Morse_Smale_Witten_chain_complex()->faces_begin(*it)).index();
      typename Traits::Transition_graph_traits_standard::Minimum
	m2_nng = ((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).get_Morse_Smale_Witten_chain_complex()->
	get_critical_point(*(++((MTB_analyzer_module&)this->m_workflow.get_module(this->m_mtb)).
			     get_Morse_Smale_Witten_chain_complex()->faces_begin(*it))).index();
      
      Traits::Transition_graph_traits::add_transition_state(minima_map[m1_nng], minima_map[m2_nng], nng[ts_nng], G);
    }
	
  std::ofstream out((this->m_workflow.get_output_prefix() + "_weighted_transition_graph.xml").c_str());
  boost::archive::xml_oarchive* archive = new boost::archive::xml_oarchive(out);
  *archive << boost::serialization::make_nvp("transition_graph", G);
  delete archive;
  out.close();
}
