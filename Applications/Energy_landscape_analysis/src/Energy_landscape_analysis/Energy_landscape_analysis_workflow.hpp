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
