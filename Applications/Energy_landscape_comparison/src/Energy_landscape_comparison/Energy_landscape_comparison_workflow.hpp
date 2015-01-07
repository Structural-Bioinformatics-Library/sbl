#include <SBL/Modules/Module_based_workflow.hpp>
#include <SBL/Modules/Earth_mover_distance_module.hpp>
#include "Transition_graph_loader.hpp"

//List of classes
template <class Traits> 
class T_Energy_landscape_comparison_workflow;

template <class Traits> 
class T_Energy_landscape_comparison_workflow
{

public:

  typedef SBL::Models::T_Transition_graph_loader
  <boost::archive::xml_iarchive, typename Traits::Transition_graph_traits>   Transition_graph_loader;

  typedef SBL::Modules::T_Earth_mover_distance_module<Traits>                EMD_module;

private:

  typedef typename SBL::Modules::Module_based_workflow::Vertex               Workflow_vertex;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::Module_based_workflow         m_workflow;

  Transition_graph_loader                     m_loader;

  //! @}
  // \name Constructor
  //! @{

public:

  inline T_Energy_landscape_comparison_workflow(const std::string& application_name, const std::string& specific_help);

  //! @}
  //! \name Workflow
  //! @{

public:

  inline void start(int argc, char *argv[]);

private :


  static inline void set_transition_graphs_for_EMD(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module);

  inline void initialize(void);

  //! @}

};//end class T_Energy_landscape_comparison_workflow

//Implementation

template <class Traits>
T_Energy_landscape_comparison_workflow<Traits>::
T_Energy_landscape_comparison_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name),
    m_loader("Transition Graph Loader", "Load the compressed transition graph from a XML archive.", "transition-graph")
{
  this->m_workflow.add_helper("Compare two energy landscapes through their transition graphs using a Earth Mover Distance algorithm.\nThe input consists of two compressed transition graphs.\n" + specific_help);
  
  this->initialize();    
}

template <class Traits>
void
T_Energy_landscape_comparison_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);  
  this->m_workflow.start();  
}

template <class Traits>
void
T_Energy_landscape_comparison_workflow<Traits>::
set_transition_graphs_for_EMD(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  Transition_graph_loader& graph_loader = (Transition_graph_loader&)loader;
  EMD_module& emd_module = (EMD_module&)module;
  if(graph_loader.get_number_of_data() == 2)
    {
      emd_module.get_source_graph() = &graph_loader.get_data(0);
      emd_module.get_target_graph() = &graph_loader.get_data(1);
    }
}

template <class Traits>
void
T_Energy_landscape_comparison_workflow<Traits>::
initialize(void)
{
  Workflow_vertex graph_loader = this->m_workflow.template register_loader(this->m_loader, "Transition Graph Loader");

  Workflow_vertex comparator = this->m_workflow.template register_module<EMD_module>("EMD Comparison");
  this->m_workflow.make_loader_flow(graph_loader, comparator, &set_transition_graphs_for_EMD, "transition graphs");

  this->m_workflow.set_end_module(comparator);
}
