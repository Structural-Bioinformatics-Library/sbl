// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                 Christine Roth <christine.roth@inria.fr>
//                
//

#ifndef _ENERGY_LANDSCAPE_ANALYSIS_WORKFLOW_HPP_
#define _ENERGY_LANDSCAPE_ANALYSIS_WORKFLOW_HPP_

/**
\file Energy_landscape_analysis_workflow.hpp

   \brief  Generic workflow of \sbl_ref_package{Energy_landscape_analysis} for reading the command line options of the applications and running the calculations.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

//Loaders

#ifndef _SBL_IO_TRANSITION_GRAPH_LOADER_HPP_
#include <SBL/IO/Transition_graph_loader.hpp>
#endif

//Modules

#ifndef _ENERGY_LANDSCAPE_TRANSITION_GRAPH_TOPOLOGY_MODULE_HPP_
#include "Energy_landscape_transition_graph_topology_module.hpp"
#endif

#ifndef _ENERGY_LANDSCAPE_TRANSITION_GRAPH_LANDMARKS_PATHS_MODULE_HPP_
#include "Energy_landscape_transition_graph_landmarks_paths_module.hpp"
#endif

#ifndef _SBL_MODULES_MORSE_THEORY_BASED_ANALYZER_MODULE_HPP_
#include <SBL/Modules/Morse_theory_based_analyzer_module.hpp>
#endif

//List of classes
template <class Traits> 
class T_Energy_landscape_analysis_workflow;

// The manager
/**
   \sbl_add_package_main_class{Energy_landscape_analysis, T_Energy_landscape_analysis_workflow, 
    Generic workflow of \sbl_ref_package{Energy_landscape_analysis} for reading the command line options of the applications and running the calculations.,  

    \details This workflow instantiates one loader and three modules:

    \li T_Energy_landscape_analysis_workflow::Transition_graph_loader : loads a transition graph stored in an XML archive.

    \li T_Energy_landscape_analysis_workflow::Transition_graph_topology_module (optional): runs analysis on the topology of the transition graph.

    \li T_Energy_landscape_analysis_workflow::Landmark_paths_module (optional): runs shortest paths analysis w.r.t given landmarks.

    \li T_Energy_landscape_analysis_workflow::MTB_analyzer_module (optional): runs Morse theory based analysis on the transition graph elevated by weights on the vertices.

    \tparam Traits Traits class defining the types used in the applications of \sbl_ref_package{Energy_landscape_analysis} (see T_Energy_landscape_analysis_traits).  

   }
*/
template <class Traits>
class T_Energy_landscape_analysis_workflow
{

public:

  //! \copydoc SBL::Models::T_Transition_graph_loader
  typedef SBL::Models::T_Transition_graph_loader
  <boost::archive::xml_iarchive, typename Traits::Transition_graph_traits>                 Transition_graph_loader;

  //! \copydoc SBL::Modules::T_Energy_landscape_transition_graph_topology_module
  typedef SBL::Modules::T_Energy_landscape_transition_graph_topology_module<Traits>        Transition_graph_topology_module;

  //! \copydoc SBL::Modules::T_Energy_landscape_transition_graph_landmarks_paths_module
  typedef SBL::Modules::T_Energy_landscape_transition_graph_landmarks_paths_module<Traits> Landmark_paths_module;

  //! \copydoc SBL::Modules::T_Morse_theory_based_analyzer_for_NNG_module
  typedef SBL::Modules::T_Morse_theory_based_analyzer_for_NNG_module<Traits>               MTB_analyzer_module;

private:
  
  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                               Workflow_vertex;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::Module_based_workflow         m_workflow;

  Transition_graph_loader                     m_graph_loader;

  Workflow_vertex                             m_topology;
  
  Workflow_vertex                             m_landmarks;

  Workflow_vertex                             m_mtb;

  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  // \name Constructor
  //! @{

public:

  inline T_Energy_landscape_analysis_workflow(const std::string& application_name, const std::string& specific_help);
  
  //! \endcond


  //! @}
  //! \name Workflow
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing on the stack the start vertex.
  inline void start(int argc, char *argv[]);

private :

  //! Initializes the modules of the workflow with the loaded data
  inline void build(void);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void initialize(void);

  //! @}

};//end class T_Energy_landscape_analysis_workflow

//Implementation

//! \cond INTERNAL_PUBLIC_METHODS

template <class Traits>
T_Energy_landscape_analysis_workflow<Traits>::
T_Energy_landscape_analysis_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name),
    m_graph_loader("Transition Graph Loader", "Load the compressed transition graph from a XML archive.", "transition-graph")
{
  this->m_workflow.add_helper("Various analysis on energy landscapes: graph topology, landmark paths, watershed transform.\nThe input consists of a compressed transition graph.\n" + specific_help);
  
  this->build();    
}

//! \endcond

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

#endif
