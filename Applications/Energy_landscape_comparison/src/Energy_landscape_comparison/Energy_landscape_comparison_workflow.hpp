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
//                 Dorian Mazauric <dorian.mazauric@inria.fr>
//                 Christine Roth <christine.roth@inria.fr>
//                
//

/**
\file Energy_landscape_comparison_workflow.hpp

   \brief  Generic workflow of \sbl_ref_package{Energy_landscape_comparison} for reading the command line options of the applications and running the calculations.

   \author Frederic Cazals and Tom Dreyfus and Dorian Mazauric and Christine Roth

*/

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

//Loaders

#ifndef _SBL_IO_TRANSITION_GRAPH_LOADER_HPP_
#include <SBL/IO/Transition_graph_loader.hpp>
#endif

//Modules

#ifndef _SBL_MODULES_EARTH_MOVER_DISTANCE_MODULE_HPP_
#include <SBL/Modules/Earth_mover_distance_module.hpp>
#endif

//List of classes
template <class Traits> 
class T_Energy_landscape_comparison_workflow;


/**
   \sbl_add_package_main_class{Energy_landscape_comparison, T_Energy_landscape_comparison_workflow, 
    Generic workflow of \sbl_ref_package{Energy_landscape_comparison} for reading the command line options of the applications and running the calculations.,  

    \details This workflow instantiates one loader and one module:

    \li T_Energy_landscape_comparison_workflow::Transition_graph_loader : loads the transition graphs stored in XML archives.

    \li T_Energy_landscape_comparison_workflow::EMD_module: runs the comparison between the two input transition graphs using EMD.

    \tparam Traits Traits class defining the types used in the applications of \sbl_ref_package{Energy_landscape_comparison} (see T_Energy_landscape_comparison_traits).  

   }
*/
template <class Traits> 
class T_Energy_landscape_comparison_workflow
{

public:

  //! \copydoc SBL::Models::T_Transition_graph_loader
  typedef SBL::Models::T_Transition_graph_loader
  <boost::archive::xml_iarchive, typename Traits::Transition_graph_traits>   Transition_graph_loader;

  //! \copydoc SBL::Modules::T_Earth_mover_distance_module
  typedef SBL::Modules::T_Earth_mover_distance_module<Traits>                EMD_module;

private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex               Workflow_vertex;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::Module_based_workflow         m_workflow;

  Transition_graph_loader                     m_graph_loader;

  Workflow_vertex                             m_comparator;

  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  // \name Constructor
  //! @{

public:

  inline T_Energy_landscape_comparison_workflow(const std::string& application_name, const std::string& specific_help);

  //! \endcond

  //! @}
  //! \name Workflow
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing on the stack the start vertex.
  inline void start(int argc, char *argv[]);

private :

  //! Initializes the modules of the workflow with the loaded data
  inline void initialize(void);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void build(void);

  //! @}

};//end class T_Energy_landscape_comparison_workflow

//Implementation

//! \cond INTERNAL_PUBLIC_METHODS

template <class Traits>
T_Energy_landscape_comparison_workflow<Traits>::
T_Energy_landscape_comparison_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name),
    m_graph_loader("Transition Graph Loader", "Load the compressed transition graph from a XML archive.", "transition-graph")
{
  this->m_workflow.add_helper("Compare two energy landscapes through their transition graphs using a Earth Mover Distance algorithm.\nThe input consists of two compressed transition graphs.\n" + specific_help);
  
  this->build();    
}

//! \endcond

template <class Traits>
void
T_Energy_landscape_comparison_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);  
  this->m_workflow.load();  
  this->initialize();  
  this->m_workflow.start();  
}

template <class Traits>
void
T_Energy_landscape_comparison_workflow<Traits>::
build(void)
{
  this->m_workflow.register_loader(this->m_graph_loader, "Transition Graph Loader");
  this->m_comparator = this->m_workflow.template register_module<EMD_module>("EMD Comparison");
  this->m_workflow.set_start_module(this->m_comparator);
  this->m_workflow.set_end_module(this->m_comparator);
}

template <class Traits>
void
T_Energy_landscape_comparison_workflow<Traits>::
initialize(void)
{
  EMD_module& emd_module = (EMD_module&)this->m_workflow.get_module(this->m_comparator);
  if(this->m_graph_loader.get_number_of_data() == 2)
    {
      emd_module.get_source_graph() = &this->m_graph_loader.get_data(0);
      emd_module.get_target_graph() = &this->m_graph_loader.get_data(1);
    }
}
