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


#ifndef _CONFORMATIONAL_ENSEMBLE_COMPARISON_WORKFLOW_HPP_
#define _CONFORMATIONAL_ENSEMBLE_COMPARISON_WORKFLOW_HPP_

/**
\file Conformational_ensemble_comparison_workflow.hpp

   \brief  Generic workflow of \sbl_ref_package{Conformational_ensemble_comparison} for reading the command line options of the applications and running the calculations.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/


#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

//Loaders

#ifndef _SBL_MODELS_CONFORMATIONS_FILE_LOADER_HPP_
#include <SBL/Models/Conformations_file_loader.hpp>
#endif

//Modules

#ifndef _POINT_CLOUD_HAUSDORFF_DISTANCE_D_MODULE_HPP_
#include "Point_cloud_hausdorff_distance_d_module.hpp"
#endif

#ifndef _CONFORMATIONAL_ENSEMBLE_SYMMETRIC_DIFFERENCE_MODULE_HPP_
#include "Conformational_ensemble_symmetric_difference_module.hpp"
#endif

#ifndef _CONFORMATIONAL_ENSEMBLE_MINIMAL_SPANNING_FOREST_MODULE_HPP_
#include "Conformational_ensemble_minimal_spanning_forest_module.hpp"
#endif

//List of classes
template <class Traits> 
class T_Conformational_ensemble_comparison_workflow;

/**
   \sbl_add_package_main_class{Conformational_ensemble_comparison, T_Conformational_ensemble_comparison_workflow, 
    Generic workflow of \sbl_ref_package{Conformational_ensemble_comparison} for reading the command line options of the applications and running the calculations.,  

    \details This workflow instantiates one loader and two modules:

    \li T_Conformational_ensemble_comparison_workflow::Conformations_loader : loads the two input conformation ensembles from two given files.

    \li T_Conformational_ensemble_comparison_workflow::Hausdorff_distance_module (optional): compares the two input conformation ensembles w.r.t Hausdorff distance.

    \li T_Conformational_ensemble_comparison_workflow::Symmetric_difference_module (optional): compares the two input conformation ensembles w.r.t lRMSD distance.

    \li T_Conformational_ensemble_comparison_workflow::MSF_module (optional): compares the two input conformation ensembles using Boruvska's minima spanning forest algorithm.

    \tparam Traits Traits class defining the types used in the applications of \sbl_ref_package{Conformational_ensemble_comparison} (see T_Conformational_ensemble_comparison_traits).  

   }
*/
template <class Traits> 
class T_Conformational_ensemble_comparison_workflow
{
  
public:

  //! \copydoc SBL::Models::T_Conformations_file_loader   
  typedef SBL::Models::T_Conformations_file_loader<typename Traits::Conformation>        Conformations_loader;

  //! \copydoc SBL::Modules::T_Point_cloud_hausdorff_distance_d_module
  typedef SBL::Modules::T_Point_cloud_hausdorff_distance_d_module<Traits>                Hausdorff_distance_module;

  //! \copydoc SBL::Modules::T_Conformational_ensemble_symmetric_difference_module
  typedef SBL::Modules::T_Conformational_ensemble_symmetric_difference_module<Traits>    Symmetric_difference_module;

  //! \copydoc SBL::Modules::T_Conformational_ensemble_minimal_spanning_forest_module
  typedef SBL::Modules::T_Conformational_ensemble_minimal_spanning_forest_module<Traits> MSF_module;

private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                           Workflow_vertex;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::Module_based_workflow         m_workflow;

  Conformations_loader*                       m_conformations_loader;
  
  Workflow_vertex                             m_Hausdorff;
  
  Workflow_vertex                             m_symmetric_difference;
  
  Workflow_vertex                             m_msf;


  //! \cond INTERNAL_PUBLIC_METHODS
  
  //! @}
  // \name Constructor
  //! @{

public:

  //! Initializes the workflow by setting the application name, the help, and building the workflow graph.
  inline T_Conformational_ensemble_comparison_workflow(const std::string& application_name, const std::string& specific_help);
  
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

};//end class T_Conformational_ensemble_comparison_workflow

//Implementation

//! \cond INTERNAL_PUBLIC_METHODS
template <class Traits>
T_Conformational_ensemble_comparison_workflow<Traits>::
T_Conformational_ensemble_comparison_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper(application_name + " is an application to compare two sets of conformations with different algorithms.\n" + specific_help);
  
  this->build();    
}
//! \endcond

template <class Traits>
void
T_Conformational_ensemble_comparison_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);  
  this->m_workflow.load();  
  this->initialize();  
  this->m_workflow.start();  
}

template <class Traits>
void
T_Conformational_ensemble_comparison_workflow<Traits>::
initialize(void)
{
  Hausdorff_distance_module& Hausdorff_module = (Hausdorff_distance_module&)this->m_workflow.get_module(this->m_Hausdorff);
  Symmetric_difference_module& difference_module = (Symmetric_difference_module&)this->m_workflow.get_module(this->m_symmetric_difference); 
  MSF_module& msf_module = (MSF_module&)this->m_workflow.get_module(this->m_msf); 
  if(this->m_conformations_loader->get_number_of_loaded_geometric_model_ensembles() == 2)
    {
      Hausdorff_module.get_source() = &this->m_conformations_loader->get_geometric_model_ensemble(0);
      Hausdorff_module.get_target() = &this->m_conformations_loader->get_geometric_model_ensemble(1);
      difference_module.get_source() = &this->m_conformations_loader->get_geometric_model_ensemble(0);
      difference_module.get_target() = &this->m_conformations_loader->get_geometric_model_ensemble(1);
      msf_module.get_source() = &this->m_conformations_loader->get_geometric_model_ensemble(0);
      msf_module.get_target() = &this->m_conformations_loader->get_geometric_model_ensemble(1);
    }
}

template <class Traits>
void
T_Conformational_ensemble_comparison_workflow<Traits>::
build(void)
{
  this->m_conformations_loader = this->m_workflow.template register_loader<Conformations_loader>("Conformations Loader");

  this->m_Hausdorff = this->m_workflow.template register_module<Hausdorff_distance_module>("Hausdorff Distance Comparison");
  this->m_workflow.make_optional_module(this->m_Hausdorff, "Hausdorff", "Hausdorff distance between two sets of conformations");

  this->m_symmetric_difference = this->m_workflow.template register_module<Symmetric_difference_module>("Symmetric difference analysis");
  this->m_workflow.make_optional_module(this->m_symmetric_difference, "symmetric-difference", "Symmetric difference between two sets of conformations");

  this->m_msf = this->m_workflow.template register_module<MSF_module>("MSF analysis");
  this->m_workflow.make_optional_module(this->m_msf, "msf", "Boruvska's MSF for comparing two conformational ensembles");

  this->m_workflow.set_start_module(this->m_Hausdorff);
  this->m_workflow.set_start_module(this->m_symmetric_difference);
  this->m_workflow.set_start_module(this->m_msf);
  this->m_workflow.set_end_module(this->m_Hausdorff);
  this->m_workflow.set_end_module(this->m_symmetric_difference);
  this->m_workflow.set_end_module(this->m_msf);
}

#endif
