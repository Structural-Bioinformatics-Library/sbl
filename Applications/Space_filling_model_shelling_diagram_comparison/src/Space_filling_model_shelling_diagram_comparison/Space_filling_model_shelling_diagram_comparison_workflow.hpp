// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
//                 Noel Malod-Dognin 
// Contact       : sbl-contact@inria.fr   
//                
//                
#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_WORKFLOW_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_WORKFLOW_HPP_

/**
   \file Space_filling_model_shelling_diagram_comparison_workflow.hpp

   \brief Generic workflow of \sbl_ref_package{Space_filling_model_shelling_diagram_comparison} for reading the command line options of the applications and running the calculations.

*/

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

//Modules

#ifndef _SBL_MODULES_SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_MODULE_HPP_
#include "Space_filling_model_shelling_diagram_comparison_module.hpp"
#endif

//List of classes
template <class Traits> 
class T_Space_filling_model_shelling_diagram_comparison_workflow;


/**
   \sbl_add_package_main_class{Space_filling_model_shelling_diagram_comparison, T_Space_filling_model_shelling_diagram_comparison_workflow,
   Generic workflow of \sbl_ref_package{Space_filling_model_shelling_diagram_comparison} for reading the command line options of the applications and running the calculations.,

    This workflow instantiates one loader and one module:

    \li T_Space_filling_model_shelling_diagram_workflow::File_loader : loads the input shelling diagrams.

    \li T_Space_filling_model_shelling_diagram_workflow::Comparison_module : compares the two input shelling diagrams.

    \tparam Traits Traits class defining the types used in the applications of \sbl_ref_package{Space_filling_model_shelling_diagram_comparison} (see T_Space_filling_model_shelling_diagram_comparison_traits).  
   } 
*/
template <class Traits>
class T_Space_filling_model_shelling_diagram_comparison_workflow
{

  // Types

public:

  //! \copydoc T_Space_filling_model_shelling_diagram_comparison_traits::File_loader
  typedef typename Traits::File_loader                                                            File_loader;

  //! \copydoc SBL::Modules::T_Space_filling_model_shelling_diagram_comparison_module
  typedef SBL::Modules::T_Space_filling_model_shelling_diagram_comparison_module<Traits>          Comparison_module;

private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                                    Workflow_vertex;

  //! \name Attributes
  //! @{

private:

  //! Instance of the workflow representing this generic application.
  SBL::Modules::Module_based_workflow m_workflow;

  //! File loader that has to be initialized separately (for options' names).
  File_loader                         m_loader;

  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  // \name Constructor
  //! @{

public:
  
  //! Initializes the workflow by setting the application name, the help, and building the workflow graph.
  inline T_Space_filling_model_shelling_diagram_comparison_workflow(const std::string& application_name, const std::string& helper);

  //! \endcond

  //! @}
  //! \name Workflow
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing on the stack the start vertex.
  inline void start(int argc, char *argv[]);

private :

  //! Set the source and target shelling forests for the comparison module.
  static inline void set_atom_shelling_forests(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module);
  
  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void initialize(void);

  //! @}

};//end struct Workflow

//Implementation

//! \cond INTERNAL_PUBLIC_METHODS

template <class Traits>
T_Space_filling_model_shelling_diagram_comparison_workflow<Traits>::
T_Space_filling_model_shelling_diagram_comparison_workflow(const std::string& application_name, const std::string& helper)
  : m_workflow(application_name),
    m_loader("ball_shelling_forest", "Atom Shelling Forest Loader", "shelling-forest")
{
  this->m_workflow.add_helper("Consider a binding patch i.e. the atoms of a complex directly in contact with a partner.\nSpace_filling_model_shelling_diagram_comparison is an application comparing two binding patches,\nusing their representation as shelling forests.\n" + helper);

  this->initialize();
}

//! \endcond

template <class Traits>
void
T_Space_filling_model_shelling_diagram_comparison_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);  
  this->m_workflow.start();  
}

template <class Traits>
void
T_Space_filling_model_shelling_diagram_comparison_workflow<Traits>::
set_atom_shelling_forests(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  File_loader& file_loader = (File_loader&)loader;
  Comparison_module& comparison_module = (Comparison_module&)module;
  
  comparison_module.get_source_atom_shelling_forest() = &file_loader.get_data(0);
  comparison_module.get_target_atom_shelling_forest() = &file_loader.get_data(1);
}
  
template <class Traits>
void
T_Space_filling_model_shelling_diagram_comparison_workflow<Traits>::
initialize(void)
{
  Workflow_vertex forests_loader = this->m_workflow.register_loader(this->m_loader, "Atom Shelling Forests Loader");

  Workflow_vertex comparator = this->m_workflow.template register_module<Comparison_module>("Shelling Forests Comparison");
  this->m_workflow.make_loader_flow(forests_loader, comparator, &set_atom_shelling_forests, "shelling forests");
  
  this->m_workflow.set_end_module(comparator);
}

#endif
