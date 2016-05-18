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
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                 Christine Roth <christine.roth@inria.fr>
//                
//

#ifndef _LANDSCAPE_EXPLORER_WORKFLOW_HPP_
#define _LANDSCAPE_EXPLORER_WORKFLOW_HPP_


/**
\file Landscape_explorer_workflow.hpp

   \brief  Generic workflow of \sbl_ref_package{Landscape_explorer} for reading the command line options of the applications and running the calculations.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

//Modules

#ifndef _SAMPLE_SELECTOR_MODULE_HPP_
#include "Sample_selector_module.hpp"
#endif

#ifndef _SAMPLE_EXTENDER_MODULE_HPP_
#include "Sample_extender_module.hpp"
#endif

#ifndef _ACCEPTANCE_TEST_MODULE_HPP_
#include "Acceptance_test_module.hpp"
#endif

#ifndef _EXPLORATION_PARAMETERS_UPDATE_MODULE_HPP_
#include "Exploration_parameters_update_module.hpp"
#endif

#ifndef _RECORD_NEW_SAMPLE_MODULE_HPP_
#include "Record_new_sample_module.hpp"
#endif

#ifndef _STOP_CRITERION_MODULE_HPP_
#include "Stop_criterion_module.hpp"
#endif

//List of classes
template <class Traits> 
class T_Landscape_explorer_workflow;


/**
   \sbl_add_package_main_class{Landscape_explorer, T_Landscape_explorer_workflow, 
    Generic workflow of \sbl_ref_package{Landscape_explorer} for reading the command line options of the applications and running the calculations.,  

    \details This workflow instantiates one loader and six modules:

    \li T_Landscape_explorer_workflow::Exploration_parameters : initializes the parameters.

    \li T_Landscape_explorer_workflow::Sample_selector_module : selects a registered sample in the database of the algorithm.

    \li T_Landscape_explorer_workflow::Sample_extender_module : extends the selected sample to a new sample.

    \li T_Landscape_explorer_workflow::Acceptance_test_module : checks if the new sample should be accepted. 

    \li T_Landscape_explorer_workflow::Record_new_sample_module : inserts the new sample it if is accepted.

    \li T_Landscape_explorer_workflow::Exploration_parameters_update_module : updates the parameters after acceptance.

    \li T_Landscape_explorer_workflow::Stop_criterion_module : checks if the algorithm should continue or not.

    \tparam Traits Traits class defining the types used in the applications of \sbl_ref_package{Landscape_explorer} (see T_Landscape_explorer_traits).  

   }
*/
template <class Traits> 
class T_Landscape_explorer_workflow
{

public:

  //! \copydoc T_Landscape_explorer_traits::Exploration_parameters
  typedef typename Traits::Exploration_parameters                                          Exploration_parameters;

  //! \copydoc SBL::Modules::T_Sample_selector_module
  typedef SBL::Modules::T_Sample_selector_module<Traits>                                   Sample_selector_module;
  
  //! \copydoc SBL::Modules::T_Sample_extender_module
  typedef SBL::Modules::T_Sample_extender_module<Traits>                                   Sample_extender_module;
  
  //! \copydoc SBL::Modules::T_Acceptance_test_module
  typedef SBL::Modules::T_Acceptance_test_module<Traits>                                   Acceptance_test_module;

  //! Predicate for the condition module to know if the sample is inserted.
  class Is_accepting_sample;

  //! Condition module depending on the results of the acceptance test module for deciding if a sample should be inserted.
  typedef SBL::Modules::T_Module_condition<Acceptance_test_module, Is_accepting_sample>    Is_accepting_module;
  
  //! \copydoc SBL::Modules::T_Exploration_parameters_update_module
  typedef SBL::Modules::T_Exploration_parameters_update_module<Traits>                     Exploration_parameters_update_module;
  
  //! \copydoc SBL::Modules::T_Record_new_sample_module
  typedef SBL::Modules::T_Record_new_sample_module<Traits>                                 Record_new_sample_module;

  //! \copydoc SBL::Modules::T_Stop_criterion_module
  typedef SBL::Modules::T_Stop_criterion_module<Traits>                                    Stop_criterion_module;

  //! Conjunction of extension and selection for the acceptance test module.
  typedef SBL::Modules::T_Module_conjunction<Sample_selector_module,
					     Sample_extender_module>                       Selector_and_extender_module;

  //! Predicate for the condition module to know if the algorithm continues or stops.
  class Is_continuing_algorithm;

  //! Condition module depending on the results of the stop criterion module for deciding if the algorithm stops.
  typedef SBL::Modules::T_Module_condition<Stop_criterion_module, Is_continuing_algorithm> Is_stoping_module;

  //! \copydoc T_Landscape_explorer_traits::Exploration_parameters
  typedef typename Traits::Exploration_algorithm                                           Exploration_algorithm;

private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                             Workflow_vertex;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::Module_based_workflow         m_workflow;
  
  Exploration_algorithm                       m_explorer;

  Exploration_parameters*                     m_parameters;

  Workflow_vertex                             m_selector;
  
  Workflow_vertex                             m_extender;
  
  Workflow_vertex                             m_acceptance_test;
  
  Workflow_vertex                             m_record_sample;
  
  Workflow_vertex                             m_update_parameters;
  
  Workflow_vertex                             m_stop_criterion;
  
  Is_continuing_algorithm                     m_is_accepting_sample;
  
  Is_continuing_algorithm                     m_is_continuing_algorithm;
  
  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  // \name Constructor
  //! @{

public:

  inline T_Landscape_explorer_workflow(const std::string& application_name, const std::string& specific_help);

  //! \endcond
  
  //! @}
  //! \name Workflow
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing on the stack the start vertex.
  inline void start(int argc, char *argv[])
  {
    this->m_workflow.parse_command_line(argc, argv);
    this->m_workflow.load();
    this->initialize();
    this->m_workflow.start();  
  }

private :

  //! Does nothing, since selector module does not have any input.
  static inline void set_selector_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Does nothing, since extender module knows what is the selection from the algorithm data structure.
  static inline void set_extender_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);
  
  //! Sets selection and extension for the acceptance module.
  static inline void set_accept_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);
  
  //! Sets selection for the recorder module.
  static inline void set_recorder_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);
  
  //! Sets selection and extension for the update module.
  static inline void set_update_input_from_pred(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);
  
  //! Sets selection and extension for the update module.
  static inline void set_update_input_from_recorder(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);
  
  //! Does nothing, since the stop criterion relies only on the algorithm data structure.
  static inline void set_stop_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Sets the output boolean of the stop criterion to the predicate of the condition module.
  static inline void update_stop_predicate(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Sets the output boolean of the stop criterion to the predicate of the condition module.
  static inline void update_accept_predicate(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Initializes the modules of the workflow with the loaded data
  inline void initialize(void)
  {
    ((Sample_selector_module&)this->m_workflow.get_module(this->m_selector)).get_exploration_parameters() = this->m_parameters;
    ((Sample_selector_module&)this->m_workflow.get_module(this->m_selector)).get_exploration_algorithm() = &this->m_explorer;
  
    ((Sample_extender_module&)this->m_workflow.get_module(this->m_extender)).get_exploration_parameters() = this->m_parameters;
    ((Sample_extender_module&)this->m_workflow.get_module(this->m_extender)).get_exploration_algorithm() = &this->m_explorer;
  
    ((Acceptance_test_module&)this->m_workflow.get_module(this->m_acceptance_test)).get_exploration_parameters() = this->m_parameters;
    ((Acceptance_test_module&)this->m_workflow.get_module(this->m_acceptance_test)).get_exploration_algorithm() = &this->m_explorer;
    if(Exploration_parameters_update_module::get_temperature_tuning_mode() == SBL::Modules::TEMPERATURE_TUNING_AND_ENERGY_RANGE)
      ((Acceptance_test_module&)this->m_workflow.get_module(this->m_acceptance_test)).get_is_tuning_by_energy_range() = true;
  
    ((Record_new_sample_module&)this->m_workflow.get_module(this->m_record_sample)).get_exploration_parameters() = this->m_parameters;
    ((Record_new_sample_module&)this->m_workflow.get_module(this->m_record_sample)).get_exploration_algorithm() = &this->m_explorer;
  
    ((Exploration_parameters_update_module&)this->m_workflow.get_module(this->m_update_parameters)).get_exploration_parameters() = this->m_parameters;
    ((Exploration_parameters_update_module&)this->m_workflow.get_module(this->m_update_parameters)).get_exploration_algorithm() = &this->m_explorer;
    
    ((Stop_criterion_module&)this->m_workflow.get_module(this->m_stop_criterion)).get_exploration_parameters() = this->m_parameters;
    ((Stop_criterion_module&)this->m_workflow.get_module(this->m_stop_criterion)).get_exploration_algorithm() = &this->m_explorer;
    ((Stop_criterion_module&)this->m_workflow.get_module(this->m_stop_criterion)).set_report_at_end(this->m_workflow.get_report_at_end());

  }

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void build(void)
  {
    this->m_parameters = this->m_workflow.template register_loader<Exploration_parameters>("Parameters Loader");
  
    this->m_selector = this->m_workflow.template register_module<Sample_selector_module>("Selector");
    ((Sample_selector_module&)this->m_workflow.get_module(this->m_selector)).set_selector(this->m_explorer.get_selector());
    this->m_extender = this->m_workflow.template register_module<Sample_extender_module>("Extender");
    ((Sample_extender_module&)this->m_workflow.get_module(this->m_extender)).set_extender(this->m_explorer.get_extender());
    this->m_acceptance_test = this->m_workflow.template register_module<Acceptance_test_module>("Acceptance Test");
    this->m_record_sample = this->m_workflow.template register_module<Record_new_sample_module>("Record Sample");
    this->m_update_parameters = this->m_workflow.template register_module<Exploration_parameters_update_module>("Update Parameters");
    this->m_stop_criterion = this->m_workflow.template register_module<Stop_criterion_module>("Stop Criterion");

    this->m_workflow.set_start_module(this->m_selector);
  
    this->m_workflow.make_module_flow(this->m_selector, this->m_extender, &set_extender_input, "selected sample");
  
    Workflow_vertex selector_and_extender =
      this->m_workflow.template make_conjunction<Sample_selector_module, Sample_extender_module>(this->m_selector, this->m_extender);
    this->m_workflow.make_module_flow(selector_and_extender, this->m_acceptance_test, &set_accept_input, "selected and extended samples");
    
    Workflow_vertex is_accepted = this->m_workflow.template make_condition<Acceptance_test_module>(this->m_acceptance_test, this->m_is_accepting_sample, &update_accept_predicate, "Accept Sample");
    this->m_workflow.make_module_flow(is_accepted, this->m_record_sample, &set_recorder_input, "");

    this->m_workflow.make_module_flow(is_accepted, this->m_update_parameters, &set_update_input_from_pred, "");
    this->m_workflow.make_module_flow(this->m_record_sample, this->m_update_parameters, &set_update_input_from_recorder, "");
    
    this->m_workflow.make_module_flow(this->m_update_parameters, this->m_stop_criterion, &set_stop_input, "");
    
    Workflow_vertex is_continuing = this->m_workflow.template make_condition<Stop_criterion_module>(this->m_stop_criterion, this->m_is_continuing_algorithm, &update_stop_predicate, "Continue Algorithm");
    this->m_workflow.make_module_flow(is_continuing, this->m_selector, &set_selector_input, "");
  
    // workflow.set_end_module(this->m_selector);
    // workflow.set_end_module(this->m_extender); 
    // workflow.set_end_module(this->m_acceptance_test);
    this->m_workflow.set_end_module(this->m_stop_criterion);

  }

};//end class T_Landscape_explorer_workflow

//Implementation

template <class Traits>
class T_Landscape_explorer_workflow<Traits>::Is_accepting_sample
{
public:
  bool is_accepting;
  typename Traits::EL_sample_rep selected_sample;
  typename Traits::EL_sample_type* extended_sample;
  Is_accepting_sample(void) : is_accepting(true), selected_sample(), extended_sample(NULL){}
  bool operator()(void){return is_accepting;}
};

template <class Traits>
class T_Landscape_explorer_workflow<Traits>::Is_continuing_algorithm
{
public:
  bool is_continuing;
  Is_continuing_algorithm(void):is_continuing(true){}
  bool operator()(void){return is_continuing;}
};

//! \cond INTERNAL_PUBLIC_METHODS
template <class Traits>
T_Landscape_explorer_workflow<Traits>::
T_Landscape_explorer_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name),
    m_explorer(),
    m_parameters(NULL)
{
  this->m_workflow.add_helper(specific_help);
  this->build();
}
//! \endcond


template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
set_selector_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{  
  //  if(((Continue_or_start_module&)module_in).get_disjunction_1() != NULL)
  //((Sample_selector_module&)module_out).update_bounding_box(((Continue_or_start_module&)module_in).get_disjunction_1()->get_module()->get_exploration_algorithm()->get_sample(((Continue_or_start_module&)module_in).get_disjunction_1()->get_module()->get_exploration_algorithm()->get_last_sample()));
      
}

template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
set_extender_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
}
template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
set_accept_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  ((Acceptance_test_module&)module_out).get_selected_sample() = ((Selector_and_extender_module&)module_in).get_conjunction_1()->get_selected_sample();
  ((Acceptance_test_module&)module_out).get_extended_sample() = ((Selector_and_extender_module&)module_in).get_conjunction_2()->get_extended_sample();

  //reset for next iteration
  ((Selector_and_extender_module&)module_in).get_conjunction_1() = NULL;
  ((Selector_and_extender_module&)module_in).get_conjunction_2() = NULL;
}

template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
update_accept_predicate(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  ((Is_accepting_module&)module_out).get_predicate()->is_accepting = ((Acceptance_test_module&)module_in).get_is_accepted();
  ((Is_accepting_module&)module_out).get_predicate()->selected_sample = ((Acceptance_test_module&)module_in).get_selected_sample();
  ((Is_accepting_module&)module_out).get_predicate()->extended_sample = ((Acceptance_test_module&)module_in).get_extended_sample();
}

template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
set_recorder_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  ((Record_new_sample_module&)module_out).get_selected_sample() = ((Is_accepting_module&)module_in).get_predicate()->selected_sample;
  ((Record_new_sample_module&)module_out).get_extended_sample() = ((Is_accepting_module&)module_in).get_predicate()->extended_sample;
}

template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
set_update_input_from_pred(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  ((Exploration_parameters_update_module&)module_out).get_selected_sample() = ((Is_accepting_module&)module_in).get_predicate()->selected_sample;
  ((Exploration_parameters_update_module&)module_out).get_extended_sample() = ((Is_accepting_module&)module_in).get_predicate()->extended_sample;
  ((Exploration_parameters_update_module&)module_out).get_is_accepted() = false;
}

template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
set_update_input_from_recorder(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  ((Exploration_parameters_update_module&)module_out).get_selected_sample() = ((Record_new_sample_module&)module_in).get_selected_sample();
  ((Exploration_parameters_update_module&)module_out).get_extended_sample() = ((Record_new_sample_module&)module_in).get_extended_sample();
  ((Exploration_parameters_update_module&)module_out).get_is_accepted() = true;
}

template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
set_stop_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{

}

template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
update_stop_predicate(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  ((Is_stoping_module&)module_out).get_predicate()->is_continuing = !((Stop_criterion_module&)module_in).has_to_stop();
}

#endif
