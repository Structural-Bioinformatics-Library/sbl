#include <SBL/Modules/Module_based_workflow.hpp>

#include "Sample_selector_module.hpp"
#include "Sample_extender_module.hpp"
#include "Acceptance_test_module.hpp"
#include "Stop_criterion_module.hpp"

template <class Traits> 
class T_Landscape_explorer_workflow
{

public:

  typedef T_Landscape_explorer_workflow<Traits>                                         Self;
  
  typedef typename Traits::Landscape_explorer_parameters                                Landscape_explorer_parameters;

  typedef SBL::Modules::T_Sample_selector_module<Traits>                                Sample_selector_module;
  
  typedef SBL::Modules::T_Sample_extender_module<Traits>                                Sample_extender_module;
  
  typedef SBL::Modules::T_Acceptance_test_module<Traits>                                Acceptance_test_module;

  typedef SBL::Modules::T_Stop_criterion_module<Traits>                                 Stop_criterion_module;
  
  typedef SBL::Modules::T_Module_conjunction<Sample_selector_module,
					     Sample_extender_module>                    Selector_and_extender_module;

  class Is_continuing_algorithm;

  typedef SBL::Modules::T_Module_condition<Stop_criterion_module, Is_continuing_algorithm> Is_stoping_module;
  
  typedef typename Traits::Sampled_landscape_data_structure                             Sampled_landscape_data_structure;

private:

  typedef typename SBL::Modules::Module_based_workflow::Vertex                          Workflow_vertex;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::Module_based_workflow         m_workflow;
  
  Sampled_landscape_data_structure            m_landscape;

  Landscape_explorer_parameters*              m_parameters;

  Workflow_vertex                             m_selector;
  
  Workflow_vertex                             m_extender;
  
  Workflow_vertex                             m_acceptance_test;
  
  Workflow_vertex                             m_stop_criterion;
  
  Is_continuing_algorithm                     m_is_continuing_algorithm;
  
  //! @}
  // \name Constructor
  //! @{

public:

  inline T_Landscape_explorer_workflow(const std::string& application_name, const std::string& specific_help);

  //! @}
  //! \name Workflow
  //! @{

public:

  inline void start(int argc, char *argv[]);

private :

  static inline void set_selector_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  static inline void set_extender_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);
  
  static inline void set_accept_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);
  
  static inline void set_stop_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  static inline void update_predicate(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  inline void initialize(void);

  inline void build(void);

};//end class T_Landscape_explorer_workflow

//Implementation

template <class Traits>
class T_Landscape_explorer_workflow<Traits>::Is_continuing_algorithm
{
public:
  bool is_continuing;
  Is_continuing_algorithm(void):is_continuing(true){}
  bool operator()(void){return is_continuing;}
};

template <class Traits>
T_Landscape_explorer_workflow<Traits>::
T_Landscape_explorer_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name),
    m_landscape(),
    m_parameters(NULL)
{
  this->m_workflow.add_helper(specific_help);
  this->build();
}

template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
set_selector_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{  
  //  if(((Continue_or_start_module&)module_in).get_disjunction_1() != NULL)
  //((Sample_selector_module&)module_out).update_bounding_box(((Continue_or_start_module&)module_in).get_disjunction_1()->get_module()->get_sampled_landscape()->get_sample(((Continue_or_start_module&)module_in).get_disjunction_1()->get_module()->get_sampled_landscape()->get_last_sample()));
      
}

template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
set_extender_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  ((Sample_extender_module&)module_out).get_selected_sample() = ((Sample_selector_module&)module_in).get_selected_sample();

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
set_stop_input(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{

}

template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
update_predicate(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  ((Is_stoping_module&)module_out).get_predicate()->is_continuing = !((Stop_criterion_module&)module_in).has_to_stop();
}

template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);
  this->m_workflow.load();
  this->initialize();
  this->m_workflow.start();  
}

template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
build(void)
{
  this->m_parameters = this->m_workflow.template register_loader<Landscape_explorer_parameters>("Parameters Loader");
  
  this->m_selector = this->m_workflow.template register_module<Sample_selector_module>("Selector");
  ((Sample_selector_module&)this->m_workflow.get_module(this->m_selector)).set_selector(this->m_landscape.get_selector());
  this->m_extender = this->m_workflow.template register_module<Sample_extender_module>("Extender");
  this->m_acceptance_test = this->m_workflow.template register_module<Acceptance_test_module>("Acceptance Test");
  this->m_stop_criterion = this->m_workflow.template register_module<Stop_criterion_module>("Stop Criterion");

  this->m_workflow.set_start_module(this->m_selector);
  
  this->m_workflow.make_module_flow(this->m_selector, this->m_extender, &set_extender_input, "selected sample");
  
  Workflow_vertex selector_and_extender =
    this->m_workflow.template make_conjunction<Sample_selector_module, Sample_extender_module>(this->m_selector, this->m_extender);
  this->m_workflow.make_module_flow(selector_and_extender, this->m_acceptance_test, &set_accept_input, "selected and extended samples");
  
  this->m_workflow.make_module_flow(this->m_acceptance_test, this->m_stop_criterion, &set_stop_input, "");
  
  Workflow_vertex is_continuing = this->m_workflow.template make_condition<Stop_criterion_module>(this->m_stop_criterion, this->m_is_continuing_algorithm, &update_predicate, "Continue Algorithm");
 this->m_workflow.make_module_flow(is_continuing, this->m_selector, &set_selector_input, "");
  
  // workflow.set_end_module(this->m_selector);
  // workflow.set_end_module(this->m_extender); 
  // workflow.set_end_module(this->m_acceptance_test);
  this->m_workflow.set_end_module(this->m_stop_criterion);
}

template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
initialize(void)
{  
  ((Sample_selector_module&)this->m_workflow.get_module(this->m_selector)).get_landscape_explorer_parameters() = this->m_parameters;
  ((Sample_selector_module&)this->m_workflow.get_module(this->m_selector)).get_sampled_landscape() = &this->m_landscape;
  
  ((Sample_extender_module&)this->m_workflow.get_module(this->m_extender)).get_landscape_explorer_parameters() = this->m_parameters;
  ((Sample_extender_module&)this->m_workflow.get_module(this->m_extender)).get_sampled_landscape() = &this->m_landscape;
  
  ((Acceptance_test_module&)this->m_workflow.get_module(this->m_acceptance_test)).get_landscape_explorer_parameters() = this->m_parameters;
  ((Acceptance_test_module&)this->m_workflow.get_module(this->m_acceptance_test)).get_sampled_landscape() = &this->m_landscape;
  
  ((Stop_criterion_module&)this->m_workflow.get_module(this->m_stop_criterion)).get_landscape_explorer_parameters() = this->m_parameters;
  ((Stop_criterion_module&)this->m_workflow.get_module(this->m_stop_criterion)).get_sampled_landscape() = &this->m_landscape;
  ((Stop_criterion_module&)this->m_workflow.get_module(this->m_stop_criterion)).set_report_at_end(this->m_workflow.get_report_at_end());
}

