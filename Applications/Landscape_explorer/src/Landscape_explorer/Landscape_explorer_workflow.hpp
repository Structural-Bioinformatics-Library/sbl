#include <SBL/Modules/Module_based_workflow.hpp>

#include "Landscape_explorer_module.hpp"

template <class Traits> 
class T_Landscape_explorer_workflow
{

public:

  typedef typename Traits::Parameters_loader                       Parameters_loader;

  typedef SBL::Modules::T_Landscape_explorer_module<Traits>        Landscape_explorer_module;

private:

  typedef typename SBL::Modules::Module_based_workflow::Vertex               Workflow_vertex;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::Module_based_workflow         m_workflow;

  Workflow_vertex                             m_explorer_module;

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

  static inline void set_parameters_for_landscape(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module);

  inline void initialize(void);

public:

  inline void save_transition_graph(void);

};//end class T_Landscape_explorer_workflow

template <class Traits>
T_Landscape_explorer_workflow<Traits>::
T_Landscape_explorer_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper(specific_help);
  
  this->initialize();    
}

template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
set_parameters_for_landscape(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  Parameters_loader& params_loader = (Parameters_loader&)loader;
  Landscape_explorer_module& explorer_module = (Landscape_explorer_module&)module;
  params_loader.build(explorer_module.get_selector(), 
		      explorer_module.get_extender(),
		      explorer_module.get_acceptor(),
		      explorer_module.get_stopper());
  explorer_module.get_maximal_number_of_samples() = params_loader.get_nb_samples();
}

template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);  
  ((Landscape_explorer_module&)this->m_workflow.get_module(m_explorer_module)).set_prefix(m_workflow.get_output_prefix());
  this->m_workflow.start();  
}

template <class Traits>
void
T_Landscape_explorer_workflow<Traits>::
initialize(void)
{
  Workflow_vertex params_loader = this->m_workflow.template register_loader<Parameters_loader>("Parameters Loader");
  m_explorer_module = this->m_workflow.template register_module<Landscape_explorer_module>("Landscape Explorer");
  this->m_workflow.make_loader_flow(params_loader, m_explorer_module, &set_parameters_for_landscape, "parameters");

  this->m_workflow.set_end_module(m_explorer_module);
}

