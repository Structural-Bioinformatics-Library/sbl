#include <SBL/Modules/Module_based_workflow.hpp>

#include <SBL/Models/Conformations_file_loader.hpp>
#include "Point_cloud_hausdorff_distance_d_module.hpp"

//todo: cannot do reference samples comparison (we need the maxima
// from morse analyzer, from conformation ensemble analysis)

//List of classes
template <class Traits> 
class T_Conformational_ensemble_comparison_workflow;

template <class Traits> 
class T_Conformational_ensemble_comparison_workflow
{
  
public:

  typedef SBL::Models::T_Conformations_file_loader<typename Traits::Conformation>    Conformations_loader;

typedef SBL::Modules::T_Point_cloud_hausdorff_distance_d_module<Traits>              Hausdorff_distance_module;

private:

  typedef typename SBL::Modules::Module_based_workflow::Vertex                       Workflow_vertex;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::Module_based_workflow         m_workflow;

  //! @}
  // \name Constructor
  //! @{

public:

  inline T_Conformational_ensemble_comparison_workflow(const std::string& application_name, const std::string& specific_help);

  //! @}
  //! \name Workflow
  //! @{

public:

  inline void start(int argc, char *argv[]);

private :


  static inline void set_conformations_for_comparison(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module);

  inline void initialize(void);

  //! @}

};//end class T_Conformational_ensemble_comparison_workflow

//Implementation

template <class Traits>
T_Conformational_ensemble_comparison_workflow<Traits>::
T_Conformational_ensemble_comparison_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper(application_name + " is an application to compare two sets of conformations using Hausdorff metric.\n" + specific_help);
  
  this->initialize();    
}

template <class Traits>
void
T_Conformational_ensemble_comparison_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);  
  this->m_workflow.start();  
}

template <class Traits>
void
T_Conformational_ensemble_comparison_workflow<Traits>::
set_conformations_for_comparison(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  Conformations_loader& conf_loader = (Conformations_loader&)loader;
  Hausdorff_distance_module& comparison_module = (Hausdorff_distance_module&)module;
  if(conf_loader.get_number_of_data() == 2)
    {
      comparison_module.get_source() = &conf_loader.get_data(0);
      comparison_module.get_target() = &conf_loader.get_data(1);
    }
}

template <class Traits>
void
T_Conformational_ensemble_comparison_workflow<Traits>::
initialize(void)
{
  Workflow_vertex conformations_loader = this->m_workflow.template register_loader<Conformations_loader>("Conformations Loader");

  Workflow_vertex comparator = this->m_workflow.template register_module<Hausdorff_distance_module>("Comparison");
  this->m_workflow.make_loader_flow(conformations_loader, comparator, &set_conformations_for_comparison, "conformations");

  this->m_workflow.set_end_module(comparator);
}
