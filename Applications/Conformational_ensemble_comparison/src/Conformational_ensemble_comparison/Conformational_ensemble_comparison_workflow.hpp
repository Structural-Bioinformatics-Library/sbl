#include <SBL/Modules/Module_based_workflow.hpp>

#include <SBL/Models/Conformations_file_loader.hpp>
#include "Point_cloud_hausdorff_distance_d_module.hpp"
#include "Conformational_ensemble_symmetric_difference_module.hpp"

//List of classes
template <class Traits> 
class T_Conformational_ensemble_comparison_workflow;

template <class Traits> 
class T_Conformational_ensemble_comparison_workflow
{
  
public:

  typedef SBL::Models::T_Conformations_file_loader<typename Traits::Conformation>    Conformations_loader;

typedef SBL::Modules::T_Point_cloud_hausdorff_distance_d_module<Traits>              Hausdorff_distance_module;

  typedef SBL::Modules::T_Conformational_ensemble_symmetric_difference_module<Traits> Symmetric_difference_module;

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


  static inline void set_conformations_for_Hausdorff(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module);

  static inline void set_conformations_for_symmetric_difference(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module);

  inline void initialize(void);

  //! @}

};//end class T_Conformational_ensemble_comparison_workflow

//Implementation

template <class Traits>
T_Conformational_ensemble_comparison_workflow<Traits>::
T_Conformational_ensemble_comparison_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper(application_name + " is an application to compare two sets of conformations with different algorithms.\n" + specific_help);
  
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
set_conformations_for_Hausdorff(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  Conformations_loader& conf_loader = (Conformations_loader&)loader;
  Hausdorff_distance_module& Hausdorff_module = (Hausdorff_distance_module&)module;
  if(conf_loader.get_number_of_data() == 2)
    {
      Hausdorff_module.get_source() = &conf_loader.get_data(0);
      Hausdorff_module.get_target() = &conf_loader.get_data(1);
    }
}

template <class Traits>
void
T_Conformational_ensemble_comparison_workflow<Traits>::
set_conformations_for_symmetric_difference(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  Conformations_loader& conf_loader = (Conformations_loader&)loader;
  Symmetric_difference_module& symmetric_difference_module = (Symmetric_difference_module&)module;

  if(conf_loader.get_number_of_data() == 2)
    {
      symmetric_difference_module.get_source() = &conf_loader.get_data(0);
      symmetric_difference_module.get_target() = &conf_loader.get_data(1);
    }
}

template <class Traits>
void
T_Conformational_ensemble_comparison_workflow<Traits>::
initialize(void)
{
  Workflow_vertex conformations_loader = this->m_workflow.template register_loader<Conformations_loader>("Conformations Loader");

  Workflow_vertex Hausdorff = this->m_workflow.template register_module<Hausdorff_distance_module>("Hausdorff Distance Comparison");
  this->m_workflow.make_loader_flow(conformations_loader, Hausdorff, &set_conformations_for_Hausdorff, "conformations");

  this->m_workflow.make_optional_module(Hausdorff, "Hausdorff", "Hausdorff distance between two sets of conformations");

  Workflow_vertex symmetric_difference = this->m_workflow.template register_module<Symmetric_difference_module>("Symmetric difference analysis");
  this->m_workflow.make_loader_flow(conformations_loader, symmetric_difference, &set_conformations_for_symmetric_difference, "conformations");

  this->m_workflow.make_optional_module(symmetric_difference, "symmetric-difference", "Symmetric difference between two sets of conformations");

  this->m_workflow.set_end_module(Hausdorff);
  this->m_workflow.set_end_module(symmetric_difference);
}
