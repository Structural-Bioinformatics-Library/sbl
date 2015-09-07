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

  Conformations_loader*                       m_conformations_loader;
  
  Workflow_vertex                             m_Hausdorff;
  
  Workflow_vertex                             m_symmetric_difference;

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

  inline void build(void);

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
  
  this->build();    
}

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
  if(this->m_conformations_loader->get_number_of_loaded_geometric_model_ensembles() == 2)
    {
      Hausdorff_module.get_source() = &this->m_conformations_loader->get_geometric_model_ensemble(0);
      Hausdorff_module.get_target() = &this->m_conformations_loader->get_geometric_model_ensemble(1);
      difference_module.get_source() = &this->m_conformations_loader->get_geometric_model_ensemble(0);
      difference_module.get_target() = &this->m_conformations_loader->get_geometric_model_ensemble(1);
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

  this->m_workflow.set_start_module(this->m_Hausdorff);
  this->m_workflow.set_start_module(this->m_symmetric_difference);
  this->m_workflow.set_end_module(this->m_Hausdorff);
  this->m_workflow.set_end_module(this->m_symmetric_difference);
}
