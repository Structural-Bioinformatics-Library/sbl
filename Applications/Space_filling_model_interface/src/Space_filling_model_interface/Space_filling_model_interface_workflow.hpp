#ifndef _SPACE_FILLING_MODEL_INTERFACE_WORKFLOW_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_WORKFLOW_HPP_

/**
   \file Space_filling_model_interface_workflow.hpp

   \brief Generic workflow for reading arguments of the program and running the calculations.
   \author Tom Dreyfus

*/

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

//Modules

#ifndef _SBL_MODULES_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_STRUCTURE_CLASSIFIER_MODULE_HPP_
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>
#endif

#ifndef _SBL_MODULES_BURIED_SURFACE_AREA_WITH_LABELS_MODULE_HPP_
#include <SBL/Modules/Buried_surface_area_with_labels_module.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_INTERFACE_BUILDER_MODULE_HPP_
#include <SBL/Modules/Molecular_interface_builder_module.hpp>
#endif

//List of classes
template <class Traits> 
class T_Space_filling_model_interface_workflow;


/**
   \addPackageComponent{Space_filling_model_interface, T_Space_filling_model_interface_workflow, 
   Generic workflow for Space_filling_model_interface.,  

   \tparam Traits Traits class defining the types used in the
   applications of \refPackage{Space_filling_model_interface} (see
   T_Space_filling_model_interface_traits).  

   }
*/
template <class Traits>
class T_Space_filling_model_interface_workflow
{

  //Types

public:

  //! \copydoc T_Space_filling_model_interface_traits::File_loader  
  typedef typename Traits::File_loader                                    File_loader;

  //! \copydoc T_Space_filling_model_interface_traits::Labels_loader  
  typedef typename Traits::Labels_loader                                  Labels_loader;

  //! \copydoc SBL::Modules::T_Alpha_complex_of_molecular_model_module
  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits> Alpha_complex_module;

  //! \copydoc SBL::Modules::T_Molecular_structure_classifier_module
  typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits>   Structure_classifier_module;

  //! \copydoc SBL::Modules::T_Buried_surface_area_with_labels_module
  typedef SBL::Modules::T_Buried_surface_area_with_labels_module<Traits>  BSA_module;

  //! \copydoc SBL::Modules::T_Molecular_interface_builder_module
  typedef SBL::Modules::T_Molecular_interface_builder_module<Traits>      Interfaces_builder_module;

private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex            Workflow_vertex;

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename Traits::Particles_builder                              Particles_builder;

  //Attributes

private:

  SBL::Modules::Module_based_workflow m_workflow;

  //Constructors

public:

  //! Initializes the workflow by setting the application name, the help, and building the workflow graph.
  inline T_Space_filling_model_interface_workflow(const std::string& application_name, const std::string& specific_help);

  //! Start the workflow by reading the command line options, and pushing on the stack the start vertex.
  inline void start(int argc, char *argv[]);

  //Building the workflow

private :

  static inline void set_particles_for_acomplex(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module);

  static inline void set_geometric_model_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  static inline void set_label_classifiers_for_structure_classifier(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module);

  static inline void set_classifier_for_interfaces(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Initializes the workflow by adding loaders, modules, and flows.
  void initialize(void);

};//end class T_Space_filling_model_interface_workflow

//Implementation

template <class Traits>
T_Space_filling_model_interface_workflow<Traits>::
T_Space_filling_model_interface_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper("Space_filling_model_interface is an application to model interfaces within a macro-molecular assembly,\nat atomic or coarse grain resolution. The interface particles are reported,\ntogether with a number of geometric, topological and bio-physical statistics describing the interfaces.\n" + specific_help);
  
  this->initialize();    
}

template <class Traits>
void
T_Space_filling_model_interface_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);  
  this->m_workflow.start();  
}

template <class Traits>
void
T_Space_filling_model_interface_workflow<Traits>::
set_particles_for_acomplex(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  assert(((File_loader&)loader).get_data().has_model(((File_loader&)loader)));
  
  Particles_builder()(((File_loader&)loader).get_data().get_model(((File_loader&)loader).get_model_number()),
		      std::back_inserter(((Alpha_complex_module&)module).get_particles()));
  
  ((Alpha_complex_module&)module).get_triangulation().set_added_radius(((File_loader&)loader).get_radius_of_water_probe());    
}

template <class Traits>
void
T_Space_filling_model_interface_workflow<Traits>::
set_geometric_model_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  ((Structure_classifier_module&)module_out).get_molecular_model() = &((Alpha_complex_module&)module_in).get_alpha_complex();
}

template <class Traits>
void
T_Space_filling_model_interface_workflow<Traits>::
set_label_classifiers_for_structure_classifier(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  ((Structure_classifier_module&)module).get_partner_classifier() = &((Labels_loader&)loader).get_partner_classifier();
  ((Structure_classifier_module&)module).get_mediator_classifier() = &((Labels_loader&)loader).get_mediator_classifier();
  ((Structure_classifier_module&)module).get_extra_classifier() = &((Labels_loader&)loader).get_extra_classifier();
}

template <class Traits>
void
T_Space_filling_model_interface_workflow<Traits>::
set_classifier_for_interfaces(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  ((Interfaces_builder_module&)module_out).get_structure_classifier() = &((Structure_classifier_module&)module_in).get_classifier();
}


template <class Traits>
void
T_Space_filling_model_interface_workflow<Traits>::
initialize(void)
{
  Workflow_vertex pdb_loader = this->m_workflow.template register_loader<File_loader>("PDB File Loader");
  Workflow_vertex labels_loader = this->m_workflow.template register_loader<Labels_loader>("Labels Loader");

  Workflow_vertex acomplex = this->m_workflow.template register_module<Alpha_complex_module>("Alpha Complex");
  this->m_workflow.make_loader_flow(pdb_loader, acomplex, &set_particles_for_acomplex, "particles and water probe radius");

  Workflow_vertex sclassifier = this->m_workflow.template register_module<Structure_classifier_module>("Structure Classifier");
  this->m_workflow.make_loader_flow(labels_loader, sclassifier, &set_label_classifiers_for_structure_classifier, "labels classifier");
  this->m_workflow.make_module_flow(acomplex, sclassifier, &set_geometric_model_for_structure_classifier, "molecular model");

  Workflow_vertex interfaces = this->m_workflow.template register_module<Interfaces_builder_module>("Molecular Interfaces Builder");
  this->m_workflow.make_module_flow(sclassifier, interfaces, &set_classifier_for_interfaces, "classifier");

  this->m_workflow.set_end_module(interfaces);
}

#endif
