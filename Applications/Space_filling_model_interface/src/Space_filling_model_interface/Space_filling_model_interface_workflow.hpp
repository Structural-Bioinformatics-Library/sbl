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
   T_Space_filling_model_interface_traits).  }
*/
template <class Traits>
class T_Space_filling_model_interface_workflow : public SBL::Modules::Module_based_workflow
{

public:

  //All workflows should inherit from this base.
  typedef SBL::Modules::Module_based_workflow  Base;

  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits> Alpha_complex_module;

  typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits>   Structure_classifier_module;

  typedef SBL::Modules::T_Buried_surface_area_with_labels_module<Traits>  BSA_module;

  typedef SBL::Modules::T_Molecular_interface_builder_module<Traits>      Interfaces_builder_module;

public:

  //Initializes the workflow by adding the file loader and the  module
  inline T_Space_filling_model_interface_workflow(const std::string& application_name, const std::string& specific_help): 
    Base(application_name)
  {
    Base::add_helper("Space_filling_model_interface is an application to model interfaces within a macro-molecular assembly,\nat atomic or coarse grain resolution. The interface particles are reported,\ntogether with a number of geometric, topological and bio-physical statistics describing the interfaces.\n" + specific_help);
  }

  //Joiners

public:

  static void set_particles_for_acomplex(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
  {
    assert(((typename Traits::File_loader&)loader).get_data().has_model(((typename Traits::File_loader&)loader)));

    typename Traits::Particles_builder()(((typename Traits::File_loader&)loader).get_data().
					 get_model(((typename Traits::File_loader&)loader).get_model_number()),
					 std::back_inserter(((Alpha_complex_module&)module).get_particles()));

    ((Alpha_complex_module&)module).get_triangulation().set_added_radius(((typename Traits::File_loader&)loader).get_radius_of_water_probe());    
  }

  static void set_geometric_model_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    ((Structure_classifier_module&)module_out).get_molecular_model() = &((Alpha_complex_module&)module_in).get_alpha_complex();
  }

  static void set_label_classifiers_for_structure_classifier(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
  {
    ((Structure_classifier_module&)module).get_partner_classifier() = &((typename Traits::Labels_loader&)loader).get_partner_classifier();
    ((Structure_classifier_module&)module).get_mediator_classifier() = &((typename Traits::Labels_loader&)loader).get_mediator_classifier();
    ((Structure_classifier_module&)module).get_extra_classifier() = &((typename Traits::Labels_loader&)loader).get_extra_classifier();
  }

  static void set_classifier_for_interfaces(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    ((Interfaces_builder_module&)module_out).get_structure_classifier() = &((Structure_classifier_module&)module_in).get_classifier();
  }

  //Init workflow

public:

  void init(void)
  {
    typename Base::Vertex pdb_loader = Base::register_loader<typename Traits::File_loader>("PDB File Loader");
    typename Base::Vertex labels_loader = Base::register_loader<typename Traits::Labels_loader>("Labels Loader");

    typename Base::Vertex acomplex = Base::register_module<Alpha_complex_module>("Alpha Complex");
    Base::make_loader_flow(pdb_loader, acomplex, &set_particles_for_acomplex, "particles and water probe radius");

    typename Base::Vertex sclassifier = Base::register_module<Structure_classifier_module>("Structure Classifier");
    Base::make_loader_flow(labels_loader, sclassifier, &set_label_classifiers_for_structure_classifier, "labels classifier");
    Base::make_module_flow(acomplex, sclassifier, &set_geometric_model_for_structure_classifier, "molecular model");

    Base::Vertex interfaces = Base::register_module<Interfaces_builder_module>("Molecular Interfaces Builder");
    Base::make_module_flow(sclassifier, interfaces, &set_classifier_for_interfaces, "classifier");

    Base::set_end_module(interfaces);
  }

};

#endif
