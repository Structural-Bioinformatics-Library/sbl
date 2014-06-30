#ifndef _SPACE_FILLING_MODEL_INTERFACE_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_MANAGER_HPP_

/**
   \file Space_filling_model_interface_manager.hpp

   \brief Generic manager for reading arguments of the program and running the calculations.
   \author Tom Dreyfus

*/

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SPACE_FILLING_MODEL_INTERFACE_TRAITS_HPP_
#include "Space_filling_model_interface_traits.hpp"
#endif

#ifndef _SBL_MODULES_MODULE_MANAGER_BASE_HPP_
#include <SBL/Modules/Module_manager_base.hpp>
#endif

//List of classes
template <class Traits> 
class T_Space_filling_model_interface_manager;


/**
   \addPackageComponent{Space_filling_model_interface, T_Space_filling_model_interface_manager
   , 
   Generic manager for Space_filling_model_interface.,  

   \tparam Traits Traits class defining
   the types used in Space_filling_model_interface (see
   T_Space_filling_model_interface_traits). 
   } 
*/
template <class Traits>
class T_Space_filling_model_interface_manager : public SBL::Modules::Module_manager_base
{

public:

  //All managers should inherit from this base.
  typedef SBL::Modules::Module_manager_base  Base;

private:

  typename Traits::File_loader               file_loader;
  typename Traits::Labels_loader             labels_loader;

  SBL::Modules::T_Alpha_complex_of_molecular_model_module<T_Alpha_complex_input<Traits>, Traits>             alpha_complex_module;
  SBL::Modules::T_Molecular_structure_classifier_module<T_Structure_classifier_input<Traits>, Traits>      structure_classifier_module;
  SBL::Modules::T_Buried_surface_area_with_labels_module<T_BSA_input<Traits>, Traits>                       bsa_module;
  SBL::Modules::T_Molecular_interface_builder_module<T_Interface_builder_input<Traits>, Traits>         interface_builder_module;

public:

  //Initializes the manager by adding the file loader and the  module
  inline T_Space_filling_model_interface_manager(const std::string& application_name, const std::string& specific_help): 
    Base(application_name)
  {
    Base::add_helper("Space_filling_model_interface is an application to model interfaces within a macro-molecular assembly,\nat atomic or coarse grain resolution. The interface particles are reported,\ntogether with a number of geometric, topological and bio-physical statistics describing the interfaces.\n" + specific_help);
    Base::register_loader(file_loader);
    Base::register_loader(labels_loader);
    Base::register_module(alpha_complex_module, T_Alpha_complex_input<Traits>(file_loader), "Building the alpha-complex", false);
    Base::register_module(structure_classifier_module, T_Structure_classifier_input<Traits>(std::make_pair(&labels_loader, &alpha_complex_module)), "Classifying the molecular structure", false);
    Base::register_module(bsa_module, T_BSA_input<Traits>(alpha_complex_module), "Computing the BSA of partners", false);
    Base::register_module(interface_builder_module, T_Interface_builder_input<Traits>(structure_classifier_module), "Constructing all the interfaces", true);
  }

};

#endif
