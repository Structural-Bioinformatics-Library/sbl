#ifndef _CONFORMATIONAL_CLUSTERING_MANAGER_HPP_
#define _CONFORMATIONAL_CLUSTERING_MANAGER_HPP_

/**
   \file Conformational_clustering_manager.hpp

   \brief Generic manager for reading arguments of the program and running the calculations.

   \author Tom Dreyfus
 */

#ifndef _CONFORMATIONAL_CLUSTERING_TRAITS_HPP_
#include "Conformational_clustering_traits.hpp"
#endif

#ifndef _SBL_MODULES_MODULE_MANAGER_BASE_HPP_
#include <SBL/Modules/Module_manager_base.hpp>
#endif

//List of classes
template <class Traits> class T_Conformational_clustering_manager;


/**
   \addPackageComponent{Conformational_clustering, T_Conformational_clustering_manager
   ,    
   Generic manager for reading arguments of the program and run the calculations,

   \tparam Traits Model of a traits class
   defining the types used in the manager (see
   T_Conformational_clustering_traits).   
 }
*/
template <class Traits>
class T_Conformational_clustering_manager : public SBL::Modules::Module_manager_base
{

  //Types

public:

  typedef T_Conformational_clustering_manager<Traits>  Self;

  //All managers should inherit from this base.
  typedef SBL::Modules::Module_manager_base            Base;

private:

  typename Traits::File_loader               file_loader;

  SBL::Modules::T_Nearest_neighbors_graph_builder_module<T_NNG_builder_input<Traits>, Traits>               nng_builder_module;
  SBL::Modules::T_Morse_theory_based_watershed_transform_module<T_Watershed_transform_input<Traits>, Traits>       watershed_transform_module;

public:

  //Initializes the manager by adding the file loader and the  module
  inline T_Conformational_clustering_manager(const std::string& application_name, const std::string& specific_help)
    : Base(application_name)
  {
    Base::add_helper("This application implements a mode seeking based clustering algorithm.\n" + specific_help);
    Base::register_loader(file_loader);
    Base::register_module(nng_builder_module, T_NNG_builder_input<Traits>(file_loader), "Building the NNG of the input samples", true);
    Base::register_module(watershed_transform_module, T_Watershed_transform_input<Traits>(nng_builder_module), "Clustering the samples from the NNG", true);
  }


};
  

#endif
