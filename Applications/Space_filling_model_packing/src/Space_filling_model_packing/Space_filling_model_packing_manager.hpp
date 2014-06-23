#ifndef _SPACE_FILLING_MODEL_PACKING_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_PACKING_MANAGER_HPP_

/**
   \file Space_filling_model_packing_manager.hpp

   \brief Generic manager for reading arguments of the program and running the calculations.
   \author Tom Dreyfus

 */

#define VERSION "0.1047-3.6-Ic-107"


#ifndef _SPACE_FILLING_MODEL_PACKING_TRAITS_HPP_
#include "Space_filling_model_packing_traits.hpp"
#endif

#ifndef _SBL_MODULES_MODULE_MANAGER_BASE_HPP_
#include <SBL/Modules/Module_manager_base.hpp>
#endif

//List of classes
template <class Traits> 
class T_Space_filling_model_packing_manager;


/**
   \addPackageComponent{Space_filling_model_packing, T_Space_filling_model_packing_manager
   , 
   Generic manager for Space_filling_model_packing.,  

   \tparam SpaceFillingModelPackingTraits Traits class defining
   the types used in Space_filling_model_packing (see
   T_Space_filling_model_packing_traits). 
   } 
*/
template <class Traits>
class T_Space_filling_model_packing_manager : public SBL::Modules::Module_manager_base
{
public:

  //All managers should inherit from this base.
  typedef typename SBL::Modules::Module_manager_base Base;

private:

  typename Traits::File_loader                       file_loader;
  typename Traits::Labels_loader                     labels_loader;

  T_Alpha_complex_module<Traits>                     alpha_complex_module;
  T_Volume_module<Traits>                            volume_module;
  T_Structure_classifier_module<Traits>              structure_classifier_module;
  //warning here: alpha value is not set with this method... I have to think another stuff to do that properly
  T_Partner_alpha_complexes_module<Traits>           partner_alpha_complexes_module;
  T_Partner_boundaries_module<Traits>                partner_boundaries_module;
  T_Partner_shellers_module<Traits>                  partner_shellers_module;

public:

  //Initializes the manager by adding the file loader and the  module
  inline T_Space_filling_model_packing_manager(const std::string& application_name, const std::string& helper): 
    Base(application_name)
  {
    Base::add_helper(helper);
    Base::register_loader(file_loader);
    Base::register_loader(labels_loader);
    Base::register_module(alpha_complex_module, file_loader, "Building the alpha-complex");
    Base::register_module(volume_module, alpha_complex_module, "Computing volume of the molecular structure");
    Base::register_module(structure_classifier_module, std::make_pair(&labels_loader, &alpha_complex_module), "Classifying the molecular structure");
    Base::register_module(partner_alpha_complexes_module, typename T_Partner_alpha_complex_module<Traits>::Module_input(std::make_pair(&file_loader, &structure_classifier_module)), "Building the partners' alpha-complexes");
    Base::register_module(partner_boundaries_module, typename T_Partner_boundary_module<Traits>::Module_input(partner_alpha_complexes_module), "Building the partners' boundaries");
    Base::register_module(partner_shellers_module, typename T_Partner_sheller_module<Traits>::Module_input(std::make_pair(&structure_classifier_module, &partner_boundaries_module)), "Shelling boundary patches at interfaces");
  }

  inline void report_packing(void);

};//end struct Manager

//Implementation

template <class Traits>
void
T_Space_filling_model_packing_manager<Traits>::
report_packing(void)
{
  std::string file_name = Base::get_output_prefix() + "_packing.xml";
  std::ofstream out(file_name.c_str());
  SBL::IO::T_Hierarchical_serialization_xml_oarchive<typename Traits::Particle_traits::Particle_base>* xml = 
    new SBL::IO::T_Hierarchical_serialization_xml_oarchive<typename Traits::Particle_traits::Particle_base>(out);
  
  for(unsigned i = 0; i < this->partner_shellers_module.get_number_of_modules(); i++)
    {
      T_Packing_oserialization<Traits> packing(this->partner_shellers_module.get_ith_module(i), this->volume_module);
      std::string name = this->partner_shellers_module.get_ith_name(i) + "_packing";
      *xml << boost::serialization::make_nvp(name.c_str(), packing);
    }
  
  delete xml;
  out.close();
}


#endif
