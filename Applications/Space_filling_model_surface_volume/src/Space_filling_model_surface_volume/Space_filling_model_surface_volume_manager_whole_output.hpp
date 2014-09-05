#ifndef _SPACE_FILLING_MODEL_SURFACE_VOLUME_MANAGER_WHOLE_OUTPUT_HPP_
#define _SPACE_FILLING_MODEL_SURFACE_VOLUME_MANAGER_WHOLE_OUTPUT_HPP_

/**
   \file Space_filling_model_surface_volume_manager_whole_ouput.hpp

   \brief Manager for running surface area and volume computation over a family of input 3D balls / particles. Includes the serialization of the whole data structure

   \author Tom Dreyfus
 */

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_HPP_
#include "Space_filling_model_surface_volume_traits.hpp"
#endif

#ifndef _SBL_MODULES_MODULE_MANAGER_BASE_HPP_
#include <SBL/Modules/Module_manager_base.hpp>
#endif

//List of classes
template <class Traits> class T_Space_filling_model_surface_volume_manager;

/**
   \addPackageComponent{Space_filling_model_surface_volume, T_Space_filling_model_surface_volume_manager,
   Manager for running surface area and volume computation over a family of input 3D balls / particles.,

   \details The class is designed such that all the defined operations
   are independent from the input format (3D balls or particles)\,
   allowing to compute the surface area and the volume of the boundary
   of the union of input 3D balls loaded from a txt file\, or of a
   molecular structure defined in a PDB file.

   \tparam SpaceFillingModelSurfaceVolumeTraits Traits class defining
   the main data structures and algorithms used in the application (see T_Space_filling_model_surface_volume_traits).

   }
*/
template <class Traits>
class T_Space_filling_model_surface_volume_manager : public SBL::Modules::Module_manager_base
{

public:

  //All managers should inherit from this base.
  typedef SBL::Modules::Module_manager_base  Base;

private:

  typename Traits::File_loader               file_loader;

  SBL::Modules::T_Alpha_complex_of_molecular_model_module<T_Alpha_complex_input<Traits>, Traits>             alpha_complex_module;
  SBL::Modules::T_Union_of_balls_boundary_3_module<T_Boundary_input<Traits>, Traits>                  boundary_module;
  SBL::Modules::T_Union_of_balls_surface_volume_3_module<T_Surface_volume_input<Traits>, Traits, boost::archive::xml_oarchive>            surface_volume_module;


public:

  //Initializes the manager by adding the file loader and the  module
  inline T_Space_filling_model_surface_volume_manager(const std::string& application_name, const std::string& specific_help): 
    Base(application_name)
  {
    Base::add_helper("Space_filling_model_surface_volume is an application to compute the surface area and volumes of molecules,\nat atomic or coarse grain resolution. The algorithms used certify that the true results are within the reported intervals.\n" + specific_help);
    Base::register_loader(file_loader);
    Base::register_module(alpha_complex_module, T_Alpha_complex_input<Traits>(file_loader), "Building the alpha-complex", false);
    Base::register_module(boundary_module, T_Boundary_input<Traits>(alpha_complex_module), "Building the boundary of the union of balls", false);
    Base::register_module(surface_volume_module, T_Surface_volume_input<Traits>(boundary_module), "Computing surface areas and volumes of the union of balls", true);
  }

};

#endif
