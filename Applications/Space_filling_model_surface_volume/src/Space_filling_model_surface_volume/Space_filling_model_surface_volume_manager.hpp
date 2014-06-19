#ifndef _SPACE_FILLING_MODEL_SURFACE_VOLUME_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_SURFACE_VOLUME_MANAGER_HPP_

/**
   \file Space_filling_model_surface_volume_manager.hpp

   \brief Manager for running surface area and volume computation over a family of input 3D balls / particles.

   \author Tom Dreyfus
 */

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODULES_APPLICATION_MANAGER_BASE_HPP_
#include <SBL/Modules/Application_manager_base.hpp>
#endif

#ifndef _SBL_MODULES_FILE_LOADER_MODULE_HPP_
#include <SBL/Modules/File_loader_module.hpp>
#endif

#ifndef _SBL_MODULES_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_boundary_3_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>
#endif

//List of classes
template <class SpaceFillingModelSurfaceVolumeTraits> class T_Space_filling_model_surface_volume_manager;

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
template <class SpaceFillingModelSurfaceVolumeTraits>
class T_Space_filling_model_surface_volume_manager : public SBL::Modules::Application_manager_base
{

  //Types

public:

  typedef T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits> Self;

  typedef SBL::Modules::Application_manager_base                                             Base;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::T_File_loader_module<SpaceFillingModelSurfaceVolumeTraits>*                              m_file_loader_module;

  SBL::Modules::T_Alpha_complex_of_molecular_model_module<SpaceFillingModelSurfaceVolumeTraits>*         m_alpha_complex_module;

  SBL::Modules::T_Union_of_balls_boundary_3_module<SpaceFillingModelSurfaceVolumeTraits>*                m_boundary_module;

  SBL::Modules::T_Union_of_balls_surface_volume_3_module<SpaceFillingModelSurfaceVolumeTraits>*          m_surface_volume_module;

  //! @}
  //! \name Constructors
  //! @{
    
public:
  
  //! Constructs the manager from the application name, and the specific helper to use.
  inline T_Space_filling_model_surface_volume_manager(const std::string& application_name,
						      const std::string& specific_help);

  //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex and the volume functors.
  inline ~T_Space_filling_model_surface_volume_manager(void);
  //! \endcond

  //! @}
  //! \name Obsolete
  //! @{
    
public:
    
  //! Runs all the algorithms from Step 1 to Step 4.
  inline void run_application(void); 

  //! @}

};//end class T_Space_filling_model_surface_volume_manager
  
//Implementation

template <class SpaceFillingModelSurfaceVolumeTraits>
T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::
T_Space_filling_model_surface_volume_manager(const std::string& application_name,
					     const std::string& specific_help)
  : Base(application_name),
    m_file_loader_module(new SBL::Modules::T_File_loader_module<SpaceFillingModelSurfaceVolumeTraits>()),
    m_alpha_complex_module(new SBL::Modules::T_Alpha_complex_of_molecular_model_module<SpaceFillingModelSurfaceVolumeTraits>()),
    m_boundary_module(new SBL::Modules::T_Union_of_balls_boundary_3_module<SpaceFillingModelSurfaceVolumeTraits>()),
    m_surface_volume_module(new SBL::Modules::T_Union_of_balls_surface_volume_3_module<SpaceFillingModelSurfaceVolumeTraits>())
{
  Base::add_helper(specific_help);
  Base::add_module(this->m_file_loader_module);
  Base::add_module(this->m_alpha_complex_module);
  Base::add_module(this->m_boundary_module);
  Base::add_module(this->m_surface_volume_module);
}
  
//! \cond INTERNAL_PUBLIC_METHODS
template <class SpaceFillingModelSurfaceVolumeTraits>
T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::
  ~T_Space_filling_model_surface_volume_manager(void)
{
  delete this->m_file_loader_module;
  delete this->m_alpha_complex_module;
  delete this->m_boundary_module;
  delete this->m_surface_volume_module;
}
//! \endcond


template <class SpaceFillingModelSurfaceVolumeTraits>
void T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::
run_application(void)
{
    Base::step_begin("Loading File");
    this->m_file_loader_module->run();
    Base::step_end();

    Base::step_begin("Building Alpha-complex");
    this->m_alpha_complex_module->run(this->m_file_loader_module->get_input_data());
    Base::step_end();

    Base::step_begin("Building the Boundary");
    this->m_boundary_module->run(this->m_alpha_complex_module->get_alpha_complex());
    Base::step_end();

    Base::step_begin("Computing Volumes");
    this->m_surface_volume_module->run(this->m_boundary_module->get_boundary());
    Base::step_end();

    if(Base::verbose())
      Base::log() << "Reporting the volumes and surface areas..." << std::endl;
    this->m_surface_volume_module->template report<boost::archive::xml_oarchive>(Base::get_output_prefix());
    
    if(Base::verbose())
      Base::log() << "Doing the statistics..." << std::endl;
    Base::statistics();
}


#endif
