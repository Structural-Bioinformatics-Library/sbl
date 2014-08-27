#ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_WORKFLOW_HPP_
#define _SPACE_FILLING_MODEL_COARSE_GRAINING_WORKFLOW_HPP_

/**
   \file Space_filling_model_coarse_graining_workflow.hpp

   \brief Workflow for running surface area and volume computation over a family of input 3D balls / particles.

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

#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_boundary_3_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>
#endif

#ifndef _SPACE_FILLING_MODEL_INNER_APPROXIMATION_MODULE_HPP_
#include "Space_filling_model_inner_approximation_module.hpp"
#endif

//List of classes
template <class Traits, class OutputArchive> 
class T_Space_filling_model_coarse_graining_workflow;

/**
   \addPackageComponent{Space_filling_model_coarse_graining, T_Space_filling_model_coarse_graining_workflow,
   Workflow for running surface area and volume computation over a family of input 3D balls / particles.,

   \details The class is designed such that all the defined operations
   are independent from the input format (3D balls or particles)\,
   allowing to compute the surface area and the volume of the boundary
   of the union of input 3D balls loaded from a txt file\, or of a
   molecular structure defined in a PDB file.

   \tparam SpaceFillingModelSurfaceVolumeTraits Traits class defining
   the main data structures and algorithms used in the application (see T_Space_filling_model_coarse_graining_traits).

   }
*/
template <class Traits, class OutputArchive>
class T_Space_filling_model_coarse_graining_workflow : public SBL::Modules::Module_based_workflow
{

public:

  typedef SBL::Modules::Module_based_workflow  Base;

  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>                 Alpha_complex_module;

  typedef SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>                        Boundary_module;

  typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits, OutputArchive>   Surface_volume_module;

  typedef SBL::Modules::T_Space_filling_model_inner_approximation_module
  <Traits, Surface_volume_module::Union_of_balls_boundary_3>                              Inner_approximation_module;

public:

  inline T_Space_filling_model_coarse_graining_workflow(const std::string& application_name, const std::string& specific_help): 
    Base(application_name)
  {
    Base::add_helper("Space_filling_model_coarse_graining is an application to....\n" + specific_help);
  }


  //Joiners

public:

  static void set_particles_for_acomplex(SBL::Modules::Loader_base& loader, 
					SBL::Modules::Module_base& module)
  {
    typename Traits::Alpha_complex_input_builder()
      ((typename Traits::File_loader&)loader, 
       (Alpha_complex_module&)module);
  }

  static void set_acomplex_for_boundary(SBL::Modules::Module_base& module_in, 
					SBL::Modules::Module_base& module_out)
  {
    ((Boundary_module&)module_out).get_alpha_complex() = &((Alpha_complex_module&)module_in).get_alpha_complex();
  }

  static void set_boundary_for_volume(SBL::Modules::Module_base& module_in, 
				     SBL::Modules::Module_base& module_out)
  {
    ((Surface_volume_module&)module_out).get_boundary() = &((Boundary_module&)module_in).get_boundary();
  }

  static void set_volume_for_inner_approximation(SBL::Modules::Module_base& module_in, 
						 SBL::Modules::Module_base& module_out)
  {
    ((Inner_approximation_module&)module_out).get_volume() = &((Surface_volume_module&)module_in).get_surface_volume();
  }

  //Init workflow

public:

  void init(void)
  {
    Base::Vertex mol_loader = Base::register_loader<typename Traits::File_loader>("Molecule File Loader");

    Base::Vertex acomplex = Base::register_module<Alpha_complex_module>("Alpha Complex");
    Base::make_loader_flow(mol_loader, acomplex, &set_particles_for_acomplex, "particles / spheres");

    Base::Vertex boundary = Base::register_module<Boundary_module>("Boundary");
    Base::make_module_flow(acomplex, boundary, &set_acomplex_for_boundary, "alpha-complex");

    Base::Vertex volume = Base::register_module<Surface_volume_module>("Surface / Volume");
    Base::make_module_flow(boundary, volume, &set_boundary_for_volume, "boundary");

    Base::Vertex inner = Base::register_module<Inner_approximation_module>("Inner Approximation");
    Base::make_module_flow(volume, inner, &set_volume_for_inner_approximation, "volume");

    Base::set_end_module(inner);
  }

};

#endif
