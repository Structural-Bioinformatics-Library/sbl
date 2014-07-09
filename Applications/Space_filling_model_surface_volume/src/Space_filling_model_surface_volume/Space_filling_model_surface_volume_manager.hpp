#ifndef _SPACE_FILLING_MODEL_SURFACE_VOLUME_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_SURFACE_VOLUME_MANAGER_HPP_

/**
   \file Space_filling_model_surface_volume_manager.hpp

   \brief Manager for running surface area and volume computation over a family of input 3D balls / particles.

   \author Tom Dreyfus
 */

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODULES_MODULE_AUTOMATON_HPP_
#include <SBL/Modules/Module_automaton.hpp>
#endif

//List of classes
template <class Traits> 
class T_Space_filling_model_surface_volume_manager;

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
class T_Space_filling_model_surface_volume_manager : public SBL::Modules::Module_automaton
{

public:

  //All managers should inherit from this base.
  typedef SBL::Modules::Module_automaton  Base;

  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>  Alpha_complex_module;

  typedef SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>         Boundary_module;

  typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits>   Surface_volume_module;

public:

  //Initializes the manager by adding the file loader and the  module
  inline T_Space_filling_model_surface_volume_manager(const std::string& application_name, const std::string& specific_help): 
    Base(application_name)
  {
    Base::add_helper("Space_filling_model_surface_volume is an application to compute the surface area and volumes of molecules,\nat atomic or coarse grain resolution. The algorithms used certify that the true results are within the reported intervals.\n" + specific_help);
  }


  //Joiners

public:

  static void set_particles_of_acomplex(SBL::Modules::Loader_base& loader, 
					SBL::Modules::Module_base& module)
  {
    typename Traits::Alpha_complex_input_builder()
      ((typename Traits::File_loader&)loader, 
       (Alpha_complex_module&)module);
  }

  static void set_acomplex_of_boundary(SBL::Modules::Module_base& module_in, 
					SBL::Modules::Module_base& module_out)
  {
    ((Boundary_module&)module_out).get_alpha_complex() = &((Alpha_complex_module&)module_in).get_alpha_complex();
  }

  static void set_boundary_of_volume(SBL::Modules::Module_base& module_in, 
				     SBL::Modules::Module_base& module_out)
  {
    ((Surface_volume_module&)module_out).get_boundary() = &((Boundary_module&)module_in).get_boundary();
  }

  //Init automaton

public:

  void init(void)
  {
    Base::Vertex mol_loader = Base::register_loader<typename Traits::File_loader>();
    Base::set_step_name(mol_loader, "Molecule File Loader");

    Base::Vertex acomplex = Base::register_module<Alpha_complex_module>();
    Base::set_step_name(acomplex, "Alpha Complex");
    Base::Edge e = Base::join_loader_to_module(mol_loader, acomplex, &set_particles_of_acomplex);
    Base::set_edge_name(e, "particles / spheres");

    Base::Vertex boundary = Base::register_module<Boundary_module>();
    Base::set_step_name(boundary, "Boundary");
    e = Base::join_modules(acomplex, boundary, &set_acomplex_of_boundary);
    Base::set_edge_name(e, "alpha-complex");

    Base::Vertex volume = Base::register_module<Surface_volume_module>();
    Base::set_step_name(volume, "Surface / Volume");
    e = Base::join_modules(boundary, volume, &set_boundary_of_volume);
    Base::set_edge_name(e, "boundary");

    Base::set_end_module(volume);
  }

};

#endif
