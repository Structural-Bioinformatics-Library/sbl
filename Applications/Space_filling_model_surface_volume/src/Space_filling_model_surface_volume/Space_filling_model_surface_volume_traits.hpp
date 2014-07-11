#ifndef _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_HPP_

/**
\file Space_filling_model_surface_volume_traits.hpp

   \brief Traits class defining the types for computing the surface and the volume of an union of 3D balls.

   \author Tom Dreyfus

 */

//Biological models

#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#include <SBL/Models/PDB_file_loader.hpp>
#endif

#ifndef _SBL_MODELS_SPHERES_3_FILE_LOADER_HPP_
#include <SBL/Models/Spheres_3_file_loader.hpp>
#endif

//Requirements for modules

#ifndef _CGAL_REGULAR_TRIANGULATION_EUCLIDEAN_TRAITS_3_H_
#define _CGAL_REGULAR_TRIANGULATION_EUCLIDEAN_TRAITS_3_H_
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#endif

#ifndef _CGAL_REGULAR_TRIANGULATION_3_H_
#define _CGAL_REGULAR_TRIANGULATION_3_H_
#include <CGAL/Regular_triangulation_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_VERTEX_BASE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_VERTEX_BASE_3_H_
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_CELL_BASE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_CELL_BASE_3_H_
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_3_H_
#include <CGAL/Fixed_alpha_shape_3.h>
#endif

#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_SPLIT_FREE_HPP_
#define _BOOST_SERIALIZATION_SPLIT_FREE_HPP_
#include <boost/serialization/split_free.hpp>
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

//List of classes
template <class ParticleTraits, class ParticlesBuilder>
struct T_Space_filling_model_surface_volume_traits_for_particles;
template <class GeometricKernel>
struct T_Space_filling_model_surface_volume_traits_for_spheres;

/**
   \addPackageComponent{Space_filling_model_surface_volume, T_Space_filling_model_surface_volume_traits_for_particles ,
   Traits class defining the types for computing the surface and the volume of an union of 3D balls.,

   \details It is designed such that the input of the application is a
   molecular structure loaded from a PDB file, that is an ensemble of particles that can be atoms
   or pseudo-atoms\, as defined in \refPackage{ParticleTraits}. There are two template
   parameters.

   \tparam ParticleTraits Traits class defining a particle  (see \refPackage{ParticleTraits})

   \tparam ParticlesBuilder Functor creating atoms or pseudo-atoms for the PDB file loader  (see \refPackage{ParticleTraits})

 }
*/
template <class ParticleTraits, class ParticlesBuilder>
struct T_Space_filling_model_surface_volume_traits_for_particles
{
     
  //File loader for particles files.
  typedef SBL::Models::T_PDB_file_loader
  <typename ParticleTraits::Molecular_system>                                     File_loader;

  typedef ParticleTraits                                                          Particle_traits;

  //Requirements of Alpha_complex_of_molecular_model module
  typedef typename Particle_traits::Atom                                          Atom;

  typedef typename std::vector<Atom> Particles_container;

  //Requirements of Alpha_complex_of_molecular_model module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;

  struct Alpha_complex_input_builder
  {
    template <class AlphaComplexModule>
    inline void operator()(File_loader& file_loader, AlphaComplexModule& module)
    {
      assert(file_loader.get_data().has_model(file_loader.get_model_number()));
      ParticlesBuilder()(file_loader.get_data().get_model(file_loader.get_model_number()),
			 std::back_inserter(module.get_particles()));
      module.get_triangulation().set_added_radius(file_loader.get_radius_of_water_probe());      
    }
  };

  //Requirements of Union_of_balls_boundary_3_module
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>    Union_of_balls_boundary_3;

};//end traits class 


/**
   \addPackageComponent{Space_filling_model_surface_volume, T_Space_filling_model_surface_volume_traits_for_spheres ,
   Traits class defining the types for computing the surface and the volume of an union of 3D balls.,

   \details It is designed such that the input of the application is a family of 3D balls loaded from a txt file. The template parameter is:

   \tparam GeometricKernel A traits class defining 3D geometric objects.
 }
*/
template <class GeometricKernel>
struct T_Space_filling_model_surface_volume_traits_for_spheres
{

  typedef typename GeometricKernel::Point_3                                   Point_3;


  typedef CGAL::Weighted_point<Point_3, typename GeometricKernel::FT>         Atom;
     
  //File loader for spheres files.
  typedef SBL::Models::T_Spheres_3_file_loader
  <Atom, Point_3>                                                            File_loader;

  typedef CGAL::Regular_triangulation_euclidean_traits_3<GeometricKernel>    Traits;

  typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>                      Vb; 

  typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>                        Cb;

  typedef CGAL::Triangulation_data_structure_3<Vb, Cb>                       Tds;

  typedef CGAL::Regular_triangulation_3<Traits, Tds>                         Rt;

  typedef CGAL::Fixed_alpha_shape_3<Rt>                                      Alpha_complex;

  typedef typename std::vector<Atom> Particles_container;

  struct Alpha_complex_input_builder
  {
    template <class AlphaComplexModule>
    inline void operator()(File_loader& file_loader, AlphaComplexModule& module)
    {
      std::copy(file_loader.get_data().begin(),
		file_loader.get_data().end(),
		std::back_inserter(module.get_particles()));
    }

  };

  //Requirements of Union_of_balls_boundary_3_module
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>  Union_of_balls_boundary_3;


};//end traits class 

#endif
