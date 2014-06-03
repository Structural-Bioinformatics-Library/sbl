#ifndef _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_HPP_

/**
\file Space_filling_model_surface_volume_traits.hpp

   \brief Traits class defining the types for computing the surface and the volume of an union of 3D balls.

   \author Tom Dreyfus

 */

//Volume computation

#ifndef _CGAL_SIMPLE_CARTESIAN_H_
#define _CGAL_SIMPLE_CARTESIAN_H_
#include <CGAL/Simple_cartesian.h>
#endif

#ifndef  _CGAL_SPHERICAL_KERNEL_3_H_
#define  _CGAL_SPHERICAL_KERNEL_3_H_
#include <CGAL/Spherical_kernel_3.h>
#endif

#ifndef  _CGAL_EXACT_SPHERICAL_KERNEL_3_H_
#define  _CGAL_EXACT_SPHERICAL_KERNEL_3_H_
#include <CGAL/Exact_spherical_kernel_3.h>
#endif

#ifndef _CGAL_SIMPLE_CARTESIAN_H_
#define _CGAL_SIMPLE_CARTESIAN_H_
#include <CGAL/Simple_cartesian.h>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_DATA_STRUCTURE_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#endif

//Output

#ifndef _SBL_IO_HIERARCHICAL_SERIALIZATION_XML_ARCHIVE_HPP_
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _SPACE_FILLING_MODEL_SURFACE_VOLUME_OUTPUT_SERIALIZATION_HPP_
#include "Space_filling_model_surface_volume_output_serialization.hpp"
#endif

//List of classes
template <class AlphaComplex, class FileLoader, class InputDataBuilder> 
struct T_Space_filling_model_surface_volume_traits;

/**
   \addPackageComponent{Space_filling_model_surface_volume, T_Space_filling_model_surface_volume_traits ,
   Traits class defining the types for computing the surface and the volume of an union of 3D balls.,

   \details It is designed such that the input of the application may
   be either a family of 3D balls loaded from a txt file\, or a
   molecular structure loaded from a PDB file. In the latter case\, a
   molecular structure is an ensemble of particles that can be atoms
   or pseudo-atoms\, as defined in \refPackage{ParticleTraits}. The
   dependency to the input format is reduced to the three template
   parameters.

   \tparam AlphaComplex 3D weighted alpha-complex of the input balls /
   particles (see \refPackage{Alpha_complex_of_molecular_model}).

   \tparam FileLoader Loader for PDB files or txt files listing 3D
   balls (see \refPackage{FileLoader}). THe two models that are
   proposed are SBL::Models::T_PDB_file_loader and SBL::Models::T_Spheres_3_file_loader.

   \tparam InputDataBuilder Algorithm building a triangulation
   with the 3D balls / particles loaded by the file loader. It
   requires a functor with two arguments: the file loader containing
   the loaded data\, and the output triangulation to fill.

 }
*/
template <class AlphaComplex, class FileLoader, class InputDataBuilder> 
struct T_Space_filling_model_surface_volume_traits
{

  //Types

public:

  typedef T_Space_filling_model_surface_volume_traits
  <AlphaComplex, FileLoader, InputDataBuilder>                                                      Self;

  typedef AlphaComplex                                                                              Alpha_complex;

  typedef FileLoader                                                                                File_loader;

  typedef InputDataBuilder                                                                          Input_data_builder;
    
  //! \name Volume Computation
  //! @{

public:

  //! Data structure representing the boundary of the union of 3D balls. (see \refPackage{Union_of_balls_boundary_3}).
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>   Boundary;

  //! Algorithm filling an input boundary data structure using the alpha-complex of a set of 3D balls. (see \refPackage{Union_of_balls_boundary_3}).
  typedef SBL::GT::T_Union_of_balls_boundary_3_builder<Boundary>               Boundary_builder;

  //! 3D Spherical kernel with exact representation for points on the boundary of the union (see \refPackage{CGAL 3D Spherical Geometry Kernel, http://doc.cgal.org/latest/Circular_kernel_3/index.html#Chapter_3D_Spherical_Geometry_Kernel}).
  typedef CGAL::Exact_spherical_kernel_3                                       Exact_spherical_kernel_3;

  //! 3D geometric kernel dealing with interval arithmetic (see \refPackage{CGAL 2D and 3D Linear Geometry Kernel, http://doc.cgal.org/latest/Kernel_23/index.html#Chapter_2D_and_3D_Geometry_Kernel}).
  typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >                    Interval_kernel;

  //! Algebraic kernel for a 3D spherical kernel dealing with interval arithmetic (see \refPackage{CGAL 3D Spherical Geometry Kernel, http://doc.cgal.org/latest/Circular_kernel_3/index.html#Chapter_3D_Spherical_Geometry_Kernel}).
  typedef CGAL::Algebraic_kernel_for_spheres_2_3<typename Interval_kernel::FT> Interval_algebraic_kernel;

  //! 3D spherical kernelAlgebraic kernel for a 3D spherical kernel dealing with interval arithmetic (see \refPackage{CGAL 3D Spherical Geometry Kernel, http://doc.cgal.org/latest/Circular_kernel_3/index.html#Chapter_3D_Spherical_Geometry_Kernel}).
  typedef CGAL::Spherical_kernel_3<Interval_kernel, Interval_algebraic_kernel> Interval_spherical_kernel;

  //! Algorithm implementing the computation of the surface and volume of a collection of balls, using the exact spherical kernel (see \refPackage{Union_of_balls_surface_volume_3}).
  typedef SBL::GT::T_Union_of_balls_volume_3<Alpha_complex, 
					     Exact_spherical_kernel_3>         Union_of_balls_volume_3_SK_exact;

  //! Algorithm implementing the computation of the surface and volume of a collection of balls, using the interval arithmetic kernel (see \refPackage{Union_of_balls_surface_volume_3}).
  typedef SBL::GT::T_Union_of_balls_volume_3<Alpha_complex, 
					     Interval_spherical_kernel>        Union_of_balls_volume_3_SK_inexact;
    
  //! @}
  //! \name Statistics
  //! @{

public:

  //! Algorithm computing the Betti numbers from the alpha-complex (see \refPackage{Betti_numbers_3}).
  typedef SBL::GT::T_Betti_numbers_3<Alpha_complex>                            Get_Betti_numbers;
    
  //! @}

};//end class T_Space_filling_model_surface_volume_traits

#endif
