#ifndef _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_HPP_

/**
\file Space_filling_model_surface_volume_traits.hpp

   \brief Instantiations of the types in Core with types in Models for using Space_filling_model_surface_volume.

   \author Tom Dreyfus

 */

//Volume computation

#ifndef _CGAL_SIMPLE_CARTESIAN_H_
#define _CGAL_SIMPLE_CARTESIAN_H_
#include <CGAL/Simple_cartesian.h>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_VOLUME_3_HPP_
#include <SBL/GT/Union_of_balls_volume_3.hpp>
#endif

//Statistics

#ifndef _SBL_GT_BETTI_NUMBERS_3_HPP_
#include <SBL/GT/Betti_numbers_3.hpp>
#endif

//Output

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

//List of classes
template <class AlphaComplex, class FileLoader, class ConstructTriangulation, class SerializedVertex> 
struct T_Space_filling_model_surface_volume_traits;

/**
   \addPackageComponent{Space_filling_model_surface_volume, T_Space_filling_model_surface_volume_traits,

   Space_filling_model_surface_volume_traits.hpp,

   Traits class defining the types used in the package,

   \tparam AlphaComplex 3D weighted alpha-complex of the input spheres.

   \tparam FileLoader File loader adapted to Space_filling_model_surface_volume (see \refPackage{FileLoader}). 

   \tparam ConstructTriangulation Functor filling a triangulation with the objects loaded by the input file loader.

   \tparam SerializedVertex Serialized wrapper for vertices of the alpha-complex (see \refPackage{Alpha_complexes_extensions}).
 }
*/
template <class AlphaComplex, class FileLoader, class ConstructTriangulation, class SerializedVertex> 
struct T_Space_filling_model_surface_volume_traits
{

  //Types

public:

  typedef T_Space_filling_model_surface_volume_traits
  <AlphaComplex, FileLoader, ConstructTriangulation, SerializedVertex>                              Self;

  typedef AlphaComplex                                                                              Alpha_complex;

  typedef FileLoader                                                                                File_loader;

  typedef ConstructTriangulation                                                                    Construct_triangulation;

  typedef SerializedVertex                                                                          Serialized_vertex;
    
  //! \name Base geometric objects
  //! @{

public:

  //! Representation of the geometric kernel.
  typedef typename Alpha_complex::Geom_traits::Kernel     Input_kernel;

  //! Representation of the number type of input objects.
  typedef typename Input_kernel::FT                       Input_ft;

  //! Representation of a 3D input point. 
  typedef typename Input_kernel::Point_3                  Input_point_3;

  //! Representation of a 3D sphere as a weighted point.
  typedef CGAL::Weighted_point<Input_point_3, Input_ft>   Weighted_point;
    
  //! @}
  //! \name Alpha Complex
  //! @{

public:

  //!  3D triangulation underlying  the alpha-complex.
  typedef typename Alpha_complex::Triangulation          Triangulation;
    
  //! @}
  //! \name Volume Computation
  //! @{

public:

  //! 3D Spherical kernel with exact representation for points on the boundary of the union.
  typedef CGAL::Exact_spherical_kernel_3                                       Exact_spherical_kernel_3;

  //! 3D geometric kernel dealing with interval arithmetic.
  typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >                    Interval_kernel;

  //! Algebraic kernel for a 3D spherical kernel dealing with interval arithmetic.
  typedef CGAL::Algebraic_kernel_for_spheres_2_3<typename Interval_kernel::FT> Interval_algebraic_kernel;

  //! 3D spherical kernelAlgebraic kernel for a 3D spherical kernel dealing with interval arithmetic.
  typedef CGAL::Spherical_kernel_3<Interval_kernel, Interval_algebraic_kernel> Interval_spherical_kernel;

  //! Algorithm implementing the computation of the surface and volume of a collection of balls, using the exact spherical kernel
  typedef SBL::GT::T_Union_of_balls_volume_3<Alpha_complex, 
					     Exact_spherical_kernel_3>         Union_of_balls_volume_3_SK_exact;

  //! Algorithm implementing the computation of the surface and volume of a collection of balls, using the interval arithmetic kernel
  typedef SBL::GT::T_Union_of_balls_volume_3<Alpha_complex, 
					     Interval_spherical_kernel>        Union_of_balls_volume_3_SK_inexact;
    
  //! @}
  //! \name Statistics
  //! @{

public:

  //! Algorithm coputing the Betti numbers from the alpha-complex.
  typedef SBL::GT::T_Betti_numbers_3<Alpha_complex>                            Get_Betti_numbers;
    
  //! @}

};//end class T_Space_filling_model_surface_volume_traits

#endif
