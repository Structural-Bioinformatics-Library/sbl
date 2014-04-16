#ifndef _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_FOR_SPHERES_HPP_
#define _SPACE_FILLING_MODEL_SURFACE_VOLUME_TRAITS_FOR_SPHERES_HPP_

/**
\file Space_filling_model_surface_volume_traits_for_spheres.hpp

   \brief Instantiations of the types in Core with types in Models for using Space_filling_model_surface_volume with txt files.

   \author Tom Dreyfus

 */

//Biological models

#ifndef _SBL_MODELS_SPHERES_3_FILE_LOADER_HPP_
#include <SBL/Models/Spheres_3_file_loader.hpp>
#endif

//Alpha Complex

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

#ifndef _SBL_GT_IO_WEIGHTED_ALPHA_COMPLEX_3_SERIALIZED_HPP_
#include <SBL/GT/IO/Weighted_alpha_complex_3_serialized.hpp>
#endif

//List of classes
template <class InputKernel> struct T_Space_filling_model_surface_volume_traits_for_spheres;

/**
   \addPackageComponent{Space_filling_model_surface_volume, T_Space_filling_model_surface_volume_traits_for_spheres,

   Space_filling_model_surface_volume_traits_for_spheres.hpp,

   Traits class defining the types used in the package for txt files containing weighted points,

   \tparam InputKernel 3D Geometric Kernel used for representing the input weighted points.  
 }
*/
template <class InputKernel>
struct T_Space_filling_model_surface_volume_traits_for_spheres
{

  //Types

public:

  typedef T_Space_filling_model_surface_volume_traits_for_spheres<InputKernel>         Self;

  //! \name Loading the txt File
  //! @{

public:


  //! Representation of a 3D sphere as a 3D weighted point.
  typedef CGAL::Weighted_point<typename InputKernel::Point_3,
			       typename InputKernel::FT>            Weighted_point;


  //! Loader of 3D spheres represented by weighted pointse (see \refPackage{FileLoader}).
  typedef SBL::Models::T_Spheres_3_file_loader<Weighted_point, 
					       typename InputKernel::Point_3>    File_loader;
    
  //! @}
  //! \name Alpha Complex
  //! @{

public:

  //! Traits class defining predicates and construction for the 3D alpha-complex.
  typedef CGAL::Regular_triangulation_euclidean_traits_3<InputKernel>Traits;

  //! Base representation of a vertex in the 3D alpha-complex.
  typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>              Vb;

  //! Base representation of a cell in the 3D alpha-complex.
  typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>                Cb;

  //! Base data structure of the 3D triangulation underlaying the alpha-complex.
  typedef CGAL::Triangulation_data_structure_3<Vb, Cb>               Tds;

  //! Triangulation for the 3D spheres (represented as weighted points).
  typedef CGAL::Regular_triangulation_3<Traits, Tds>                 Rt;

  //! Alias for the 3D triangulation.
  typedef Rt                                                         Triangulation;

  //! 3D alpha-complex with a fixed alpha value.
  typedef CGAL::Fixed_alpha_shape_3<Rt>                              Alpha_complex;

  struct Construct_triangulation;
    
  //! @}
  //! \name Volume Computation
  //! @{

public:

  //! 3D Spherical kernel with exact representation of points at the boundary of a sphere.
  typedef CGAL::Exact_spherical_kernel_3                                       Exact_spherical_kernel_3;

  //! Precise computation of the surface and volume of a collection of balls.
  typedef SBL::GT::T_Union_of_balls_volume_3<Alpha_complex, 
					     Exact_spherical_kernel_3>         Union_of_balls_volume_3_SK_exact;

  //! 3D geometric kernel dealing with interval arithmetic.
  typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >                    Interval_kernel;

  //! Algebraic kernel for a 3D spherical kernel dealing with interval arithmetic.
  typedef CGAL::Algebraic_kernel_for_spheres_2_3<typename Interval_kernel::FT> Interval_algebraic_kernel;

  //! 3D spherical kernelAlgebraic kernel for a 3D spherical kernel dealing with interval arithmetic.
  typedef CGAL::Spherical_kernel_3<Interval_kernel, Interval_algebraic_kernel> Interval_spherical_kernel;

  //! Approximated computation of the surface and volume of a collection of balls.
  typedef SBL::GT::T_Union_of_balls_volume_3<Alpha_complex, 
					     Interval_spherical_kernel>        Union_of_balls_volume_3_SK_inexact;
    
  //! @}
  //! \name Statistics
  //! @{

public:

  //! Computation of Betti numbers from the alpha-complex.
  typedef SBL::GT::T_Betti_numbers_3<Alpha_complex>                            Get_Betti_numbers;
    
  //! @}
  //! \name Output
  //! @{

public:

  //! Serialization of a vertex.
  typedef SBL::GT::T_Weighted_alpha_complex_3_serialized_vertex<Alpha_complex> Serialized_vertex;

};//end struct T_Space_filling_model_surface_volume_traits_for_spheres

//Implementation

//! \brief Construct the triangulation associated to an input molecular model.
template <class InputKernel>
struct T_Space_filling_model_surface_volume_traits_for_spheres<InputKernel>::
  Construct_triangulation
{

  //! Functor filling the output triangulation T with the data loaded in the input file loader.
  void operator()(File_loader& file_loader, Triangulation& T)const
  { 
    for(unsigned i = 0; i < file_loader.get_data().size(); i++)
      T.insert(file_loader.get_data()[i]);
  }

};//end struct Construct_triangulation

#endif
