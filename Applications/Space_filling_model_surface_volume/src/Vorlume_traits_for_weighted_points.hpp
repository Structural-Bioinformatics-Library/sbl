#ifndef _VORLUME_TRAITS_FOR_WEIGHTED_POINTS_HPP_
#define _VORLUME_TRAITS_FOR_WEIGHTED_POINTS_HPP_

/**
\file Vorlume_traits_for_weighted_points.hpp

\brief Instantiations of the types in ABS-core with types in ABS-models for Vorlume.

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

#ifndef _SBL_GT_UNION_OF_BALLS_VOLUME_3_HPP_
#include <SBL/GT/Union_of_balls_volume_3.hpp>
#endif

//Statistics

#ifndef _SBL_GT_WEIGHTED_ALPHA_COMPLEX_EXTENSION_3_HPP_
#include <SBL/GT/Weighted_alpha_complex_extension_3.hpp>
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

//Output

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _SBL_GT_IO_WEIGHTED_ALPHA_COMPLEX_3_SERIALIZED_HPP_
#include <SBL/GT/IO/Weighted_alpha_complex_3_serialized.hpp>
#endif

//List of classes
template <class InputKernel,
	  class SphericalKernel>          struct T_Vorlume_traits_for_weighted_points;

/**
\struct T_Vorlume_traits

\brief Instantiations of the types in ABS-core with types in ABS-models for Vorlume.

*/
template <class InputKernel, class SphericalKernel>
struct T_Vorlume_traits_for_weighted_points
{

public:

  typedef T_Vorlume_traits_for_weighted_points<InputKernel, 
					       SphericalKernel>      Self;


public:

  typedef InputKernel                                                Input_kernel;

  typedef SphericalKernel                                            Spherical_kernel;

public:

  typedef CGAL::Weighted_point<typename Input_kernel::Point_3,
			       typename Input_kernel::FT>            Weighted_point;


  typedef SBL::Models::T_Spheres_3_file_loader<Weighted_point, 
					       typename Input_kernel::Point_3>    File_loader;

  //Alpha complex definition

public:

  typedef CGAL::Regular_triangulation_euclidean_traits_3<InputKernel>Traits;

  typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>              Vb;

  typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>                Cb;

  typedef CGAL::Triangulation_data_structure_3<Vb, Cb>               Tds;

  typedef CGAL::Regular_triangulation_3<Traits, Tds>                 Rt;

  typedef CGAL::Fixed_alpha_shape_3<Rt>                              Alpha_complex;

  typedef Rt                                                         Triangulation;

  struct Construct_triangulation
  {
    void operator()(File_loader& file_loader, Triangulation& T)const
    {
      for(unsigned i = 0; i < file_loader.get_data().size(); i++)
	T.insert(file_loader.get_data()[i]);
    }
  };

  //Volume definitions

public:


  typedef SBL::GT::T_Union_of_balls_volume_3<Alpha_complex, 
					     Spherical_kernel>           Union_of_balls_volume_3;

  //Statistics definitions

public:

  typedef SBL::GT::T_Weighted_alpha_complex_extension_3<Alpha_complex>   Alpha_complex_extension;

  typedef typename Alpha_complex_extension::
  template T_Get_Betti_numbers<>                                    Get_Betti_numbers;

  //Serialization

public:

  typedef SBL::GT::T_Weighted_alpha_complex_3_serialized_vertex<Alpha_complex> Serialized_vertex;

};//end struct T_Vorlume_traits_for_weighted_points

#endif
