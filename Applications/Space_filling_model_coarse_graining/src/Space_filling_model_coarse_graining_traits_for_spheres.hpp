#ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_TRAITS_FOR_SPHERES_HPP_
#define _SPACE_FILLING_MODEL_COARSE_GRAINING_TRAITS_FOR_SPHERES_HPP_

/**
\file Space_filling_model_coarse_graining_traits_for_spheres.hpp

   \brief Instantiations of the types in Core with types in Models for using Space_filling_model_coarse_graining with inptu spheres.

   \author Tom Dreyfus

 */

//File loader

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

//Medial Axis

#ifndef _SBL_GT_UNION_OF_BALLS_MEDIAL_AXIS_3_DATA_STRUCTURE_HPP_
#include <SBL/GT/Union_of_balls_medial_axis_3_data_structure.hpp>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_MEDIAL_AXIS_3_BUILDER_HPP_
#include <SBL/GT/Union_of_balls_medial_axis_3_builder.hpp>
#endif

//Outer cover

//Mandatory to put this header here for compiling using both CGAL
//mesher and boost dijkstra shortest path
#ifndef _SBL_GT_UNION_OF_BALLS_EPSILON_SAMPLER_3_HPP_
#include <SBL/GT/Union_of_balls_epsilon_sampler_3.hpp>
#endif

#ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_OUTER_COVER_HPP_
#include "Space_filling_model_coarse_graining_outer_cover.hpp"
#endif

//Inner cover

#ifndef _CGAL_ALGEBRAIC_KERNEL_FOR_SPHERES_2_3_H_
#define _CGAL_ALGEBRAIC_KERNEL_FOR_SPHERES_2_3_H_
#include <CGAL/Algebraic_kernel_for_spheres_2_3.h>
#endif

#ifndef _CGAL_SPHERICAL_KERNEL_3_H_
#define _CGAL_SPHERICAL_KERNEL_3_H_
#include <CGAL/Spherical_kernel_3.h>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_VOLUME_3_HPP_
#include <SBL/GT/Union_of_balls_volume_3.hpp>
#endif

#ifdef SBL_INCREMENTAL_GREEDY
#ifndef _SBL_CADS_GREEDY_SELECTION_INCREMENTAL_HPP_
#include <SBL/CADS/Greedy_selection_incremental.hpp>
#endif
#else
#ifndef _SBL_CADS_GREEDY_SELECTION_HPP_
#include <SBL/CADS/Greedy_selection.hpp>
#endif
#endif

//Interpolated cover

#ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_INTERPOLATED_COVER_HPP_
#include "Space_filling_model_coarse_graining_interpolated_cover.hpp"
#endif

//Statistics

#ifndef _SBL_GT_BETTI_NUMBERS_3_HPP_
#include <SBL/GT/Betti_numbers_3.hpp>
#endif

//Output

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
template <class InputKernel, template <class FileLoaderBase> class TFileLoader> 
class T_Space_filling_model_coarse_graining_traits_for_spheres;


/**
   \addPackageComponent{Space_filling_model_coarse_graining, T_Space_filling_model_coarse_graining_traits_for_spheres,

   Space_filling_model_coarse_graining_traits_for_spheres.hpp,

   Traits class defining the types used in the package for txt files listing spheres,

   \tparam InputKernel Traits class defining base 3D geometric objects such as a sphere.

   \tparam TFileLoader Specialization of loader for spheres adapted to Space_filling_model_coarse_graining (see \refPackage{FileLoader}).   
 }
*/
template <class InputKernel, template <class FileLoaderBase> class TFileLoader>
class T_Space_filling_model_coarse_graining_traits_for_spheres
{

  //Types

public:

  typedef T_Space_filling_model_coarse_graining_traits_for_spheres<InputKernel, TFileLoader>           Self;
    
  //! \name Base geometric objects
  //! @{

public:

  //! Representation of the number type of input objects.
  typedef typename InputKernel::FT       Input_ft;

  //! Representation of a 3D input point. 
  typedef typename InputKernel::Point_3  Input_point_3;

  //! Representation of a 3D input sphere.
  typedef typename InputKernel::Sphere_3 Input_sphere_3;

  //! Representation of a 3D sphere as a weighted point.
  typedef CGAL::Weighted_point<Input_point_3, Input_ft>                Weighted_point;

  //! @}
  //! \name Loading the txt File
  //! @{

public:

  //! Base loader for txt files listing 3D spheres (see \refPackage{FileLoader}).
  typedef SBL::Models::T_Spheres_3_file_loader<Weighted_point, Input_point_3>          File_loader_base;
 
  //! Specialization of File_loader_base for using it in the manager.
  typedef TFileLoader<File_loader_base>                                                                File_loader;
    
  //! @}
  //! \name Alpha Complex
  //! @{

public:

  //! Traits class defining predicates and construction for the 3D alpha-complex.
  typedef CGAL::Regular_triangulation_euclidean_traits_3<InputKernel>    Traits;

  //! Base representation of a vertex in the 3D alpha-complex.
  typedef CGAL::Fixed_alpha_shape_vertex_base_3<Traits>                  Vb;

  //! Base representation of a cell in the 3D alpha-complex.
  typedef CGAL::Fixed_alpha_shape_cell_base_3<Traits>                    Cb;

  //! Base data structure of the 3D triangulation underlaying the alpha-complex.
  typedef CGAL::Triangulation_data_structure_3<Vb, Cb>                   Tds;

  //! Triangulation for the 3D spheres (represented as weighted points).
  typedef CGAL::Regular_triangulation_3<Traits, Tds>                     Rt;

  //! Alias for the 3D triangulation.
  typedef Rt                                                             Triangulation;

  //! 3D alpha-complex with a fixed alpha value.
  typedef CGAL::Fixed_alpha_shape_3<Rt>                                  Alpha_complex;

  struct Construct_triangulation;
    
  //! @}
  //! \name Boundary of Union of 3D Balls
  //! @{

public:

  //! Data structure encoding the boundary of the union of 3D balls (see \refPackage{Union_of_balls_boundary_3}).
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure
  <Alpha_complex>                                                   Boundary;

  //! Builder of the boundary from the alpah-complex of a set of balls (see \refPackage{Union_of_balls_boundary_3}).
  typedef SBL::GT::T_Union_of_balls_boundary_3_builder<Boundary>         Boundary_builder;
    
  //! @}
  //! \name Medial Axis of Union of 3D Balls
  //! @{

public:

  //! Representation of the medial-axis of the union of 3D balls (see \refPackage{Union_of_balls_medial_axis_3}).
  typedef SBL::GT::T_Union_of_balls_medial_axis_3_data_structure
  <Alpha_complex, Input_ft>                          Medial_axis;


  //! Builder for the medial-axis of the union of 3D balls (see \refPackage{Union_of_balls_medial_axis_3}).
  typedef SBL::GT::T_Union_of_balls_medial_axis_3_builder<Medial_axis>     Medial_axis_builder;

  //! 3D geometric kernel used for representing the objects in the medial-axis (see \refPackage{Union_of_balls_medial_axis_3}).
  typedef typename Medial_axis::
  Delaunay_triangulation_3::Geom_traits::Kernel                       Medial_axis_kernel;

  //! @}
  //! \name Volume Computation
  //! @{

public:

  //! Algebraic kernel used for computations over a 3D sphere.
  typedef CGAL::Algebraic_kernel_for_spheres_2_3
  <CGAL::Interval_nt<false> >                                    Algebraic_kernel_for_volume;

  //! 3D Spherical kernel with interval arithmetic.
  typedef CGAL::Spherical_kernel_3
  <CGAL::Simple_cartesian<CGAL::Interval_nt<false> >, 
   Algebraic_kernel_for_volume>                                 Spherical_kernel_for_volume;

  //! Computation of the surface and volume of a collection of balls (see \refPackage{Union_of_balls_surface_volume_3}).
  typedef SBL::GT::T_Union_of_balls_volume_3
  <Alpha_complex, Spherical_kernel_for_volume>                  Union_of_balls_volume_3;
    
  //! @}
  //! \name Inner cover
  //! @{

public:

  //! Traits class for the 3D triangulation of the arrangements (i.e 3D balls) used in the inner cover.
  typedef CGAL::Regular_triangulation_euclidean_traits_3
  <InputKernel>                                                Triangulation_of_arrangements_traits;

  //! Compare the radius of the smallest orthogonal sphere of input spheres to a given  radius.
  typedef typename Triangulation_of_arrangements_traits::
  Compare_weighted_squared_radius_3                              Compare_weighted_squared_radius_3;

  struct Info_for_triangulation_of_arrangements;

  //! Base representation of a vertex in the triangulation of arrangements.
  typedef CGAL::Triangulation_vertex_base_with_info_3
  <Info_for_triangulation_of_arrangements,
   Triangulation_of_arrangements_traits>                         Triangulation_vertex_base_3;

  //! Base representation of a cell in the triangulation of arrangements.
  typedef CGAL::Regular_triangulation_cell_base_3
  <Triangulation_of_arrangements_traits>                         Triangulation_cell_base_3;

  //! Base data structure of the triangulation of arrangements.
  typedef CGAL::Triangulation_data_structure_3
  <Triangulation_vertex_base_3, Triangulation_cell_base_3>       TDS_of_arrangements;

  //! Data structure of the triangulation of arrangements.
  typedef CGAL::Regular_triangulation_3
  <Triangulation_of_arrangements_traits, TDS_of_arrangements>    Triangulation_of_arrangements;

  struct Get_overlapping_spheres;

  struct Get_volume;

#ifdef SBL_INCREMENTAL_GREEDY
  //! Incremental version of the greedy selection algorithm (use \#define SBL_INCREMENTAL_GREEDY) (see \refPackage{Greedy_selection}).
  typedef SBL::CADS::T_Greedy_selection_incremental
  <typename Medial_axis::Vertex_handle, Get_volume,
   Get_overlapping_spheres>                                         Greedy_selection;
#else
  typedef SBL::CADS::T_Greedy_selection
  //! Greedy selection algorithm where the arrangements are 3D balls, and weights are volume of the arrangements (see \refPackage{Greedy_selection}).
  <typename Medial_axis::Vertex_handle, Get_volume,
   Get_overlapping_spheres>                                         Greedy_selection;
#endif

  //! @}
  //! \name Outer cover
  //! @{

public:

  //! Sampler of the surface of an union of 3D balls (see \refPackage{Union_of_balls_mesh_3}). 
  typedef SBL::GT::T_Union_of_balls_epsilon_mesh_3<Boundary>         Sampler;

  //! Builder of the outer cover of a set of balls from ttheir inner cover.
  typedef T_Space_filling_model_coarse_graining_outer_cover<Alpha_complex>                     Outer_cover;

  //! @}
  //! \name Interpolated cover
  //! @{

public:

  //! Builder of the interpolated cover of the union of 3D balls.
  typedef T_Space_filling_model_coarse_graining_interpolated_cover<Alpha_complex> Interpolated_cover;

  //! @}
  //! \name Statistics
  //! @{

public:

  //! Computation of the Betti numbers of an union of 3D balls.
  typedef SBL::GT::T_Betti_numbers_3<Alpha_complex>     Get_Betti_numbers;

  //! @}
  //! \name Output
  //! @{

public:

  //! Serialization of a vertex in a 3D weighted alpha-complex.
  typedef SBL::GT::T_Weighted_alpha_complex_3_serialized_vertex<Alpha_complex> Serialized_vertex;
  
  //! @}

};//end class T_Space_filling_model_coarse_graining_traits_for_spheres

//Implementation

//! Construct the triangulation of the ith list of objects loaded in the input file loader.
template <class InputKernel, template <class FileLoaderBase> class TFileLoader>
struct T_Space_filling_model_coarse_graining_traits_for_spheres<InputKernel, TFileLoader>::
  Construct_triangulation
{

  //Types

public:

  typedef Construct_triangulation Self;

  //! \name Functors
  //! @{

public:

  //! The file loader object contains a list of list of loaded spheres, and i points the ith list of spheres. 
  void operator()(File_loader& file_loader, unsigned i, Triangulation& T)const
  { 
    for(unsigned j = 0; j < file_loader.get_ith_data(i).size(); j++)
      T.insert(file_loader.get_ith_data(i)[j]);
  }

  //! @}

};//end struct Construct_triangulation

//! Data attached to a vertex in the triangulation of arrangements (that is a vertex in the medial-axis)
template <class InputKernel, template <class FileLoaderBase> class TFileLoader>
struct T_Space_filling_model_coarse_graining_traits_for_spheres<InputKernel, TFileLoader>::
  Info_for_triangulation_of_arrangements
{

  //Types

public:

  typedef Info_for_triangulation_of_arrangements Self;

  //! Representation of an arrangement as a maximal sphere centered on a vertex of the medial-axis.
  typedef typename Medial_axis::Vertex_handle    Arrangement;

  //! \name Attributes
  //! @{

public:

  //! The medial-axis vertex representing the arrangement.
  Arrangement v;

  //! The set of overlapping arrangements making the neighborhood of v.
  std::set<Arrangement> neighbors;

  //! @}

};//end struct Info_for_triangulation_of_arrangements

  //! Return the set of 3D spheres intersecting a given 3D sphere.
template <class InputKernel, template <class FileLoaderBase> class TFileLoader>
struct T_Space_filling_model_coarse_graining_traits_for_spheres<InputKernel, TFileLoader>::
  Get_overlapping_spheres
{

  //Types

public:

  typedef Get_overlapping_spheres Self;

  //! \name Attributes
  //! @{

private:

  //! 3D triangulation of the arrangements (i.e 3D spheres).
  Triangulation_of_arrangements m_T;

  //! Map the representation of the arrangements as vertices of the medial-axis to their representation as vertices of the triangulation.
  std::map<typename Medial_axis::Vertex_handle, typename Triangulation_of_arrangements::Vertex_handle> m_vertices_map;

  //! @}
  //! \name Constructors
  //! @{

public:

  //! Constructor initializing the triangulation of arrangements with the arrangements in betzeen [begin, end).
  template <class InputIterator>
  inline Get_overlapping_spheres(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      {
	typename Medial_axis::Sphere_3 S = it->get_maximal_sphere();
	typename Triangulation_of_arrangements::Vertex_handle 
	  v = this->m_T.insert(typename Triangulation_of_arrangements::Weighted_point
			       (typename Triangulation_of_arrangements::Bare_point
				(S.center().x(), S.center().y(), S.center().z()),
				S.squared_radius()));
	if(this->m_T.is_vertex(v))
	  v->info().v = it;
      }

    for(typename Triangulation_of_arrangements::Finite_vertices_iterator
	  it = this->m_T.finite_vertices_begin(); it != this->m_T.finite_vertices_end(); it++)
      this->m_vertices_map.insert(std::make_pair(it->info().v, it));
  }

  //! @}
  //! \name Functors
  //! @{

public:

  //! Just keep all the arrangements that are represented in the triangulation.
  template <class OutputIterator>
  inline OutputIterator operator()(OutputIterator out)
  { 
    for(typename Triangulation_of_arrangements::Finite_vertices_iterator
	  it = this->m_T.finite_vertices_begin(); it != this->m_T.finite_vertices_end(); it++)
      {
	*out = it->info().v;
	out++;
      }

    return out;
  }

  //! Put in the output iterator all the arrangements overlapping with the input arrangement v_medial.
  template <class OutputIterator>
  inline OutputIterator operator()(typename Medial_axis::Vertex_handle v_medial, OutputIterator out)
  { 
    typename Medial_axis::Sphere_3 S = v_medial->get_maximal_sphere();
    typename Triangulation_of_arrangements::Weighted_point wp
      (typename Triangulation_of_arrangements::Bare_point
       (S.center().x(), S.center().y(), S.center().z()),
       S.squared_radius());

    typename Triangulation_of_arrangements::Vertex_handle v = this->m_vertices_map[v_medial];
    std::stack<typename Triangulation_of_arrangements::Vertex_handle> vertices;
    std::vector<typename Triangulation_of_arrangements::Vertex_handle> adjacent_vertices;
    this->m_T.adjacent_vertices(v, std::back_inserter(adjacent_vertices));

    for(unsigned i = 0; i < adjacent_vertices.size(); i++)
      if(Compare_weighted_squared_radius_3()(v->point(), adjacent_vertices[i]->point(), 
					     Input_ft(0)) == CGAL::NEGATIVE)
	{
	  v->info().neighbors.insert(adjacent_vertices[i]->info().v);
	  vertices.push(adjacent_vertices[i]);
	}//end init stack

    while(!vertices.empty())
      {
	      
	typename Triangulation_of_arrangements::Vertex_handle u = vertices.top();
	vertices.pop();
	adjacent_vertices.clear();
	this->m_T.adjacent_vertices(u, std::back_inserter(adjacent_vertices));

	for(unsigned i = 0; i < adjacent_vertices.size(); i++)
	  if(v != adjacent_vertices[i] && 
	     Compare_weighted_squared_radius_3()(v->point(), adjacent_vertices[i]->point(), 
						 Input_ft(0)) == CGAL::NEGATIVE &&
	     v->info().neighbors.find(adjacent_vertices[i]->info().v) == v->info().neighbors.end())
	    {
	      v->info().neighbors.insert(adjacent_vertices[i]->info().v);
	      vertices.push(adjacent_vertices[i]);
	    }
      }//end while stack is not empty

    return std::copy(v->info().neighbors.begin(), v->info().neighbors.end(), out);
  }

  //! @}

};//end Get_overlapping_spheres

//! Return the volume of an arrangement.
template <class InputKernel, template <class FileLoaderBase> class TFileLoader>
struct T_Space_filling_model_coarse_graining_traits_for_spheres<InputKernel, TFileLoader>::
  Get_volume
{

  //Types

public:

  typedef Get_volume                                           Self;

  //! Representation of the number type of the output volume. 
  typedef typename Union_of_balls_volume_3::Output_kernel::FT  FT;

  //! \name Functors
  //! @{

public:

  //! Compute the volume of the arrangement represented by the input medial-axis vertex.
  FT operator()(typename Medial_axis::Vertex_handle v)const
  {
    std::list<Input_sphere_3> spheres;
    spheres.push_back(Input_sphere_3
		      (CGAL::Cartesian_converter<Medial_axis_kernel, InputKernel>()
		       (v->get_maximal_sphere().center()),
		       v->get_maximal_sphere().squared_radius()));
    Union_of_balls_volume_3 volume(spheres.begin(), spheres.end(), 0);
    return volume.volume();
  }

  //! Compute the volume of the union of the arrangements in between [begin, end). 
  template <class InputIterator>
  FT operator()(InputIterator begin, InputIterator end)const
  {
    std::list<Input_sphere_3> spheres;
    for(InputIterator it = begin; it != end; it++)
      spheres.push_back(Input_sphere_3
			(CGAL::Cartesian_converter<Medial_axis_kernel, InputKernel>()
			 ((*it)->get_maximal_sphere().center()),
			 (*it)->get_maximal_sphere().squared_radius()));
    Union_of_balls_volume_3 volume(spheres.begin(), spheres.end(), 0);
    return volume.volume();
  }

  //!@}

};// end struct Get_volume

#endif
