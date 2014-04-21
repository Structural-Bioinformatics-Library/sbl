#ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_TRAITS_FOR_SPHERES_HPP_
#define _SPACE_FILLING_MODEL_COARSE_GRAINING_TRAITS_FOR_SPHERES_HPP_

/**
\file Space_filling_model_coarse_graining_traits_for_spheres.hpp

   \brief Instantiations of the types in Core with types in Models for using Space_filling_model_coarse_graining with inptu spheres.

   \author Tom Dreyfus

 */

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

//Interpolated cover

#ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_INTERPOLATED_COVER_HPP_
#include "Space_filling_model_coarse_graining_interpolated_cover.hpp"
#endif

//Statistics

#ifndef _SBL_GT_BETTI_NUMBERS_3_HPP_
#include <SBL/GT/Betti_numbers_3.hpp>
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
template <class InputKernel, class FileLoader,
	  template <class A, class B, class C> class TGreedySelection> struct T_Space_filling_model_coarse_graining_traits_for_spheres;

/**
\struct T_Space_filling_model_coarse_graining_traits_for_spheres

\brief Instantiations of the types in Core with types in Models for Space_filling_model_coarse_graining.

*/
template <class InputKernel, class FileLoader,
	  template <class A, class B, class C> class TGreedySelection>
struct T_Space_filling_model_coarse_graining_traits_for_spheres
{

public:

  typedef T_Space_filling_model_coarse_graining_traits_for_spheres<InputKernel, FileLoader, 
			     TGreedySelection>           Self;

  typedef InputKernel                                                Input_kernel;

  typedef FileLoader                                                 File_loader;
    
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

  struct Construct_triangulation
  {
    void operator()(File_loader& file_loader, unsigned i, Triangulation& T)const
    { 
      for(unsigned j = 0; j < file_loader.get_ith_data(i).size(); j++)
	T.insert(file_loader.get_ith_data(i)[j]);
    }
  };

  //Boundary definitions

public:

  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure
  <Alpha_complex>                                                   Boundary;

  typedef SBL::GT::T_Union_of_balls_boundary_3_builder<Boundary>         Boundary_builder;

  //Medial axis definitions

public:

  //The second parameter refers to the base number type for the
  //Delaunay Triangulation: here, we take the same as for the
  //alpha-complex
  typedef SBL::GT::T_Union_of_balls_medial_axis_3_data_structure
  <Alpha_complex, typename InputKernel::FT>                          Medial_axis;

  typedef SBL::GT::T_Union_of_balls_medial_axis_3_builder<Medial_axis>     Medial_axis_builder;

  typedef typename Medial_axis::
  Delaunay_triangulation_3::Geom_traits::Kernel                       Medial_axis_kernel;

  //Volume definitions

public:

  typedef CGAL::Algebraic_kernel_for_spheres_2_3
  <CGAL::Interval_nt<false> >                                    Algebraic_kernel_for_volume;

  typedef CGAL::Spherical_kernel_3
  <CGAL::Simple_cartesian<CGAL::Interval_nt<false> >, 
   Algebraic_kernel_for_volume>                                 Spherical_kernel_for_volume;

  typedef SBL::GT::T_Union_of_balls_volume_3
  <Alpha_complex, Spherical_kernel_for_volume>                  Union_of_balls_volume_3;

  //Inner cover

public:

  //Triangulation of arrangements

  typedef CGAL::Regular_triangulation_euclidean_traits_3
  <InputKernel>                                                Triangulation_of_arrangements_traits;

  // typedef CGAL::Regular_triangulation_euclidean_traits_3
  // <Medial_axis_kernel>                                           Triangulation_of_arrangements_traits;

  typedef typename Triangulation_of_arrangements_traits::
  Compare_weighted_squared_radius_3                              Compare_weighted_squared_radius_3;

  struct Info_for_triangulation_of_arrangements
  {
    typename Medial_axis::Vertex_handle v;
    std::set<typename Medial_axis::Vertex_handle> neighbors;
  };

  typedef CGAL::Triangulation_vertex_base_with_info_3
  <Info_for_triangulation_of_arrangements,
   Triangulation_of_arrangements_traits>                         Triangulation_vertex_base_3;

  typedef CGAL::Regular_triangulation_cell_base_3
  <Triangulation_of_arrangements_traits>                         Triangulation_cell_base_3;

  typedef CGAL::Triangulation_data_structure_3
  <Triangulation_vertex_base_3, Triangulation_cell_base_3>       TDS_of_arrangements;

  typedef CGAL::Regular_triangulation_3
  <Triangulation_of_arrangements_traits, TDS_of_arrangements>    Triangulation_of_arrangements;

  // //Allows to retain not hidden arrangements + fast search of spheres intersection
  // struct Collect_edges_of_intersection_graph
  // {
  //   template <class InputIterator, class OutputIterator1, class OutputIterator2>
  //   std::pair<OutputIterator1, OutputIterator2>
  //   operator()(InputIterator begin, InputIterator end, OutputIterator1 out1, OutputIterator2 out2)const
  //   {
  //     Triangulation_of_arrangements T;
  //     for(InputIterator it = begin; it != end; it++)
  // 	{
  // 	  typename Medial_axis::Sphere_3 S = it->get_maximal_sphere();
  // 	  typename Triangulation_of_arrangements::Vertex_handle 
  // 	    v = T.insert(typename Triangulation_of_arrangements::Weighted_point
  // 			 (typename Triangulation_of_arrangements::Bare_point
  // 			  (S.center().x(), S.center().y(), S.center().z()),
  // 			  S.squared_radius()));
  // 	  if(T.is_vertex(v))
  // 	    v->info().v = it;
  // 	}
  //     unsigned i = 1;
  //     for(typename Triangulation_of_arrangements::Finite_vertices_iterator
  // 	    it = T.finite_vertices_begin(); it != T.finite_vertices_end(); it++, i++)
  // 	{
  // 	  typename Triangulation_of_arrangements::Vertex_handle v = it;

  // 	  *out1 = v->info().v;
  // 	  out1++;

  // 	  std::stack<typename Triangulation_of_arrangements::Vertex_handle> vertices;
  // 	  std::vector<typename Triangulation_of_arrangements::Vertex_handle> adjacent_vertices;
  // 	  T.adjacent_vertices(v, std::back_inserter(adjacent_vertices));

  // 	  for(unsigned i = 0; i < adjacent_vertices.size(); i++)
  // 	    if(Compare_weighted_squared_radius_3()(v->point(), adjacent_vertices[i]->point(), 
  // 						   typename InputKernel::FT(0)) == CGAL::NEGATIVE)
  // 	      {
  // 		v->info().neighbors.insert(adjacent_vertices[i]->info().v);
  // 		vertices.push(adjacent_vertices[i]);
  // 	      }//end init stack

  // 	  while(!vertices.empty())
  // 	    {
	      
  // 	      typename Triangulation_of_arrangements::Vertex_handle u = vertices.top();
  // 	      vertices.pop();
  // 	      adjacent_vertices.clear();
  // 	      T.adjacent_vertices(u, std::back_inserter(adjacent_vertices));

  // 	      for(unsigned i = 0; i < adjacent_vertices.size(); i++)
  // 		if(v != adjacent_vertices[i] && 
  // 		   Compare_weighted_squared_radius_3()(v->point(), adjacent_vertices[i]->point(), 
  // 						       typename InputKernel::FT(0)) == CGAL::NEGATIVE &&
  // 		   v->info().neighbors.find(adjacent_vertices[i]->info().v) == v->info().neighbors.end())
  // 		  {
  // 		    v->info().neighbors.insert(adjacent_vertices[i]->info().v);
  // 		    vertices.push(adjacent_vertices[i]);
  // 		  }
  // 	    }//end while stack is not empty

  // 	  for(typename std::set<typename Medial_axis::Vertex_handle>::iterator
  // 		jt = v->info().neighbors.begin(); jt != v->info().neighbors.end(); jt++)
  // 	    {
  // 	      *out2 = std::make_pair(v->info().v, *jt);
  // 	      out2++;
  // 	    }//end fill container of edges
  // 	}//end iterate over all vertices
      
  //     return std::make_pair(out1, out2);
  //   }
  // };// end struct Collect_edges_of_intersection_graph


  struct Get_overlapping_spheres
  {

  private:

    Triangulation_of_arrangements m_T;

    std::map<typename Medial_axis::Vertex_handle, typename Triangulation_of_arrangements::Vertex_handle> m_vertices_map;

  public:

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

  public:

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
  					       typename InputKernel::FT(0)) == CGAL::NEGATIVE)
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
  						   typename InputKernel::FT(0)) == CGAL::NEGATIVE &&
  	       v->info().neighbors.find(adjacent_vertices[i]->info().v) == v->info().neighbors.end())
  	      {
  		v->info().neighbors.insert(adjacent_vertices[i]->info().v);
  		vertices.push(adjacent_vertices[i]);
  	      }
  	}//end while stack is not empty

      return std::copy(v->info().neighbors.begin(), v->info().neighbors.end(), out);
    }
  };//end Get_overlapping_spheres

  //Construction for the volume of an arrangement of spheres represented by medial-axis vertices.
  struct Get_volume
  {

    typedef typename Union_of_balls_volume_3::Output_kernel::FT  FT;

    FT operator()(typename Medial_axis::Vertex_handle v)const
    {
      std::list<typename InputKernel::Sphere_3> spheres;
      spheres.push_back(typename InputKernel::Sphere_3
    			(CGAL::Cartesian_converter<Medial_axis_kernel, InputKernel>()
    			 (v->get_maximal_sphere().center()),
    			 v->get_maximal_sphere().squared_radius()));
      Union_of_balls_volume_3 volume(spheres.begin(), spheres.end(), 0);
      return volume.volume();
    }

    template <class InputIterator>
    FT operator()(InputIterator begin, InputIterator end)const
    {
      std::list<typename InputKernel::Sphere_3> spheres;
      for(InputIterator it = begin; it != end; it++)
    	spheres.push_back(typename InputKernel::Sphere_3
    			  (CGAL::Cartesian_converter<Medial_axis_kernel, InputKernel>()
    			   ((*it)->get_maximal_sphere().center()),
    			   (*it)->get_maximal_sphere().squared_radius()));
      Union_of_balls_volume_3 volume(spheres.begin(), spheres.end(), 0);
      return volume.volume();
    }

  };// end struct Get_volume

  typedef TGreedySelection
  <typename Medial_axis::Vertex_handle, Get_volume,
   Get_overlapping_spheres>                                         Greedy_selection;

  //Outer cover

public:

  typedef SBL::GT::T_Union_of_balls_epsilon_mesh_3<Boundary>         Sampler;

  typedef T_Space_filling_model_coarse_graining_outer_cover<Alpha_complex>                     Outer_cover;

  //Interpolated cover

public:

  typedef T_Space_filling_model_coarse_graining_interpolated_cover<Alpha_complex> Interpolated_cover;

  //Statistics definitions

public:

  typedef SBL::GT::T_Betti_numbers_3<Alpha_complex>     Get_Betti_numbers;

  //Serialization

public:

  typedef SBL::GT::T_Weighted_alpha_complex_3_serialized_vertex<Alpha_complex> Serialized_vertex;
  
};//end struct T_Space_filling_model_coarse_graining_traits_for_spheres

#endif
