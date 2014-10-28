// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SBL_GT_DELAUNAY_TRIANGULATION_EXTENSION_3_HPP_
#define _SBL_GT_DELAUNAY_TRIANGULATION_EXTENSION_3_HPP_

/** \file Delaunay_triangulation_extension_3.hpp
   \brief Simple predicates and constructions for the 3D Delaunay triangulation.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> :
   
   \li SBL/GT/Triangulation_extension_3.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL
*/

//note: We have to include CGAL/Cartesian.h for polygon file dependencies,
//but we do not use it.
#ifndef _CGAL_CARTESIAN_H_
#define _CGAL_CARTESIAN_H_
#include <CGAL/Cartesian.h>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_UTILITY_
#define _STL_UTILITY_
#include <utility>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _CGAL_POLYGON_2_H_
#define _CGAL_POLYGON_2_H_
#include <CGAL/Polygon_2.h>
#endif

#ifndef _CGAL_POLYGON_2_H_
#define _CGAL_POLYGON_2_H_
#include <CGAL/Polygon_2.h>
#endif

#ifndef _CGAL_POLYGON_2_ALGORITHMS_H_
#define _CGAL_POLYGON_2_ALGORITHMS_H_
#include <CGAL/Polygon_2_algorithms.h>
#endif

#ifndef _CGAL_PROJECTION_TRAITS_XY_3_H_
#define _CGAL_PROJECTION_TRAITS_XY_3_H_
#include <CGAL/Projection_traits_xy_3.h>
#endif

#ifndef _SBL_GT_TRIANGULATION_EXTENSION_3_HPP_
#include <SBL/GT/Triangulation_extension_3.hpp>
#endif

namespace SBL
{

  namespace GT
  {

    //List of classes
    template <class DelaunayTriangulation3>  class T_Delaunay_triangulation_extension_3;
    
    /**
       \addPackageComponent{Triangulations_extensions_3,
    
       \class T_Delaunay_triangulation_extension_3
     
       \brief Defines simple predicates and constructions structure over a triangulation.

       \tparam DelaunayTriangulation3 A Model of the 3D Triangulation from the CGAL Library.
       }
     
    */
    template<class DelaunayTriangulation3>
    class T_Delaunay_triangulation_extension_3
      : public T_Triangulation_extension_3<DelaunayTriangulation3>
    {
      
    public:

      typedef T_Delaunay_triangulation_extension_3
      <DelaunayTriangulation3>                               Self;

      typedef T_Triangulation_extension_3
      <DelaunayTriangulation3>                               Base;

      //! \internal
      //! \name Public Types
      //! @{
      
    public:

      //! \internal
      //! Geometric Traits class associated to the 3D Delaunay triangulation.
      typedef typename DelaunayTriangulation3::Geom_traits   Geom_traits;

      //! \internal
      //! Geometric Kernel of the 3D Delaunay triangulation.
      typedef typename Geom_traits::Kernel                   Kernel;

      //! \internal
      //! Representation of a 3D point.
      typedef typename Kernel::Point_3                       Point_3;

      //! @}
      //! \name Public Types
      //! @{
      
    public:

      //! Number type used for representing the 3D points.
      typedef typename Kernel::FT                            FT;

      //! Representation of a 3D segment.
      typedef typename Kernel::Segment_3                     Segment_3;

      //! \copydoc T_Triangulation_extension_3_base::Vertex_handle
      typedef typename DelaunayTriangulation3::Vertex_handle Vertex_handle;

      //! \copydoc T_Triangulation_extension_3_base::Cell_handle
      typedef typename DelaunayTriangulation3::
      Cell_handle                                             Cell_handle;

      //! \copydoc T_Triangulation_extension_3_base::Edge
      typedef typename DelaunayTriangulation3::Edge           Edge;

      //! \copydoc T_Triangulation_extension_3_base::Facet
      typedef typename DelaunayTriangulation3::Facet          Facet;

      //! @}
      //! \name Dual Statistics
      //! @{

    public:

      class Get_dual_of_edge;

      class Get_area_of_dual_of_edge;

      class Get_dual_of_facet;

      class Get_squared_length_of_dual_of_facet;

      //! @}
      //! \name Inheritence
      //! @{

    public:

      //! \copydoc T_Triangulation_extension_3_base::Canonical_edge
      typedef typename Base::Canonical_edge      Canonical_edge;

      //! \copydoc T_Triangulation_extension_3_base::Canonical_facet
      typedef typename Base::Canonical_facet     Canonical_facet;

      //! \copydoc T_Triangulation_extension_3_base::Get_other_two_edges
      typedef typename Base::Get_other_two_edges Get_other_two_edges;

      //! \copydoc T_Triangulation_extension_3_base::Get_common_facet 
      typedef typename Base::Get_common_facet    Get_common_facet;

      //! \copydoc T_Triangulation_extension_3_base::Is_coface
      typedef typename Base::Is_coface           Is_coface;

      //! \copydoc T_Triangulation_extension_3_base::Is_counter_clockwise_oriented
      typedef typename Base::Is_counter_clockwise_oriented           Is_counter_clockwise_oriented;

      //! @}

    };//end class T_Delaunay_triangulation_extension_3

    //Implementation

    //! \brief Given an edge, return its dual as a container of points.
    //! \details It iterates over all the cells bounding the edge and
    //! store the dual vertex in a container. If there is an infinite
    //! cell, its dual is not recorded and the is_infinite input parameter
    //! is set to true.
    template<class DelaunayTriangulation3>
    class 
    T_Delaunay_triangulation_extension_3<DelaunayTriangulation3>::
    Get_dual_of_edge
    {

      //! \name Private Types
      //! @{

    private:

      //! Iterator over the cells bounding an edge.
      typedef typename DelaunayTriangulation3::Cell_circulator Cell_circulator;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Pointer to the 3D Delaunay triangulation containing the edge.
      const DelaunayTriangulation3* m_t_ptr;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! The functor has to be constructed with a given 3D Delaunay triangulation.
      inline Get_dual_of_edge(const DelaunayTriangulation3& T)
	: m_t_ptr(&T)
      {
      }

      //! @}
      //! \name Functors
      //! @{

    public:

      //! \brief Given an edge, return its dual as a container of points.
      //! \details It iterates over all the cells bounding the edge and
      //! store the dual vertex in a container. If there is an infinite
      //! cell, its dual is not recorded and the is_infinite input
      //! parameter is set to true.
      //! \tparam OutputIterator Output iterator over a container of points.
      //! \param edge The input edge for which we want the dual.
      //! \param is_infinite Output tag checking that the dual is infinite.
      //! \param out Output iterator over a container of points.   template \<typename OutputIterator\>
      template <class OutputIterator>
      inline OutputIterator operator()(const Edge& edge, bool& is_infinite, OutputIterator out)const
      {
	Cell_circulator it = this->m_t_ptr->incident_cells(edge);
	Cell_circulator end = it;
	Cell_circulator begin = end;
	begin++;
	if(begin == end)
	  {
	    is_infinite = true;
	    return out;
	  }
	is_infinite = false;
	do
	  {
	    if(this->m_t_ptr->is_infinite(it))
	      {
		is_infinite = true;	      
		it++;
		continue;
	      }
	    *out = this->m_t_ptr->dual(it);
	    out++;
	    it++;
	  }
	while(it != end);
      
	return out;
      }
    
      //! @}
    
    };//end class Get_dual_of_edge

    //! \brief Given the dual of an edge, compute its area.
    //! \details It uses the Get_dual_of_edge fucntor for storing the
    //! dual of the input edge as a polygon, and then compute the area
    //! of the polygon. If the polygon is infinite, the infinite value
    //! (or a maximal value if no infinite value exists) is returned.
    template<class DelaunayTriangulation3>
    class 
    T_Delaunay_triangulation_extension_3<DelaunayTriangulation3>::
    Get_area_of_dual_of_edge
    {

      //! \name Private Types
      //! @{
      
    private:

      //! Container of points representing the dual of an edge as a polygon.
      typedef std::vector<Point_3>                 Point_vector;

      //! Traits class allowing to use 2D polygon algorithms in 3D.
      typedef CGAL::Projection_traits_xy_3
      <Kernel>                                     Polygon_traits;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Pointer to the 3D Delaunay triangulation containing the edge.
      const DelaunayTriangulation3* m_t_ptr;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! The functor has to be constructed with a given 3D Delaunay triangulation.
      inline Get_area_of_dual_of_edge(const DelaunayTriangulation3& T)
	: m_t_ptr(&T)
      {
      }

      //! @}
      //! \name Functors
      //! @{

    public:

      //! \brief Given the dual of an edge, compute its area.
      //! \details It uses the Get_dual_of_edge fucntor for storing the
      //! dual of the input edge as a polygon, and then compute the area
      //! of the polygon. If the polygon is infinite, the infinite value
      //! (or a maximal value if no infinite value exists) is returned.
      //! \param edge The input edge for which we want the area of its dual.
      inline FT operator()(const Edge& edge)const
      {
	Point_vector face;
	bool is_infinite;
	Get_dual_of_edge(*this->m_t_ptr)(edge, is_infinite, std::back_inserter(face));
	if(is_infinite)
	  {
	    if(std::numeric_limits<FT>::has_infinity)
	      return std::numeric_limits<FT>::infinity();
	    else
	      return std::numeric_limits<double>::max();
	  }

	return CGAL::abs(CGAL::polygon_area_2(face.begin(), face.end(), Polygon_traits()));

      }

      //! \brief Compute the cumulated area of the duals of all edges in between [begin, end).
      //! \details It uses the first functor for computing the area of the dual of each edge. 
      //! \pre No edge has an infinite dual.
      template <class InputIterator>
      inline FT operator()(InputIterator begin, InputIterator end)const
      {
	FT area = 0;
	for(InputIterator it = begin; it != end; it++)
	  {
	    assert(!this->m_t_ptr->is_infinite(*begin));
	    area += (*this)(*it);
	  }
	return area;
      }

      //! @}

    };//end class Get_area_of_dual_of_edge



    //! \brief Given a facet, return its dual as a segment.
    //! \details It requires that the dual segment is finite.
    template<class DelaunayTriangulation3>
    class 
    T_Delaunay_triangulation_extension_3<DelaunayTriangulation3>::
    Get_dual_of_facet
    {

    public:

      struct Dual_type
      {
	typename DelaunayTriangulation3::Geom_traits::Ray_3     ray;
	typename DelaunayTriangulation3::Geom_traits::Segment_3 segment;
      };

      //! \name Attributes
      //! @{

    private:

      //! Pointer to the 3D Delaunay triangulation containing the facet.
      const DelaunayTriangulation3* m_t_ptr;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! The functor has to be constructed with a given 3D Delaunay triangulation.
      inline Get_dual_of_facet(const DelaunayTriangulation3& T)
	: m_t_ptr(&T)
      {
      }

      //! @}
      //! \name Functors
      //! @{

    public:

      //! \brief Given a facet, return its dual as a segment.
      //! \pre Cells bounding the input facet are finite.
      inline Segment_3 operator()(const Facet& facet)const
      {
	assert(!this->m_t_ptr->is_infinite(facet.first) &&
	       !this->m_t_ptr->is_infinite(facet.first->neighbor(facet.second)));
	Cell_handle c_1 = facet.first;
	Cell_handle c_2 = facet.first->neighbor(facet.second);
	return Segment_3(this->m_t_ptr->dual(c_1), this->m_t_ptr->dual(c_2));
      }

      //! \brief Given a facet, return its dual as a segment.
      //! \pre Cells bounding the input facet are finite.
      inline Dual_type operator()(const Facet& facet, bool& is_infinite)const
      {
	assert(!this->m_t_ptr->is_infinite(facet.first) ||
	       !this->m_t_ptr->is_infinite(facet.first->neighbor(facet.second)));
	Cell_handle c_1 = facet.first;
	Cell_handle c_2 = facet.first->neighbor(facet.second);
	CGAL::Object O = this->m_t_ptr->dual(facet);
	Dual_type D;
	is_infinite = !CGAL::assign(D.segment, O);
	if(is_infinite)
	  CGAL::assign(D.ray, O);
	return D;
      }

      //! @}

    };//end class Get_dual_of_facet

    //! \brief Given a facet, return the squared length of its dual segment.
    //! \details It uses the Get_dual_of_facet functor for storing the
    //! dual as a segment, and then computes its length.
    template<class DelaunayTriangulation3>
    class 
    T_Delaunay_triangulation_extension_3<DelaunayTriangulation3>::
    Get_squared_length_of_dual_of_facet
    {

      //! \name Private Types
      //! @{
      
    private:

      //! Representation of a 3D point bounding the dual segment.
      typedef typename Kernel::Point_3        Point_3;

      //! @}
      //! \name Attributes
      //! @{
      
    private:

      //! Pointer to the 3D Delaunay triangulation containing the edge.
      const DelaunayTriangulation3* m_t_ptr;

      //! @}
      //! \name Constructors
      //! @{
      
    public:

      //! The functor has to be constructed with a given 3D Delaunay triangulation.
      inline Get_squared_length_of_dual_of_facet(const DelaunayTriangulation3& T)
	: m_t_ptr(&T)
      {
      }

      //! @}
      //! \name Functors
      //! @{

    public:

      //! \brief Return the squared length of the dual segment of the input facet.
      //! \details If the dual is infinite, it returns
      //! instead the infinite value (or a maximal value if no infinite
      //! value exists).
      inline FT operator()(const Facet& facet)const
      {
	if(this->m_t_ptr->is_infinite(facet.first) ||
	   this->m_t_ptr->is_infinite(facet.first->neighbor(facet.second)))
	  if(std::numeric_limits<FT>::has_infinity)
	    return std::numeric_limits<FT>::infinity();
	  else
	    return std::numeric_limits<double>::max();
	else
	  return Get_dual_of_facet(*this->m_t_ptr)(facet).squared_length();
      }

      //! \brief Same as previous, but allows different number types.
      template <class NT>
      inline void operator()(const Facet& facet, NT& squared_length)const
      {
	if(this->m_t_ptr->is_infinite(facet.first) ||
	   this->m_t_ptr->is_infinite(facet.first->neighbor(facet.second)))
	  if(std::numeric_limits<FT>::has_infinity)
	    squared_length =  std::numeric_limits<FT>::infinity();
	  else
	    squared_length = std::numeric_limits<double>::max();
	else
	  squared_length = Get_dual_of_facet(*this->m_t_ptr)(facet).squared_length();
      }

      //! \brief Specializes the last functor for double number types.
      inline void operator()(const Facet& facet, double& squared_length)const
      {
	if(this->m_t_ptr->is_infinite(facet.first) ||
	   this->m_t_ptr->is_infinite(facet.first->neighbor(facet.second)))
	  if(std::numeric_limits<double>::has_infinity)
	    squared_length =  std::numeric_limits<double>::infinity();
	  else
	    squared_length = std::numeric_limits<double>::max();
	else
	  squared_length = Get_dual_of_facet(*this->m_t_ptr)(facet).squared_length();
      }

      //! @}

    };//end class Get_squared_length_of_dual_of_facet

  }//end namespace GT

}//end namespace SBL

#endif
