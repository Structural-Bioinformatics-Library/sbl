#ifndef _GT_TRIANGULATION_TOOLBOX_HPP_
#define _GT_TRIANGULATION_TOOLBOX_HPP_

//! \file Triangulation_toolbox.hpp
//!
//! \brief Simple predicates and constructions for the CGAL triangulation.
//!
//! \details Component defining predicates and constructions on the
//! Triangulation concept from the CGAL library. Dependency level: 0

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

#ifndef _CGAL_WEIGHTED_POINT_H_
#define _CGAL_WEIGHTED_POINT_H_
#include <CGAL/Weighted_point.h>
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

namespace GT{

    //List of classes
    template <class Triangulation>  class T_Triangulation_toolbox;
    
    //! \class T_Triangulation_toolbox 
    //! \brief Defines simple predicates and constructions structure over a triangulation.
    //! \tparam _Triangulation A Model of the 3D Triangulation from the CGAL Library.
    template<class _Triangulation>
    class T_Triangulation_toolbox
    {

      //! \name Public Types
      //! @{
      
    public:

      //! \brief A Model of the 3D Triangulation from the CGAL Library.
      typedef _Triangulation                      Triangulation;

      //! \brief The class itself.
      typedef T_Triangulation_toolbox
      <Triangulation>                              Self;

      //! \brief Geometric Traits class associated to the triangulation.
      typedef typename Triangulation::Geom_traits  Geom_traits;

      //! \brief Geometric Traits class associated to the triangulation.
      typedef typename Geom_traits::Kernel         Kernel;

      //! \brief Number type used for representing the points.
      typedef typename Triangulation::FT           FT;

      //! \brief Representation of a point in 3D.
      typedef typename Kernel::Point_3             Point_3;

      //! \brief Representation of a point in 3D.
      typedef CGAL::Weighted_point<Point_3, FT>    Weighted_point;

      //! \brief Representation of a segment in 3D.
      typedef typename Kernel::Segment_3           Segment_3;

      //! \brief Representation of a vertex in the triangulation.
      typedef typename Triangulation::
      Vertex_handle                                Vertex_handle;

      //! \brief Representation of a cell in the triangulation.
      typedef typename Triangulation::
      Cell_handle                                  Cell_handle;

      //! \brief Representation of an edge in the triangulation.
      //! \details It is a triple (Cell_handle, int, int), where the two
      //! integers are the indices of its source and target vertices
      //! in the associated cell.
      typedef typename Triangulation::
      Edge                                         Edge;

      //! \brief Canonical representation of an edge in the triangulation.
      //! \details It is a pair of vertices such that the first vertex
      //! compare less than the second one.
      typedef std::pair
      <Vertex_handle, Vertex_handle>               Canonical_edge;

      //! \brief Representation of a facet in the triangulation.
      //! \details It is a pair (Cell_handle, int), where the cell is a
      //! coface of the facet and the integer is the index of the
      //! vertex of the associated cell not in the facet.
      typedef typename Triangulation::
      Facet                                        Facet;

      //! \brief Canonical representation of a facet in the triangulation.
      //! \details It is the same as Facet, but if the facet has two
      //! cofaces, its associated coface is the one that compares the
      //! lesser.
      typedef Facet                                Canonical_facet;

      //! @}
      //! \name Constructions
      //! @{

    public:

      //! \struct Get_weighted_point_from_sphere 
      //! \brief Convert a sphere to weighted point (usefull for inserting directly spheres in a regular triangulation).
      struct Get_weighted_point_from_sphere;

      //! \struct Get_canonical_edge 
      //! \brief Construct the canonical form of an edge of the triangulation.
      struct Get_canonical_edge;

      //! \struct Get_canonical_facet 
      //! \brief Construct the canonical form of a facet of the triangulation.
      struct Get_canonical_facet;

      //! \struct Get_other_two_edges 
      //! \brief Given an edge and a facet bounding it, return the two other edges of the facet.
      struct Get_other_two_edges;

      //! \struct Get_common_facet 
      //! \brief Given two cells, return the common facet of the two cells.
      struct Get_common_facet;

      //! \struct Get_dual_of_edge 
      //! \brief Given an edge, return its dual as a container of points.
      struct Get_dual_of_edge;

      //! \struct Get_area_of_dual_of_edge 
      //! \brief Given the dual of an edge, compute its area.
      struct Get_area_of_dual_of_edge;

      //! \struct Get_dual_of_facet 
      //! \brief Given a facet, return its dual as a segment.
      struct Get_dual_of_facet;

      //! \struct Get_squared_length_of_dual_of_facet 
      //! \brief Given a facet, return the length of its dual.
      struct Get_squared_length_of_dual_of_facet;

      //! @}
      //! \name Predicates
      //! @{

    public:

      //! \struct Is_coface 
      //! \brief Check that a simplex is tha coface of a second simplex.
      struct Is_coface;

      //! \struct Is_lower_edge 
      //! \brief Less comparator between two edges of the triangulation.
      struct Is_lower_edge;

      //! \struct Is_equal_edge 
      //! \brief Equality comparator between two edges of the triangulation.
      struct Is_equal_edge;

      //! \struct Is_lower_facet 
      //! \brief Less comparator between two facets of the triangulation.
      struct Is_lower_facet;

      //! \struct Is_equal_facet 
      //! \brief Equality comparator between two facets of the triangulation.
      struct Is_equal_facet;

      //! @}

    };//end class T_Triangulation_toolbox

    //Implementation

    template<class Triangulation>
    struct 
    T_Triangulation_toolbox<Triangulation>::
    Get_weighted_point_from_sphere
    {

      //! \name Public Types
      //! @{
      
    public:

      typedef Weighted_point        result_type;

      //! @}
      //! \name Functor
      //! @{
      
    public:

      template <class Sphere>
      result_type operator()(const Sphere& sphere)const
      {
	return result_type(sphere.center(), sphere.squared_radius());
      }

      //! @}

    };

    template<class Triangulation>
    struct 
    T_Triangulation_toolbox<Triangulation>::
    Get_canonical_edge
    {

      //! \name Functors
      //! @{

      //! \brief Given an edge of a triangulation, return the canonical form of this edge.
      //! \details The canonical form of an edge is the pair of
      //! vertices (source, target) such that the source is compared
      //! less than the target.
      inline Canonical_edge operator()(const Edge& edge)const
      {
	Vertex_handle u = edge.first->vertex(edge.second);
	Vertex_handle v = edge.first->vertex(edge.third);
	if(u > v) 
	  std::swap(u, v);
	return Canonical_edge(u, v);
      }

      //! @}

    };// struct Get_canonical_edge

    template<class Triangulation>
    struct 
    T_Triangulation_toolbox<Triangulation>::
    Get_canonical_facet
    {
      //! \name Attributes
      //! @{

    private:
      
      const Triangulation* m_t_ptr;

      //! @}
      //! \name Constructors
      //! @{

    public:

      Get_canonical_facet(const Triangulation& t)
	:m_t_ptr(&t)
      {
      }

      //! @}
      //! \name Functors
      //! @{

      //! \brief Given a facet of a triangulation, return the canonical form of this facet.
      //! \details The canonical form of a facet is the pair (cell,
      //! index) such that cell is a coface of the facet, and index is
      //! the index of the vertex of cell not in the facet. If two
      //! cells bound the facet, then the selected cell is the one
      //! that compares the lesser.
      inline Canonical_facet operator()(const Facet& facet)const
      {
	Cell_handle   cell   = facet.first;
	Cell_handle   mirror = cell->neighbor(facet.second);
	unsigned i = 0;
	while(cell->has_vertex(mirror->vertex(i)))
	  i++;

	if(this->m_t_ptr->is_infinite(cell)) 
	  return Facet(mirror, i);
	if(this->m_t_ptr->is_infinite(mirror)) 
	  return facet;

	if(cell > mirror)
	  return Facet(mirror, i);
	else
	  return facet;
      }

      //! @}

    };//end struct Get_canonical_facet

    template<class Triangulation>
    struct 
    T_Triangulation_toolbox<Triangulation>::
    Get_other_two_edges
    {

      //! \name Functors
      //! @{

      //! \brief Given a facet and one of its edge in a triangulation, return the two other edges of the facet.
      //! \pre edge_ref is a face of facet.
      inline void operator()(const Facet& facet, const Edge& edge_ref, 
			     Edge& edge_1, Edge& edge_2)const
      {
	assert(Is_coface()(facet, edge_ref));

	Cell_handle    cell = facet.first;
	Vertex_handle v_1 = edge_ref.first->vertex(edge_ref.second);
	Vertex_handle v_2 = edge_ref.first->vertex(edge_ref.third);

	//! \internal i_1 and i_2 are the indices of edge_ref in the
	//! cell, i_3 is the index of the third vertex of the facet,
	//! and i_4 is the index of the fourth vertex of the cell. i_3
	//! is computed with the following relationship: i_1 + i_2 +
	//! i_3 + i_4 = 6.
	unsigned i_1 = cell->index(v_1);
	unsigned i_2 = cell->index(v_2);
	unsigned i_4 = facet.second;
	unsigned i_3 = 6 - (i_1 + i_2 + i_4);
	  
	edge_1 = Edge(cell, i_1, i_3);
	edge_2 = Edge(cell, i_2, i_3);
      }

      //! @}

    };//end struct Get_other_two_edges


    template<class Triangulation>
    struct 
    T_Triangulation_toolbox<Triangulation>::
    Get_common_facet
    {

      //! \name Functors
      //! @{

      //! \brief Given two cells, return the common facet of the cells.
      //! \pre cell_1 and cell_2 are adjacents.
      inline Facet operator()(Cell_handle cell_1, Cell_handle cell_2)const
      {
	assert(cell_1->has_neighbor(cell_2));
	return Facet(cell_1, cell_1->index(cell_2));
      }

      //! @}

    };//end struct Get_common_facet

    template<class Triangulation>
    struct 
    T_Triangulation_toolbox<Triangulation>::
    Get_dual_of_edge
    {

      //! \name Private Types
      //! @{

    private:

      typedef typename Triangulation::Cell_circulator Cell_circulator;

      typedef CGAL::Projection_traits_xy_3
      <Kernel>                                     Polygon_traits;
      
      typedef CGAL::Polygon_2<Polygon_traits>      Polygon;

      //! @}
      //! \name Attributes
      //! @{

    private:

      const Triangulation* m_t_ptr;

      //! @}
      //! \name Constructors
      //! @{

    public:

      Get_dual_of_edge(const Triangulation& T)
	: m_t_ptr(&T)
      {
      }

      //! @}
      //! \name Functors
      //! @{

    public:

      template <typename OutputIterator>
      inline OutputIterator operator()(const Edge& edge, OutputIterator out)const
      {
	Cell_circulator it(edge);
	Cell_circulator end = it;
	it++;
	for(; it != end; it++)
	  {
	    *out = this->m_t_ptr->dual(it);
	    out++;
	  }
	
	return out;
      }

      inline Polygon operator()(const Edge& edge)const
      {
	Polygon P;
	(*this)(edge, std::back_inserter(P));
	return P;
      }

      //! @}

    };//end struct Get_dual_of_edge

    template<class Triangulation>
    struct 
    T_Triangulation_toolbox<Triangulation>::
    Get_area_of_dual_of_edge
    {

      //! \name Private Types
      //! @{
      
    private:

      typedef typename Kernel::Point_3             Point_3;

      typedef std::vector<Point_3>                 Point_vector;

      typedef CGAL::Projection_traits_xy_3
      <Kernel>                                     Polygon_traits;

      //! @}
      //! \name Attributes
      //! @{

    private:

      const Triangulation* m_t_ptr;

      //! @}
      //! \name Constructors
      //! @{

    public:

      Get_area_of_dual_of_edge(const Triangulation& T)
	: m_t_ptr(&T)
      {
      }

      //! @}
      //! \name Functors
      //! @{

    public:

      inline FT operator()(const Edge& edge)const
      {
	Point_vector face;
	Get_dual_of_edge(*this->m_t_ptr)(edge, std::back_inserter(face));
	return CGAL::abs(CGAL::polygon_area_2(face.begin(), face.end(), Polygon_traits()));

      }

      template <class InputIterator>
      inline FT operator()(InputIterator begin, InputIterator end)const
      {
	FT area = 0;
	for(InputIterator it = begin; it != end; it++)
	  area += (*this)(*it);
	return area;
      }

      //! @}

    };//end struct Get_area_of_dual_of_edge



    template<class Triangulation>
    struct 
    T_Triangulation_toolbox<Triangulation>::
    Get_dual_of_facet
    {

      //! \name Attributes
      //! @{

    private:

      const Triangulation* m_t_ptr;

      //! @}
      //! \name Constructors
      //! @{

    public:

      Get_dual_of_facet(const Triangulation& T)
	: m_t_ptr(&T)
      {
      }

      //! @}
      //! \name Functors
      //! @{

    public:

      inline Segment_3 operator()(const Facet& facet)const
      {
	Cell_handle c_1 = facet.first;
	Cell_handle c_2 = facet.first->neighbor(facet.second);
	return Segment_3(this->m_t_ptr->dual(c_1), this->m_t_ptr->dual(c_2));
      }

      //! @}

    };//end struct Get_dual_of_facet

    template<class Triangulation>
    struct 
    T_Triangulation_toolbox<Triangulation>::
    Get_squared_length_of_dual_of_facet
    {

      //! \name Private Types
      //! @{
      
    private:

      typedef typename Kernel::Point_3        Point_3;

      //! @}
      //! \name FunctorAttributes
      //! @{
      
    private:

      const Triangulation* m_t_ptr;

      //! @}
      //! \name Constructors
      //! @{
      
    public:

      Get_squared_length_of_dual_of_facet(const Triangulation& T)
	: m_t_ptr(&T)
      {
      }

      //! @}
      //! \name Functors
      //! @{

    public:

      inline FT operator()(const Facet& facet)const
      {
	return Get_dual_of_facet(*this->m_t_ptr)(facet).squared_length();
      }

      template <class NT>
      inline void operator()(const Facet& facet, NT& squared_length)const
      {
	squared_length = (*this->m_t_ptr)(facet).squared_length();
      }

      inline void operator()(const Facet& facet, double& squared_length)const
      {
	squared_length = CGAL::to_double(Get_dual_of_facet(*this->m_t_ptr)(facet).squared_length());
      }

      //! @}

    };//end struct Get_squared_length_of_dual_of_facet

    template<class Triangulation>
    struct 
    T_Triangulation_toolbox<Triangulation>::
    Is_coface
    {
      //! \name Functors
      //! @{

      //! \brief Given an edge and a vertex in a triangulation, checks that edge is a coface of vertex.
      inline bool operator()(const Edge& edge, const Vertex_handle& vertex)const
      {
	Vertex_handle v_1 = edge.first->vertex(edge.second);
	Vertex_handle v_2 = edge.first->vertex(edge.third);
	
	return vertex == v_1 || vertex == v_2;
      }

      //! \brief Given a facet and a vertex in a triangulation, checks that facet is a coface of vertex.
      inline bool operator()(const Facet& facet, const Vertex_handle& vertex)const
      {
	Vertex_handle v_1 = facet.first->vertex((facet.second + 1) % 4);
	Vertex_handle v_2 = facet.first->vertex((facet.second + 2) % 4);
	Vertex_handle v_3 = facet.first->vertex((facet.second + 3) % 4);
	
	return vertex == v_1 || vertex == v_2 || vertex == v_3;
      }

      //! \brief Given a facet and an edge in a triangulation, checks that facet is a coface of edge.
      inline bool operator()(const Facet& facet, const Edge& edge)const
      {
	Vertex_handle v_1 = edge.first->vertex(edge.second);
	Vertex_handle v_2 = edge.first->vertex(edge.third);

	Cell_handle cell = facet.first;

	int i_1, i_2;
	
	if(!cell->has_vertex(v_1, i_1)) return false;
	if(!cell->has_vertex(v_2, i_2)) return false;
	
	return i_1 != facet.second && i_2 != facet.second;
      }

      //! \brief Given a cell and a vertex in a triangulation, checks that cell is a coface of vertex.
      inline bool operator()(const Cell_handle& cell, const Vertex_handle& vertex)const
      {
	return cell->has_vertex(vertex);
      }

      //! \brief Given a cell and an edge in a triangulation, checks that cell is a coface of edge.
      inline bool operator()(const Cell_handle& cell, const Edge& edge)const
      {
	Vertex_handle v_1 = edge.first->vertex(edge.second);
	Vertex_handle v_2 = edge.first->vertex(edge.third);
	
	return cell->has_vertex(v_1) &&  cell->has_vertex(v_2);
      }

      //! \brief Given a cell and a facet in a triangulation, checks that cell is a coface of facet.
      inline bool operator()(const Cell_handle& cell, const Facet& facet)const
      {
	Cell_handle cell_f = facet.first;
	
	return cell == cell_f || cell == cell_f->neighbor(facet.second);
      }

      //! @}

    };//end struct Is_coface

    template<class Triangulation>
    struct 
    T_Triangulation_toolbox<Triangulation>::
    Is_lower_edge
    {

      //! \name Functors
      //! @{

      //! \brief Compare (less) two edges lexicographically regarding their canonical form.
      //! \details Note that the order is given by the natural order of Vertex_handle.
      inline bool operator()(const Canonical_edge& c_edge_1, 
			     const Canonical_edge& c_edge_2)const
      {
	if     (c_edge_1.first  < c_edge_2.first ) return true;
	else if(c_edge_2.first  < c_edge_1.first ) return false;
	else if(c_edge_1.second < c_edge_2.second) return true;
	else                                       return false;
      }

      //! \brief Compare (less) two edges lexicographically regarding their canonical form.
      //! \details Note that the order is given by the natural order of Vertex_handle.
      inline bool operator()(const Edge& edge_1, const Edge& edge_2)const
      {
	Canonical_edge c_edge_1 = Get_canonical_edge()(edge_1);
	Canonical_edge c_edge_2 = Get_canonical_edge()(edge_2);
	return (*this)(c_edge_1, c_edge_2);
      }

      //! @}

    };//end struct Is_lower_edge

    template<class Triangulation>
    struct 
    T_Triangulation_toolbox<Triangulation>::
    Is_equal_edge
    {

      //! \name Functors
      //! @{

      //! \brief Compare (equality) two edges lexicographically regarding their canonical form.
      //! \details Note that the order is given by the natural order of Vertex_handle.
      inline bool operator()(const Canonical_edge& c_edge_1, 
			     const Canonical_edge& c_edge_2)const
      {
	Is_lower_edge is_lower;
	return (not is_lower(c_edge_1, c_edge_2)) and (not is_lower(c_edge_2, c_edge_1));
      }

      //! \brief Compare (equality) two edges lexicographically regarding their canonical form.
      //! \details Note that the order is given by the natural order of Vertex_handle.
      inline bool operator()(const Edge& edge_1, const Edge& edge_2)const
      {
	Canonical_edge c_edge_1 = Get_canonical_edge()(edge_1);
	Canonical_edge c_edge_2 = Get_canonical_edge()(edge_2);
	return (*this)(c_edge_1, c_edge_2);
      }

      //! @}

    };//end struct Is_equal_edge

    template<class Triangulation>
    struct 
    T_Triangulation_toolbox<Triangulation>::
    Is_lower_facet
    {
      //! \name Attributes
      //! @{

    private:
      
      const Triangulation* m_t_ptr;

      //! @}
      //! \name Constructors
      //! @{

    public:

      Is_lower_facet(const Triangulation& t)
	:m_t_ptr(&t)
      {
      }

      //! @}
      //! \name Functors
      //! @{

    public:

      //! \brief Compare (less) two facets lexicographically regarding their canonical form.
      //! \details Note that the order is given by the natural order of Cell_handle and Vertex_handle.
      inline bool operator()(const Canonical_facet& c_facet_1,
			     const Canonical_facet& c_facet_2)const
      {	
	if      (c_facet_1.first  < c_facet_2.first ) return true;
	else if (c_facet_2.first  < c_facet_1.first ) return false;
	else if (c_facet_1.second < c_facet_2.second) return true;
	else                                          return false;
      }

      //! @}

    };//end struct Is_lower_facet

    template<class Triangulation>
    struct 
    T_Triangulation_toolbox<Triangulation>::
    Is_equal_facet
    {
      //! \name Attributes
      //! @{

    private:
      
      const Triangulation* m_t_ptr;

      //! @}
      //! \name Constructors
      //! @{

    public:

      Is_equal_facet(const Triangulation& t)
	:m_t_ptr(&t)
      {
      }

      //! @}
      //! \name Functors
      //! @{

      //! \brief Compare (equality) two facets lexicographically regarding their canonical form.
      //! \details Note that the order is given by the natural order of Cell_handle and Vertex_handle.
      inline bool operator()(const Canonical_facet& c_facet_1, 
			     const Canonical_facet& c_facet_2)const
      {
	Is_lower_facet is_lower(*this->m_t_ptr);
	return (!is_lower(c_facet_1, c_facet_2)) && (!is_lower(c_facet_2, c_facet_1));
      }

      //! @}

    };//end struct Is_equal_facet

};//end namespace GT

#endif
