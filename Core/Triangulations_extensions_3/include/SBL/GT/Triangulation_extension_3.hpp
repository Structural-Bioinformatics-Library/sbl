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
#ifndef _SBL_GT_TRIANGULATION_EXTENSION_3_HPP_
#define _SBL_GT_TRIANGULATION_EXTENSION_3_HPP_

/** \file Triangulation_extension_3.hpp
   \brief Simple predicates and constructions for the CGAL 3D Triangulation.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : 

   \li boost/serialization
*/

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_UTILITY_
#define _STL_UTILITY_
#include <utility>
#endif

#ifndef _BOOST_SERIALIZATION_UTILITY_HPP_
#define _BOOST_SERIALIZATION_UTILITY_HPP_
#include <boost/serialization/utility.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#define _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#include <boost/serialization/split_member.hpp>
#endif

namespace SBL
{

  namespace GT
  {

    //List of classes
    template <class Triangulation3> 
    class T_Triangulation_extension_3_base;
    template <class Triangulation3, class TriangulationExtension3Base> 
    class T_Triangulation_extension_3;
    
    /**
       \addPackageComponent{Triangulations_extensions_3, T_Triangulation_extension_3_base,
       Defines simple predicates and constructions structure over a triangulation.,

       \details This base class is used for implementing all the
       structures that sould be in this extension. The main class
       inherits from this base class for using partial template
       specialization over a limited number of types (T_Vertex_handle_with_order)

       \tparam Triangulation3 A Model of the 3D Triangulation from the CGAL Library.
       }
     
    */
    template<class Triangulation3>
    class T_Triangulation_extension_3_base
    {
      
    public:

      typedef T_Triangulation_extension_3_base
      <Triangulation3>                             Self;
      
    public:

      //! \brief Representation of a vertex in the 3D Triangulation.
      //! \details More precisely, it is a pointer over a geometric and
      //! combinatorial data structure representing a point of the
      //! triangulation. The vertex is always associated to an incident
      //! tetrahedron of the triangulation.
      typedef typename Triangulation3::
      Vertex_handle                                Vertex_handle;

      //! \brief Representation of a cell in the 3D Triangulation.
      //! \details More precisely, it is a pointer over a geometric and
      //! combinatorial data structure representing a tetrahedron of the
      //! triangulation. The cell is always associated to thhe four
      //! vertices bounding the tetrahedron.
      typedef typename Triangulation3::
      Cell_handle                                  Cell_handle;

      //! \brief Representation of an edge in the 3D Triangulation.
      //! \details It is a triple (Cell_handle, int, int), where the two
      //! integers are the indices of its source and target vertices
      //! in the associated cell.
      typedef typename Triangulation3::
      Edge                                         Edge;

      //! \brief Representation of a facet in the 3D Triangulation.
      //! \details It is a pair (Cell_handle, int), where the cell is a
      //! coface of the facet and the integer is the index of the
      //! vertex of the associated cell not in the facet.
      typedef typename Triangulation3::
      Facet                                        Facet;

      class Canonical_edge;

      class Canonical_facet;

      class Get_other_two_edges;

      class Get_common_facet;

      class Is_coface;

      class Is_counter_clockwise_oriented;

      template <class IsLessVertex>
      class T_Vertex_handle_with_order;

      typedef T_Vertex_handle_with_order<std::less<typename Triangulation3::Vertex_handle> > Vertex_handle_with_order;

      //! @}

    };//end class T_Triangulation_extension_3_base
    
    /**
       \addPackageComponent{Triangulations_extensions_3,
     
       \class T_Triangulation_extension_3
     
       \brief Defines simple predicates and constructions structure over a triangulation.

       \tparam Triangulation3 A Model of the 3D Triangulation from the CGAL Library.
       }
     
    */
    template<class Triangulation3, 
	     class TriangulationExtension3Base = T_Triangulation_extension_3_base<Triangulation3> >
    class T_Triangulation_extension_3 : public TriangulationExtension3Base
    {
      
    public:

      typedef T_Triangulation_extension_3
      <Triangulation3>                             Self;

      typedef TriangulationExtension3Base          Base;
      
      typedef typename Base::template T_Vertex_handle_with_order<std::less<typename Triangulation3::Vertex_handle> > Vertex_handle_with_order;
      
      //! @}
      
    };//end class T_Triangulation_extension_3
    
    //Implementation


    //! \brief Canonical representation of an edge in the 3D Triangulation.
    //! \details It is a pair of vertices such that the first vertex
    //! compare less than the second one.
    template<class Triangulation3>
    class 
    T_Triangulation_extension_3_base<Triangulation3>::
    Canonical_edge
    {

      //! \name Attributes
      //! @{

    private:

      //! Source vertex, comparing less than the target vertex.
      Vertex_handle m_u;

      //! Target vertex, comparing more than the source vertex.
      Vertex_handle m_v;

      //! A cell bounding both vertices, for accessing CGAL representation of an edge.
      Cell_handle   m_c;

      //! \name Constructors
      //! @{

    public:

      //! Default constructor.
      inline Canonical_edge(void)
      {
      }

      //! Copy constructor.
      inline Canonical_edge(const Canonical_edge& other)
	: m_u(other.m_u),
	  m_v(other.m_v),
	  m_c(other.m_c)
      {
      }

      //! Constructor initializing with a CGAL edge.
      inline Canonical_edge(const Edge& e)
	: m_u(e.first->vertex(e.second)),
	  m_v(e.first->vertex(e.third)),
	  m_c(e.first)
      {
	if(this->m_u > this->m_v) 
	  std::swap(this->m_u, this->m_v);
      }

      //! @}
      //! \name Accessors
      //! @{

    public:

      //! Access to the smallest vertex.
      inline Vertex_handle get_first_vertex(void)const
      {
	return this->m_u;
      }

      //! Access to the largest vertex.
      inline Vertex_handle get_second_vertex(void)const
      {
	return this->m_v;
      }

      //! Access to a CGAL edge representation of this canonical edge.
      inline Edge get_edge(void)const
      {
	return Edge(this->m_c, this->m_c->index(this->m_u), this->m_c->index(this->m_v));
      }

      //! @}
      //! \name Comparators
      //! @{

    public:

      //! Less comparator between canonical edges (lexicographical order).
      inline friend bool operator<(const Canonical_edge& e_1, 
				   const Canonical_edge& e_2)
      {
	if(e_1.get_first_vertex() != e_2.get_first_vertex()) 
	  return e_1.get_first_vertex() < e_2.get_first_vertex();
	else
	  return e_1.get_second_vertex() < e_2.get_second_vertex();
      }

      //! Inequality comparator between canonical edges (at least one vertex is not in common).
      inline friend bool operator!=(const Canonical_edge& e_1, 
				    const Canonical_edge& e_2)
      {
	return (e_1.get_first_vertex() != e_2.get_first_vertex()) ||
	  (e_1.get_second_vertex() != e_2.get_second_vertex());
      }

      //! Equality comparator between canonical edges.
      inline friend bool operator==(const Canonical_edge& e_1, 
				    const Canonical_edge& e_2)
      {
	return !(e_1 != e_2);
      }

      //! @}

    };// class Canonical_edge

    //! \brief Canonical representation of a facet in the 3D Triangulation.
    //! \details It is the same as Facet, but if the facet has two
    //! cofaces, its associated coface is the one that compares the
    //! lesser.
    template<class Triangulation3>
    class 
    T_Triangulation_extension_3_base<Triangulation3>::
    Canonical_facet
    {

      //! \name Attributes
      //! @{

    private:

      //! The cell bounding the facet comparing lesser than the other one, if any.
      Cell_handle   m_c;

      //! Vertex of the bounding cell opposed to this facet.
      Vertex_handle m_u;

      //! \name Constructors
      //! @{

    public:

      //! Default constructor.
      inline Canonical_facet(void)
      {
      }

      //! Copy constructor.
      inline Canonical_facet(const Canonical_facet& other)
	: m_c(other.m_c),
	  m_u(other.m_u)
      {
      }

      //! \brief Constructor initializing with a CGAL facet.
      //! \details Note that we need the triangulation in order to know
      //! if there is an infinite bounding cell.
      inline Canonical_facet(const Facet& f, const Triangulation3& t)
	: m_c(f.first),
	  m_u(f.first->vertex(f.second))
	  
      {
	assert(!t.is_infinite(this->m_c) || !t.is_infinite(this->m_c->neighbor(f.second)));
	Cell_handle mirror = this->m_c->neighbor(f.second);
	if(t.is_infinite(this->m_c) || mirror < this->m_c) 
	  {
	    unsigned i = 0;
	    while(this->m_c->has_vertex(mirror->vertex(i)))
	      i++;

	    this->m_c = mirror;
	    this->m_u = mirror->vertex(i);
	  }
      }

      //! @}
      //! \name Accessors
      //! @{

    public:

      //! Access to the finite incident cell of this facet comparing the lowest.
      inline Cell_handle get_incident_cell(void)const
      {
	return this->m_c;
      }

      //! Access to the opposite vertex of the associated incident cell.
      inline Vertex_handle get_opposite_vertex(void)const
      {
	return this->m_u;
      }

      //! Access to a CGAL representation of the facet.
      inline Facet get_facet(void)const
      {
	return Facet(this->m_c, this->m_c->index(this->m_u));
      }

      //! @}
      //! \name Comparators
      //! @{

    public:

      //! Less comparator between canonical facets (cell comparison first, vertex second).
      inline friend bool operator<(const Canonical_facet& f_1, 
				   const Canonical_facet& f_2)
      {
	if(f_1.get_incident_cell() != f_2.get_incident_cell()) 
	  return f_1.get_incident_cell() < f_2.get_incident_cell();
	else
	  return f_1.get_opposite_vertex() < f_2.get_opposite_vertex();
      }

      //! Inequality comparator between canonical facets (different incident cells or opposite vertices).
      inline friend bool operator!=(const Canonical_facet& f_1, 
				    const Canonical_facet& f_2)
      {
	return (f_1.get_incident_cell() != f_2.get_incident_cell()) || 
	  (f_1.get_opposite_vertex() != f_2.get_opposite_vertex());
      }

      //! Equality comparator between canonical facets.
      inline friend bool operator==(const Canonical_facet& f_1, 
				    const Canonical_facet& f_2)
      {
	return !(f_1 != f_2);
      }

      //! @}

    };//end class Canonical_facet

    //! \brief Given an edge and a facet bounding it, return the two other edges of the facet.
    template<class Triangulation3>
    class 
    T_Triangulation_extension_3_base<Triangulation3>::
    Get_other_two_edges
    {

    public:

      //! \name Functors
      //! @{

      //! \brief Given a facet and one of its edge in a triangulation, return the two other edges of the facet.
      //! \param facet Input facet.
      //! \param edge_ref Input edge bounding facet.
      //! \param edge_1 First output edge.
      //! \param edge_2 Second output edge.
      //! \pre edge_ref bounds facet.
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

    };//end class Get_other_two_edges


    //! \brief Given two cells, return the common facet of the two cells.
    template<class Triangulation3>
    class 
    T_Triangulation_extension_3_base<Triangulation3>::
    Get_common_facet
    {

    public:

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

    };//end class Get_common_facet

    //! \brief Check that a simplex is the coface of a second simplex.
    template<class Triangulation3>
    class 
    T_Triangulation_extension_3_base<Triangulation3>::
    Is_coface
    {

    public:

      //! \name Functors
      //! @{

      //! \brief Checks that edge is a coface of vertex
      inline bool operator()(const Edge& edge, Vertex_handle vertex)const
      {
	Vertex_handle v_1 = edge.first->vertex(edge.second);
	Vertex_handle v_2 = edge.first->vertex(edge.third);
	
	return vertex == v_1 || vertex == v_2;
      }

      //! \brief Checks that facet is a coface of vertex.
      inline bool operator()(const Facet& facet, Vertex_handle vertex)const
      {
	Vertex_handle v_1 = facet.first->vertex((facet.second + 1) % 4);
	Vertex_handle v_2 = facet.first->vertex((facet.second + 2) % 4);
	Vertex_handle v_3 = facet.first->vertex((facet.second + 3) % 4);
	
	return vertex == v_1 || vertex == v_2 || vertex == v_3;
      }

      //! \brief Checks that facet is a coface of edge.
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

      //! \brief Checks that cell is a coface of vertex.
      inline bool operator()(Cell_handle cell, Vertex_handle vertex)const
      {
	return cell->has_vertex(vertex);
      }

      //! \brief Checks that cell is a coface of edge.
      inline bool operator()(Cell_handle cell, const Edge& edge)const
      {
	Vertex_handle v_1 = edge.first->vertex(edge.second);
	Vertex_handle v_2 = edge.first->vertex(edge.third);
	
	return cell->has_vertex(v_1) &&  cell->has_vertex(v_2);
      }

      //! \brief Checks that cell is a coface of facet.
      inline bool operator()(Cell_handle cell, const Facet& facet)const
      {
	Cell_handle cell_f = facet.first;
	
	return cell == cell_f || cell == cell_f->neighbor(facet.second);
      }

      //! @}

    };//end class Is_coface

    //! \brief Predicate checking that a facet of the 3D triangulation is counter-clockwise oriented.
    template<class Triangulation3>
    class 
    T_Triangulation_extension_3_base<Triangulation3>::
    Is_counter_clockwise_oriented
    {

      //! \name Functors
      //! @{

    public:

      //! \brief Checks that a facet of the 3D triangulation is counter-clockwise oriented.
      //! \details Note that the vertices of a cell of the 3D triangulation-complex are sorted such that all the cells have
      //! the same orientation: checking the order of vertices is
      //! sufficient for checking the orientation of a facet.
      //! \pre the cell (v_1, v_2, v_3, v_4) exists
      inline bool operator()(Vertex_handle v_1, 
			     Vertex_handle v_2,
			     Vertex_handle v_3,
			     Vertex_handle v_4,
			     const Triangulation3& T)const
      {
	Cell_handle c;
	int i, j, k, l;
	assert(T.is_cell(v_1, v_2, v_3, v_4, c, i, j, k, l));          
    T.is_cell(v_1, v_2, v_3, v_4, c, i, j, k, l);
          
	if(i < j && j < k)
	  return true;
	if(j < k && k < i)
	  return true;
	if(k < i && i < j)
	  return true;

	return false;
      }


      //! @}

    };//end class Is_counter_clockwise_oriented


    //! \brief Check that a simplex is the coface of a second simplex.
    template<class Triangulation3>
    template <class IsLessVertex>
    class 
    T_Triangulation_extension_3_base<Triangulation3>::
    T_Vertex_handle_with_order
    {

    private:

      Vertex_handle m_u;

      IsLessVertex  m_less;

    public:

      inline T_Vertex_handle_with_order(void)
      {
      }

      template <class VertexHandle>
      inline T_Vertex_handle_with_order(const VertexHandle& u)
	: m_u(u)
      {
      }

      inline T_Vertex_handle_with_order(const T_Vertex_handle_with_order<IsLessVertex>& other)
	: m_u(other.m_u)
      {
      }

      inline typename Triangulation3::Vertex_handle& operator*(void)
      {
	return this->m_u;
      }

      inline const typename Triangulation3::Vertex_handle& operator*(void)const
      {
	return this->m_u;
      }

      inline Vertex_handle& operator->(void)
      {
	return this->m_u;
      }

      inline const Vertex_handle& operator->(void)const
      {
	return this->m_u;
      }

      inline bool operator<(const T_Vertex_handle_with_order<IsLessVertex>& other)const
      {
	return this->m_less(this->m_u, other.m_u);
      }

      inline bool operator<=(const T_Vertex_handle_with_order<IsLessVertex>& other)const
      {
	return !(other < *this);
      }

      inline bool operator>(const T_Vertex_handle_with_order<IsLessVertex>& other)const
      {
	return other < *this;
      }

      inline bool operator>=(const T_Vertex_handle_with_order<IsLessVertex>& other)const
      {
	return  !(*this < other);
      }

      inline bool operator==(const T_Vertex_handle_with_order<IsLessVertex>& other)const
      {
	return  !(*this < other) && !(other < *this);
      }

      inline bool operator!=(const T_Vertex_handle_with_order<IsLessVertex>& other)const
      {
	return  (*this < other) || (other < *this);
      }

      //Aims to be moved in IO

      friend class access;
      
      template<class Archive> inline void save(Archive& ar, const unsigned version)const
      {
	boost::serialization::serialize(ar, *this->m_u, version);
      }
      
      template<class Archive> inline void load(Archive& ar, const unsigned version)
      {
	boost::serialization::serialize(ar, *this->m_u, version);
      }
            
      BOOST_SERIALIZATION_SPLIT_MEMBER();

    };//end class Vertex_handle_with_order

  }//end namespace GT

}//end namespace SBL

#endif
