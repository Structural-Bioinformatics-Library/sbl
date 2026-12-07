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
#ifndef _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_HPP_
#define _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_HPP_

/**
   \file Directed_acyclic_graph.hpp
   \brief Generic representation of a directed acyclic graph.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : 

   \li boost/iterator

   \li boost/graph
*/

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_SSTREAM_
#define _STL_SSTREAM_
#include <sstream>
#endif

#ifndef BOOST_NO_HASH
#define BOOST_NO_HASH
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#define _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#include <boost/iterator/transform_iterator.hpp>
#endif

#ifndef _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#define _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#include <boost/iterator/filter_iterator.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#define _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#include <boost/graph/adj_list_serialize.hpp>
#endif

namespace SBL
{

  namespace CADS
  {

    //List of classes
    class Directed_acyclic_graph_default_property;
    template <class VertexProperty, class EdgeProperty> class  T_Directed_acyclic_graph;

    /**
       \sbl_add_package_internal_class{Directed_acyclic_graph,
     
       \class Directed_acyclic_graph_default_property
     
       \brief Default data structure containing information associated to an edge or a vertex of a directed acyclic graph.

       \details It defines a default operator << that does not print anything in the output stream.
       }
    */
    class Directed_acyclic_graph_default_property : public boost::no_property
    {

      //This class is serializable
      friend class boost::serialization::access;

    public:

      typedef Directed_acyclic_graph_default_property Self;

      //! \name Default Output
      //! @{

    public:

      //! Print nothing into a stream.
      template <class OutputStream>
      friend inline OutputStream& operator<<(OutputStream& out, const Self& S)
      {
	return out;
      }

    };//end class Directed_acyclic_graph_default_property
 
    /**
       \sbl_add_package_main_class{Directed_acyclic_graph, T_Directed_acyclic_graph,
       Generic representation of a directed acyclic graph.,

       \details It implements a bidirectional adjacency_list from the
       Boost Graph Library that uses lists for storing the vertices and
       the out-going edges. The T_Directed_acyclic_graph class provides:

       \li manipulators for the vertices\,

       \li manipulators for the edges\,

       \li manipulators for the children or parents of given vertices\,

       \li manipulators for the minimal and maximal elements\,

       \li constructions for partially ordered set\,

       \li subgraphs manipulators.

       \tparam VertexProperty Information attached to the vertices (default is Directed_acyclic_graph_default_property).

       \tparam EdgeProperty Information attached to the edges (default is Directed_acyclic_graph_default_property).
       }
    */
    template <class VertexProperty = Directed_acyclic_graph_default_property,
	      class EdgeProperty = Directed_acyclic_graph_default_property>
    class T_Directed_acyclic_graph
    {

      //This class is serializable
      friend class boost::serialization::access;

      //Types

    public:

      typedef T_Directed_acyclic_graph<VertexProperty, EdgeProperty> Self;

      //! \brief Orientation of the edges in the Directed Acyclic Graph.
      //! \details Options are:
      //! \li MAXIMAL_ROOT_ORIENTATION : the roots are the maximal elements of the  Directed Acyclic Graph.
      //! \li MINIMAL_ROOT_ORIENTATION : the roots are the minimal elements of the  Directed Acyclic Graph.
      enum Orientation_type 
	{
	  MAXIMAL_ROOT_ORIENTATION,
	  MINIMAL_ROOT_ORIENTATION
	};

      //! \brief Representation of the Directed Acyclic Graph as a adjacency_list of the Boost Graph Library.
      //! \details Note that the containers for vertices and out edges are both lists for supoprting the removal.
      typedef boost::adjacency_list<boost::listS, 
				    boost::listS, 
				    boost::bidirectionalS, 
				    VertexProperty,
				    EdgeProperty>                    Graph;

    private:

      //! Traits class of the Directed Acyclic Graph.
      typedef typename boost::graph_traits<Graph>                    Graph_traits;

    public:

      //! Representation of a Vertex of the Directed Acyclic Graph.
      typedef typename Graph_traits::vertex_descriptor               Vertex;

      //! Representation of an Edge of the Directed Acyclic Graph.
      typedef typename Graph_traits::edge_descriptor                 Edge;

    private:
 
      //! Functor accessing the target of an Edge.
      class Get_child_from_edge;

      //! Functor accessing the source of an Edge.
      class Get_parent_from_edge;

      //! Functor checking that a Vertex corresponds to a maximal element of the corresponding partially ordered set.
      class Is_maximal_element;

      //! Functor checking that a Vertex corresponds to a minimal element of the corresponding partially ordered set.
      class Is_minimal_element;

    public:

      //! Iterator over all the vertices of the Directed Acyclic Graph.
      typedef typename Graph_traits::vertex_iterator                 Vertices_iterator;
 
      //! Iterator over all the edges of the Directed Acyclic Graph.
      typedef typename Graph_traits::edge_iterator                   Edges_iterator;

    private:

      //! Iterator over all the in-going edges incident to a given Vertex.
      typedef typename Graph_traits::in_edge_iterator                In_edges_iterator;

      //! Iterator over all the out-going edges incident to a given Vertex.
      typedef typename Graph_traits::out_edge_iterator               Out_edges_iterator;

    public:

      //! Iterator over all the parents of a given Vertex.
      typedef typename boost::transform_iterator
      <Get_parent_from_edge,
       In_edges_iterator>                                            Parents_iterator;

      //! Iterator over all the children of a given Vertex.
      typedef typename boost::transform_iterator
      <Get_child_from_edge,
       Out_edges_iterator>                                           Children_iterator;

      //! \brief Iterator over the vertices of the Directed Acyclic Graph that are maximal elements of the corresponding partially ordered set.
      typedef typename boost::filter_iterator
      <Is_maximal_element, Vertices_iterator>                         Maximal_elements_iterator;

      //! \brief Iterator over the vertices of the Directed Acyclic Graph that are minimal elements of the corresponding partially ordered set.
      typedef typename boost::filter_iterator
      <Is_minimal_element, Vertices_iterator>                         Minimal_elements_iterator;

      //! \name Attributes
      //! @{

    private:

      //! The Directed Acyclic Graph itself.
      Graph                m_graph;

      //! Accessor to the target of an Edge.
      Get_child_from_edge m_get_child;

      //! Accessor to the source of an Edge.
      Get_parent_from_edge m_get_parent;

      //! Functor checking that an element of a poset if maximal.
      Is_maximal_element   m_is_maximal_element;

      //! Functor checking that an element of a poset if minimal.
      Is_minimal_element   m_is_minimal_element;

      //! Tag defining the orientation of the edges: maximal elements are roots or leaves of the graph.
      Orientation_type     m_orientation;

      //! @}
      //! \name Constructors 
      //! @{


    public:

      //! \brief Default constructor creating an empty Directed Acyclic Graph.
      //! \param orientation defines the orientation of the edges.
      inline T_Directed_acyclic_graph(Orientation_type orientation = MAXIMAL_ROOT_ORIENTATION);
    
      //! @}
      //! \name Graph
      //! @{

    public:

      //! Const Access to the BGL graph.
      inline const Graph& get_graph(void)const;

      //! Acces to the BGL graph
      inline Graph& get_graph(void);

      inline void clear(void);
    
      //! @}
      //! \name Vertices
      //! @{

    public:

      //! Access to the number of vertices in the graph.
      inline unsigned get_number_of_vertices(void)const;

      //! Access to the property associated to a vertex.
      inline VertexProperty& operator[](Vertex v);

      //! Const access to the property associated to a vertex.
      inline const VertexProperty& operator[](Vertex v)const;

      //Queries

    public:

      //! Check that the graph has no vertex.
      inline bool is_empty(void)const;

      //! \brief Find all the vertices in the graph having a property that compares equal to the input data.
      //! \param data Data to be compared with the properties of the vertices.
      //! \param out Output iterator over a container of vertices.
      //! \param compare Comparator between the data and the properties of vertices.
      template<class Comparator, class DataType, class OutputIterator>
      inline OutputIterator find_vertices_compared_to_data(const DataType& data, OutputIterator out,
							   const Comparator& compare = Comparator())const;

      //! \brief Find the first vertex in the graph having a property that compares equal to the input data.
      //! \details Note that there is no order on the vertices, so if
      //! there are several vertices having properties comparing equal
      //! to the input data, only an arbitrary one is found.
      //! \param data Data to be compared with the properties of the vertices.
      //! \param v Vertex with a property that compares equal to data, if any.
      //! \param compare Comparator between the data and the properties of vertices.
      //! \return true iff a vertex was found.
      template<class Comparator, class DataType>
      inline bool find_first_vertex_compared_to_data(const DataType& data, Vertex& v,
						     const Comparator& compare = Comparator())const;

      //Modifiers

    public:

      //! Add a vertex with no property to the graph.
      inline Vertex add_vertex(void);
  
      //! Add a vertex with the property p to the graph.
      inline Vertex add_vertex(const VertexProperty& p);

      //! \brief Remove the vertex v from the graph.
      //! \pre There is no incident edge to v.
      inline void remove_vertex(Vertex v);

      //Traversals
    
    public:

      //! Starts the set of vertices of the graph.
      inline Vertices_iterator vertices_begin(void)const;

      //! Ends the set of vertices of the graph.
      inline Vertices_iterator vertices_end(void)const;
    
      //! @}
      //! \name Edges
      //! @{

      //Accessors

    public:

      //! Access to the number of edges in the graph.
      inline unsigned get_number_of_edges(void)const;

      //! Access to the Edge u -> v.
      //! \pre u is a parent of v.
      inline Edge get_edge(Vertex u, Vertex v)const;

      //! Access to the property attached to e.
      inline EdgeProperty& operator[](Edge e);

      //! Const access to the property attached to e.
      inline const EdgeProperty& operator[](Edge e)const;

      //Modifiers

    public:

      //! \brief Add an edge from u to v, with no property.
      //! \pre The edge (u,v) does not exist.
      //! \pre Adding the edge (u,v) do not make any cycle in the graph.
      inline Edge add_edge(Vertex u, Vertex v);

      //! \brief Add an edge from u to v, with the property p.
      //! \pre The edge (u,v) does not exist.
      //! \pre Adding the edge (u,v) do not make any cycle in the graph.
      inline Edge add_edge(Vertex u, Vertex v, const EdgeProperty& p);

      //! Remove all edges incident to v.
      inline void clear_vertex(Vertex v);

      //! Remove the edge from u to v.
      inline void remove_edge(Vertex u, Vertex v);

      //! \brief Remove the edge e from the graph
      inline void remove_edge(Edge e);

      //Traversals

    public:
  
      //! Starts the set of edges.
      inline Edges_iterator edges_begin()const;

      //! Ends the set of edges.
      inline Edges_iterator edges_end()const;
    
      //! @}
      //! \name Parent / Child
      //! @{

      //Accessors

    public:

      //! Access to the number of parents of v.
      inline unsigned get_number_of_parents(Vertex v)const;

      //! Access to the number of children of v.
      inline unsigned get_number_of_children(Vertex v)const;

      //! Access to the source of e.
      inline Vertex get_parent(Edge e)const;

      //! Access to the target of e.
      inline Vertex get_child(Edge e)const;

      //Queries

    public:

      //! Check that u is a parent of v.
      inline bool is_parent(Vertex u, Vertex v)const;

      //! Check that u is an ancestor of v.
      inline bool is_ancestor(Vertex u, Vertex v)const;

      //Modifiers

    public:

      //! Remove all out-going edges incident to v.
      inline void clear_children(Vertex v);

      //! Remove all in-going edges incident to v.
      inline void clear_parents(Vertex v);

      //Traversals

    public:

      //! Starts the set of children of v.
      inline Children_iterator children_begin(Vertex v)const;

      //! Ends the set of children of v.
      inline Children_iterator children_end(Vertex v)const;

      //! Starts the set of parents of v.
      inline Parents_iterator parents_begin(Vertex v)const;

      //! Ends the set of parents of v.
      inline Parents_iterator parents_end(Vertex v)const;
    
      //! @}
      //! \name Minimal / Maximal Elements
      //! @{

      //Accessors

    private:

      //! Access to the set of minimal elements lower or equal to v.
      template <class OutputIterator>
      inline OutputIterator get_minimal_elements_lower_or_equal(Vertex v, OutputIterator out)const;

      //! Access to the set of maximal elements greater or equal to v.
      template <class OutputIterator>
      inline OutputIterator get_maximal_elements_greater_or_equal(Vertex v, OutputIterator out)const;

    public:

      //! Access to the set of minimal elements lower or equal to v.
      template <class OutputIterator>
      inline OutputIterator get_minimal_elements_from(Vertex v, OutputIterator out)const;

      //! Access to the set of maximal elements greater or equal to v.
      /* xfc-april-2025
      template <class OutputIterator>
      inline OutputIterator get_maximal_elements_from(Vertex v, OutputIterator out)const;
      */
      //Queries

    public:

      //! Return the orientation of the DAG.
      inline const Orientation_type& get_orientation(void)const;

      //! Return a reference to the orientation of the DAG.
      inline Orientation_type& get_orientation(void);

      //! Check that maximal elements are the roots of the graph.
      inline bool is_maximal_root_oriented(void)const;

      //! Check that u is a minimal element.
      inline bool is_minimal_element(Vertex u)const;

      //! Check that u is a maximal element.
      inline bool is_maximal_element(Vertex u)const;

      //! Check that u is lower than v.
      inline bool is_lower(Vertex u, Vertex v)const;

      //Traversals

    public:

      //! Starts the set of maximal elements.
      inline Maximal_elements_iterator maximal_elements_begin()const;

      //! Ends the set of maximal elements.
      inline Maximal_elements_iterator maximal_elements_end()const;

      //! Starts the set of minimal elements.
      inline Minimal_elements_iterator minimal_elements_begin()const;

      //! Ends the set of minimal elements.
      inline Minimal_elements_iterator minimal_elements_end()const;

      //! @}
      //! \name Partial Order Set Builder
      //! @{

    public:

      //! \brief Construct the Directed Acyclic Graph from the partially ordered set in [begin, end).
      //! \details The input order predicate is used as a partial
      //! order. Each element of the set is represented by a vertex in
      //! the Directed Acyclic Graph. There is
      //! an edge from a vertex u to a vertex v if v is compared less
      //! than u with the partial order, and if there is no other
      //! vertex w such that v is less than w and w is less than u.
      //! Note that each element has to be unique (i.e multiplicity is not allowed).
      //! \param begin Starts the set of elements of the partially ordered set.
      //! \param end   Ends the set of elements of the partially ordered set.
      //! \param order Functor representing a partial ordering over the elements in [begin, end).
      template <class PartialOrderPredicate, class InputIterator>
      inline void build_from_partially_ordered_set(InputIterator begin, InputIterator end, 
						   const PartialOrderPredicate& order = PartialOrderPredicate());

      //! @}
      //! \name Subgraph Manipulators
      //! @{

    public:

      //! \brief Construct the induced subgraph from the range of vertices in [begin, end).
      //! \param begin Starts the set of vertices.
      //! \param end   Ends the set of vertices.
      //! \param out Output iterator over a set of edges.
      template <class InputIterator, class OutputIterator>
      inline OutputIterator get_induced_subgraph(InputIterator begin, InputIterator end,
						 OutputIterator out)const;

      //! \brief Construct the maximal subgraph such that all vertices are ancestors of u and descendants of v.
      //! \param u The descendant.
      //! \param v The ancestor.
      //! \param out Output iterator over a set of edges.
      template <class OutputIterator>
      inline OutputIterator get_descendant_ancestor_subgraph(Vertex u, Vertex v,
							     OutputIterator out)const;

      //! \brief Construct the subgraph from the range of vertices [v_begin, v_end) and edges in [e_begin, e_end).
      //! \param v_begin Starts the set of vertices.
      //! \param v_end   Ends the set of vertices.
      //! \param e_begin Starts the set of edges.
      //! \param e_end   Ends the set of edges.
      //! \param subgraph  The output subgraph.
      template <class VertexIterator, class EdgeIterator>
      inline void get_subgraph(VertexIterator v_begin, VertexIterator v_end,
			       EdgeIterator e_begin, EdgeIterator e_end,
			       Self& subgraph)const;

      //! \brief Construct the edge subgraph from the range of edges in [begin, end).
      //! \param begin Starts the set of edges.
      //! \param end   Ends the set of edges.
      //! \param subgraph  The output edge subgraph.
      template <class InputIterator>
      inline void get_edge_subgraph(InputIterator begin, InputIterator end, Self& subgraph)const;

      //! @}
      //! \name I/O
      //! @{

    public:

      //! Print in the output stream the graph in DOT format.
      template <class OutputStream>
      void print_in_dot_format(OutputStream& out)const;

      //! Print in the standard output stream the graph in DOT format.
      void print_in_dot_format(void)const;

    };//end class T_Directed_acyclic_graph

    //Implementation

    template <class VertexProperty, class EdgeProperty>
    class T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Get_parent_from_edge
    {
  
    public:

      typedef Vertex               result_type;

      //! \name Attributes
      //! @{

    private:

      const Self* m_self;
  
      //! @}
      //! \name Constructors
      //! @{

    public:

      inline Get_parent_from_edge(const Self* self)
	: m_self(self)
      {
      }

      //! @}
      //! \name Functors
      //! @{

    public:

      inline result_type operator()(Edge e)const
      {
	return boost::source(e, this->m_self->m_graph);
      }

      //! @}
  
    };//end class Get_parent_from_edge

    template <class VertexProperty, class EdgeProperty>
    class T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Get_child_from_edge
    {
  
    public:

      typedef Vertex              result_type;

      //! \name Attributes
      //! @{

    private:

      const Self* m_self;
  
      //! @}
      //! \name Constructors
      //! @{

    public:

      inline Get_child_from_edge(const Self* self)
	: m_self(self)
      {
      }

      //! @}
      //! \name Functors
      //! @{

    public:

      inline result_type operator()(Edge e)const
      {
	return boost::target(e, this->m_self->m_graph);
      }

      //! @}
  
    };//end class Get_child_from_edge

    template <class VertexProperty, class EdgeProperty>
    class T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Is_maximal_element
    {

      //! \name Attributes
      //! @{

    private:

      const Self* m_self;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline Is_maximal_element(const Self* self = NULL)
	: m_self(self)
      {
      }

      //! @}
      //! \name Functors
      //! @{

    public:

      inline bool operator()(Vertex v)const
      {
	assert(this->m_self != NULL);
	if(this->m_self->is_maximal_root_oriented())
	  return boost::in_degree(v, this->m_self->m_graph) == 0;
	else
	  return boost::out_degree(v, this->m_self->m_graph) == 0;
      }

      //! @}
      
    };//end class Is_maximal_element

    template <class VertexProperty, class EdgeProperty>
    class T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Is_minimal_element
    {
      //! \name Attributes
      //! @{

    private:

      const Self* m_self;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline Is_minimal_element(const Self* self = NULL)
	: m_self(self)
      {
      }

      //! @}
      //! \name Functors
      //! @{

    public:

      inline bool operator()(Vertex v)const
      {
	if(this->m_self->is_maximal_root_oriented())
	  return boost::out_degree(v, this->m_self->m_graph) == 0;
	else
	  return boost::in_degree(v, this->m_self->m_graph) == 0;
      }

      //! @}
  
    };//end class Is_minimal_element

    template <class VertexProperty, class EdgeProperty>
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    T_Directed_acyclic_graph(Orientation_type orientation)
      : m_get_child(this),
	m_get_parent(this),
	m_is_maximal_element(this), 
	m_is_minimal_element(this),
	m_orientation(orientation)
    {
    }

    template <class VertexProperty, class EdgeProperty>
    const typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Graph&
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_graph(void)const
    {
      return this->m_graph;
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Graph&
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_graph(void)
    {
      return this->m_graph;
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    clear(void)
    {
      this->m_graph.clear();
    }

    template <class VertexProperty, class EdgeProperty>
    unsigned
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_number_of_vertices(void)const
    {
      return boost::num_vertices(this->m_graph);
    }

    template <class VertexProperty, class EdgeProperty>
    VertexProperty&
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    operator[](Vertex v)
    {
      return this->m_graph[v];
    }

    template <class VertexProperty, class EdgeProperty>
    const VertexProperty&
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    operator[](Vertex v)const
    {
      return this->m_graph[v];
    }

    template <class VertexProperty, class EdgeProperty>
    bool
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    is_empty(void)const
    {
      return this->get_number_of_vertices() == 0;
    }

    template <class VertexProperty, class EdgeProperty>
    template<class Comparator, class DataType, class OutputIterator>
    OutputIterator 
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    find_vertices_compared_to_data(const DataType& data, OutputIterator out,
				   const Comparator& compare)const
    {
      for(Vertices_iterator it = this->vertices_begin(); it != this->vertices_end(); it++)
	if(compare((*this)[*it], data))
	  {
	    *out = *it; 
	    out++;
	  }
      return out;
    }

    template <class VertexProperty, class EdgeProperty>
    template<class Comparator, class DataType>
    bool
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    find_first_vertex_compared_to_data(const DataType& data, Vertex& v, 
				       const Comparator& compare)const
    {
      for(Vertices_iterator it = this->vertices_begin(); it != this->vertices_end(); it++)
	if(compare((*this)[*it], data))
	  { 
	    v = *it; 
	    return true;
	  }
      return false;
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Vertex
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    add_vertex(void)
    {
      Vertex v = boost::add_vertex(this->m_graph);
      return v;
    }
    
    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Vertex
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    add_vertex(const VertexProperty& p)
    {
      Vertex v = this->add_vertex();
      (*this)[v] = p;
      return v;
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    remove_vertex(Vertex v)
    {
      boost::remove_vertex(v, this->m_graph);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Vertices_iterator
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    vertices_begin(void)const
    {
      return boost::vertices(this->m_graph).first;
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Vertices_iterator
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    vertices_end(void)const
    {
      return boost::vertices(this->m_graph).second;
    }

    template <class VertexProperty, class EdgeProperty>
    unsigned
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_number_of_edges(void)const
    {
      return boost::num_edges(this->m_graph);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Edge
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_edge(Vertex u, Vertex v)const
    {
      assert(this->is_parent(u, v));
      return boost::edge(u, v, this->m_graph).first;
    }

    template <class VertexProperty, class EdgeProperty>
    EdgeProperty&
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    operator[](Edge e)
    {
      return this->m_graph[e];
    }

    template <class VertexProperty, class EdgeProperty>
    const EdgeProperty&
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    operator[](Edge e)const
    {
      return this->m_graph[e];
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Edge
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    add_edge(Vertex u, Vertex v)
    {
      assert(u != v);
      assert(!this->is_parent(u, v));
      assert(!this->is_ancestor(v, u));
      std::pair<Edge, bool> p = boost::add_edge(u, v, this->m_graph);
      
      return p.first;
    }
    
    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Edge
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    add_edge(Vertex u, Vertex v, const EdgeProperty& p)
    {
      Edge e = this->add_edge(u,v);
      (*this)[e] = p;
      return e;
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    clear_vertex(Vertex v)
    {
      boost::clear_vertex(v, this->m_graph);
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    remove_edge(Vertex u, Vertex v)
    {
      boost::remove_edge(u, v, this->m_graph);
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    remove_edge(Edge e)
    {
      boost::remove_edge(e, this->m_graph);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Edges_iterator
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    edges_begin()const
    {
      return boost::edges(this->m_graph).first;
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Edges_iterator
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    edges_end()const
    {
      return boost::edges(this->m_graph).second;
    }

    template <class VertexProperty, class EdgeProperty>
    unsigned
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_number_of_parents(Vertex v)const
    {
      return boost::in_degree(v, this->m_graph);
    }

    template <class VertexProperty, class EdgeProperty>
    unsigned
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_number_of_children(Vertex v)const
    {
      return boost::out_degree(v, this->m_graph);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Vertex
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_parent(Edge e)const
    {
      return boost::source(e, this->m_graph);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Vertex
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_child(Edge e)const
    {
      return boost::target(e, this->m_graph);
    }

    template <class VertexProperty, class EdgeProperty>
    bool
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    is_parent(Vertex u, Vertex v)const
    {
      return boost::edge(u, v, this->m_graph).second;
    }
    
    template <class VertexProperty, class EdgeProperty>
    bool
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    is_ancestor(Vertex u, Vertex v)const
    {
      if(this->is_parent(u, v))
	return true;
      else      
	for(Children_iterator it = this->children_begin(u); it != this->children_end(u); it++)
	  if(this->is_ancestor(*it, v))
	    return true;

      return false;
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    clear_children(Vertex v)
    {
      boost::clear_out_edges(v, this->m_graph);
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    clear_parents(Vertex v)
    {
      boost::clear_in_edges(v, this->m_graph);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Children_iterator
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    children_begin(Vertex v)const
    {
      return Children_iterator(boost::out_edges(v, this->m_graph).first, this->m_get_child);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Children_iterator
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    children_end(Vertex v)const
    {
      return  Children_iterator(boost::out_edges(v, this->m_graph).second, this->m_get_child);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Parents_iterator
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    parents_begin(Vertex v)const
    {
      return Parents_iterator(boost::in_edges(v, this->m_graph).first, this->m_get_parent);
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Parents_iterator
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    parents_end(Vertex v)const
    {
      return Parents_iterator(boost::in_edges(v, this->m_graph).second, this->m_get_parent);
    }

    template <class VertexProperty, class EdgeProperty>
    template<class OutputIterator>
    OutputIterator 
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_minimal_elements_lower_or_equal(Vertex v, OutputIterator out)const
    {
      if(this->is_minimal_element(v))
	{
	  *out = v;
	  out++;
	}
      else
	if(this->is_maximal_root_oriented())
	  for(Children_iterator it = this->children_begin(v); it != this->children_end(v); it++)
	    out = this->get_minimal_elements_lower_or_equal(*it, out);
	else
	  for(Parents_iterator it = this->parents_begin(v); it != this->parents_end(v); it++)
	    out = this->get_minimal_elements_lower_or_equal(*it, out);

      return out;
    }

    template <class VertexProperty, class EdgeProperty>
    template<class OutputIterator>
    OutputIterator 
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_maximal_elements_greater_or_equal(Vertex v, OutputIterator out)const
    {
      if(this->is_maximal_element(v))
	{
	  *out = v;
	  out++;
	}
      else
	if(this->is_maximal_root_oriented())
	  for(Parents_iterator it = this->parents_begin(v); it != this->parents_end(v); it++)
	    out = this->get_maximal_elements_greater_or_equal(*it, out);
	else
	  for(Children_iterator it = this->children_begin(v); it != this->children_end(v); it++)
	    out = this->get_maximal_elements_greater_or_equal(*it, out);

      return out;
    }

    template <class VertexProperty, class EdgeProperty>
    template<class OutputIterator>
    OutputIterator 
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_minimal_elements_from(Vertex v, OutputIterator out)const
    {
      std::vector<Vertex> mins;
      this->get_minimal_elements_lower_or_equal(v, std::back_inserter(mins));
      std::sort(mins.begin(), mins.end());
      return std::unique_copy(mins.begin(), mins.end(), out);
    }
    /*xfc-april-2025
    template <class VertexProperty, class EdgeProperty>
    template<class OutputIterator>
    OutputIterator 
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_maximal_elements_from(Vertex v, OutputIterator out)const
    {
      std::vector<Vertex> maxs;
      this->get_maximal_elements_lower_or_equal(v, std::back_inserter(maxs));
      std::sort(maxs.begin(), maxs.end());
      return std::unique_copy(maxs.begin(), maxs.end(), out);
    }
    */
    template <class VertexProperty, class EdgeProperty>
    const typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Orientation_type&
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::get_orientation(void)const
    {
      return this->m_orientation;
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Orientation_type&
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::get_orientation(void)
    {
      return this->m_orientation;
    }

    template <class VertexProperty, class EdgeProperty>
    bool
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    is_maximal_root_oriented(void)const
    {
      return this->m_orientation == MAXIMAL_ROOT_ORIENTATION;
    }
    
    template <class VertexProperty, class EdgeProperty>
    bool
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    is_minimal_element(Vertex u)const
    {
      return this->m_is_minimal_element(u);
    }
    
    template <class VertexProperty, class EdgeProperty>
    bool
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    is_maximal_element(Vertex u)const
    {
      return this->m_is_maximal_element(u);
    }
    
    template <class VertexProperty, class EdgeProperty>
    bool
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    is_lower(Vertex u, Vertex v)const
    {
      if(this->is_maximal_root_oriented())
	return this->is_ancestor(v, u);
      else
	return this->is_ancestor(u, v);
      
    }
     
    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Maximal_elements_iterator
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    maximal_elements_begin(void)const
    {
      return Maximal_elements_iterator(this->m_is_maximal_element, this->vertices_begin(), this->vertices_end());
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Maximal_elements_iterator
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    maximal_elements_end(void)const
    {
      return Maximal_elements_iterator(this->m_is_maximal_element, this->vertices_end(), this->vertices_end());
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Minimal_elements_iterator
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    minimal_elements_begin(void)const
    {
      return Minimal_elements_iterator(this->m_is_minimal_element,this->vertices_begin(), this->vertices_end());
    }

    template <class VertexProperty, class EdgeProperty>
    typename T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Minimal_elements_iterator
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    minimal_elements_end(void)const
    {
      return Minimal_elements_iterator(this->m_is_minimal_element, this->vertices_end(), this->vertices_end());
    }

    template <class VertexProperty, class EdgeProperty>
    template <class PartialOrderPredicate, class InputIterator>
    void
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    build_from_partially_ordered_set(InputIterator begin, InputIterator end, 
				     const PartialOrderPredicate& order)
    {
      assert(this->is_empty());

      //First, insert the vertices
      for(InputIterator it = begin; it != end; it++)
	this->add_vertex(*it);

      //Second, link all the parent-child vertices.
      for(Vertices_iterator it = this->vertices_begin(); it != this->vertices_end(); it++)
	{
	  Vertices_iterator jt = it;
	  jt++;
	  for(; jt != this->vertices_end(); jt++)
	    {
	      const typename InputIterator::value_type& v_1 = ((const Self&)*this)[*it];
	      const typename InputIterator::value_type& v_2 = ((const Self&)*this)[*jt];
	      bool is_parent_child = true;
	      bool is_v_1_smaller;
	      if(order(v_1, v_2))
		is_v_1_smaller = true;
	      else if(order(v_2, v_1))
		is_v_1_smaller = false;
	      else
		continue;
		
	      for(Vertices_iterator kt = this->vertices_begin(); 
		  kt != this->vertices_end() && is_parent_child; kt++)
		if(kt == it || kt == jt)
		  continue;
		else if( is_v_1_smaller && order(v_1, (*this)[*kt]) && order((*this)[*kt], v_2))
		  is_parent_child = false;
		else if(!is_v_1_smaller && order(v_2, (*this)[*kt]) && order((*this)[*kt], v_1))
		  is_parent_child = false;

	      if(is_parent_child)
		{
		  if(is_v_1_smaller == this->is_maximal_root_oriented())
		    this->add_edge(*jt, *it);
		  else 
		    this->add_edge(*it, *jt);
		}
	    }
	}//end iterating over pairs of vertices
    
    }

    template <class VertexProperty, class EdgeProperty>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_induced_subgraph(InputIterator begin, InputIterator end, OutputIterator out)const
    {
      std::set<Vertex> vertices;
      for(InputIterator it = begin; it != end; it++)
	vertices.insert(*it);

      for(InputIterator it = begin; it != end; it++)
	for(Children_iterator jt = this->children_begin(*it); jt != this->children_end(*it); jt++)
	  if(vertices.find(*jt) != vertices.end())
	    {
	      *out = this->get_edge(*it, *jt);
	      out++;
	    }

      return out;
    }
  
    template <class VertexProperty, class EdgeProperty>
    template <class OutputIterator>
    OutputIterator
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_descendant_ancestor_subgraph(Vertex u, Vertex v, OutputIterator out)const
    {
      std::vector<Vertex> ancestors;
      std::vector<Vertex> descendants;

      std::list<Vertex> vertices;
      vertices.push_back(u);
      while(!vertices.empty())
	{
	  Vertex w = vertices.front();
	  vertices.pop_front();
	  std::copy(this->parents_begin(w), this->parents_end(w), std::back_inserter(vertices));
	  std::copy(this->parents_begin(w), this->parents_end(w), std::back_inserter(ancestors));
	}

      vertices.push_back(v);
      while(!vertices.empty())
	{
	  Vertex w = vertices.front();
	  vertices.pop_front();
	  std::copy(this->children_begin(w), this->children_end(w), std::back_inserter(vertices));
	  std::copy(this->children_begin(w), this->children_end(w), std::back_inserter(descendants));
	}

      std::sort(ancestors.begin(), ancestors.end());
      std::unique(ancestors.begin(), ancestors.end());

      std::sort(descendants.begin(), descendants.end());
      std::unique(descendants.begin(), descendants.end());

      std::vector<Vertex> common_family;
      common_family.push_back(u);
      common_family.push_back(v);
      std::set_intersection(ancestors.begin(), ancestors.end(), descendants.begin(), descendants.end(),
			    std::back_inserter(common_family));

      return this->get_induced_subgraph(common_family.begin(), common_family.end(), out);
    }

    template <class VertexProperty, class EdgeProperty>
    template <class VertexIterator, class EdgeIterator>
    void
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_subgraph(VertexIterator v_begin, VertexIterator v_end,
		 EdgeIterator e_begin, EdgeIterator e_end, Self& subgraph)const
    {
      std::map<Vertex, Vertex> global_to_local;
      for(VertexIterator it = v_begin; it != v_end; it++)
	if(global_to_local.find(*it) == global_to_local.end())
	  {
	    Vertex u = subgraph.add_vertex((*this)[*it]);
	    global_to_local.insert(std::make_pair(*it, u));
	  }

      for(EdgeIterator it = e_begin; it != e_end; it++)
	subgraph.add_edge(global_to_local[this->get_parent(*it)],
			  global_to_local[this->get_child(*it)],
			  (*this)[*it]);
  
    }

    template <class VertexProperty, class EdgeProperty>
    template <class InputIterator>
    void
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    get_edge_subgraph(InputIterator begin, InputIterator end, Self& subgraph)const
    {
      std::map<Vertex, Vertex> global_to_local;
      for(InputIterator it = begin; it != end; it++)
	{
	  Vertex u, v;

	  if(global_to_local.find(this->get_parent(*it)) == global_to_local.end())
	    {
	      u = subgraph.add_vertex((*this)[this->get_parent(*it)]);
	      global_to_local.insert(std::make_pair(this->get_parent(*it), u));
	    }

	  if(global_to_local.find(this->get_child(*it)) == global_to_local.end())
	    {
	      v = subgraph.add_vertex((*this)[this->get_child(*it)]);
	      global_to_local.insert(std::make_pair(this->get_child(*it), v));
	    }
	
	  subgraph.add_edge(u, v, (*this)[*it]);
	}
    
    }

    template <class VertexProperty, class EdgeProperty>
    template <class OutputStream>
    void 
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    print_in_dot_format(OutputStream& out)const
    { 

      out << "digraph H{" << std::endl;
      out << "splines=false" << std::endl;

      if(this->is_maximal_root_oriented())
	out << "rankdir=TB" << std::endl;
      else
	out << "rankdir=BT" << std::endl;
   
      std::map<Vertex, unsigned> vertex_indices;
      unsigned i = 0;
      for(Vertices_iterator it = this->vertices_begin(); it != this->vertices_end(); it++,i++)
	{
	  vertex_indices.insert(std::make_pair(*it, i));
	  out << "V" << i << "[label=\"";
	  std::ostringstream oss;
	  oss << (*this)[*it];
	  out << oss.str() << "\"];" << std::endl;
	}
   
      for(Edges_iterator it = this->edges_begin(); it != this->edges_end(); it++)
	{
	  out << "V" << vertex_indices[this->get_parent(*it)] 
	      << " -> V" << vertex_indices[this->get_child(*it)]
	      << "[label=\"";
	  std::ostringstream oss;
	  oss << (*this)[*it];
	  out << oss.str() << "\"];" << std::endl;
	}
    
      out << "}" << std::endl;
    }

    template <class VertexProperty, class EdgeProperty>
    void
    T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::
    print_in_dot_format(void)const
    {
      this->print_in_dot_format<std::ostream>(std::cout);
    }

  }//end namespace CADS

}//end namespace SBL

#endif
