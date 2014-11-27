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
#ifndef _SBL_CADS_DISCONNECTIVITY_FOREST_WITH_PERSISTENCE_TRAITS_HPP_
#define _SBL_CADS_DISCONNECTIVITY_FOREST_WITH_PERSISTENCE_TRAITS_HPP_

/**
   \file Disconnectivity_forest_with_persistence_traits.hpp
   \brief Traits class defining a disconnectivity forest where the persistence of the leaves is considered.
   \author Tom Dreyfus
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

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif

namespace SBL
{

  namespace CADS
  {

    //List of classes
    template <class DateType, class DataType> class  T_Disconnectivity_forest_with_persistence_traits;
 
    /**
       \addPackageComponent{Disconnectivity_forest_traits, T_Disconnectivity_forest_with_persistence_traits,
       
       Traits class defining a disconnectivity forest where the persistence of the leaves is considered.,
       The functionality are related to:

       \li manipulating the disconnectivity forest\, or DF for short (access to leaves\, what are in the basins\, lowest values\, etc...)

       \li modifying the persistence of the DF

       \li modifying the Date threshold of the DF

       \tparam DataType blabla (default is bool\, cannot be void)

       \tparam DateType blabla
       }
    */
    template <class DateType, class DataType = bool>
    class T_Disconnectivity_forest_with_persistence_traits
    {

      //Types

    public:

      typedef T_Disconnectivity_forest_with_persistence_traits<DateType, 
							       DataType>     Self;

      typedef SBL::CADS::Union_find_default                                  Union_find;

      struct Vertex_property;

      typedef boost::no_property                                             Edge_property;

      struct Graph_property_base;

      typedef boost::property<boost::graph_name_t, Graph_property_base>      Graph_property;

      typedef boost::adjacency_list<boost::vecS, boost::vecS,
				    boost::bidirectionalS, Vertex_property,
				    Edge_property,
				    Graph_property>                          Graph;

      typedef boost::graph_traits<Graph>                                     Graph_traits;

      typedef typename Graph_traits::vertex_descriptor                       Vertex;

      typedef typename Graph_traits::vertex_descriptor                       Leaf;

      typedef typename Graph_traits::vertex_descriptor                       Internal_vertex;

      typedef typename Graph_traits::edge_descriptor                         Edge;

      typedef typename Graph_traits::vertex_iterator                         Vertices_iterator;

      struct Is_leaf;
      //iterate over the leaves of the disconnectivity forest
      typedef boost::filter_iterator<Is_leaf, Vertices_iterator>             Leaves_iterator;

      typedef boost::filter_iterator<Is_leaf, Vertices_iterator>             All_leaves_iterator;

      struct Is_internal_vertex;
      //iterate over the internal_vertexs of the disconnectivity forest
      typedef boost::filter_iterator<Is_internal_vertex, Vertices_iterator>  Internal_vertices_iterator;

      struct Is_root;
      //iterate over the roots of the disconnectivity forest
      typedef boost::filter_iterator<Is_root, Vertices_iterator>             Roots_iterator;

      typedef typename Graph_traits::adjacency_iterator                      Adjacency_iterator;

      struct Is_anchor;
      //iterate over the roots of the disconnectivity forest
      typedef boost::filter_iterator<Is_anchor, Leaves_iterator>             Anchors_iterator;

      struct Is_in_connected_component;
      //iterate over the roots of the disconnectivity forest
      typedef boost::filter_iterator<Is_in_connected_component, Vertices_iterator> Tree_vertices_iterator;
      //iterate over the roots of the disconnectivity forest
      typedef boost::filter_iterator<Is_in_connected_component, All_leaves_iterator>   Connected_component_iterator;

      //! @}
      //! \name Date Ordering
      //! @{  

    private:

      static inline bool is_lower_date(const DateType& date_1, const DateType& date_2, Graph& G);

      static inline bool is_lower_vertex_date(Vertex u, Vertex v, Graph& G);
      

      //! \name Building the Disconnectivity Forest
      //! @{  

    private:

      static inline Vertex add_new_vertex(const DateType& date, Graph& G, bool is_leaf);

      static inline Internal_vertex add_new_internal_vertex(const DateType& date, Graph& G);

      static inline Internal_vertex add_new_internal_vertex(const DataType& data, const DateType& date, Graph& G);

      //initialize if possible the order in the graph by comparing the first date to the second one (increasing order iff date1 < date2)
      static inline void initialize_order(const DateType& date1, const DateType& date2, Graph& G);

      //check that the input date is equal to the date of the input leaf, or is respecting the ordering in the input graph.
      static inline bool is_ordering_respected(Leaf u, const DateType& date, Graph& G);

      //check that u is a descendant of v
      static inline bool is_descendant_of(Vertex u, Vertex v, const Graph& G);

      static inline Vertex get_root_from_vertex(Vertex u, const Graph& G);

      //! Connect all the leaves in the range [begin, end) by adding a
      //! new internal vertex in the Disconnectivity forest. If the
      //! leaves were already connected, the internal vertex is
      //! created but has only one out going edge. Note that the input
      //! range is used since a new internal vertex will be created in
      //! any case: this allows to connect to the same internal vertex
      //! any number of vertices.
      template <class InputIterator>
      static inline Internal_vertex connect_leaves(InputIterator begin, InputIterator end, const DateType& date, Graph& G);

      template <class InputIterator>
      static inline Internal_vertex connect_leaves(InputIterator begin, InputIterator end, const DataType& data, const DateType& date, Graph& G);

    public:

      static inline Vertex add_new_leaf(const DateType& date, Graph& G);

      static inline Leaf add_new_leaf(const DataType& data, const DateType& date, Graph& G);

      //! Same as previous, but does not create a new internal vertex
      //! if the leaves were already connected. The returned boolean
      //! indicates if a new internal_vertex was created. If not, the
      //! highest common internal_vertex between u and v is
      //! returned. Note that the input are two leaves, and not a
      //! range: in this case, since we do not know if a new internal
      //! vertex will be created, we do not care to connect more than
      //! two leaves to the same internal vertex. In particular, this
      //! method allows to keep a binary forest data structure.
      static inline std::pair<Internal_vertex, bool> connect_leaves(Leaf u, Leaf v, const DateType& date, Graph& G);

      //! Same as before, but insert data in the internal_vertex if a new one is created.
      static inline std::pair<Internal_vertex, bool> connect_leaves(Leaf u, Leaf v, const DataType& data, const DateType& date, Graph& G);

      //! Copy one tree of the forest containing the given vertex.
      template <class OtherGraph, class OutputIterator>
      static inline OutputIterator copy_tree_containing(Vertex root, const Graph& F, OtherGraph& G, const DateType& delta, OutputIterator out);

      //! Copy onto G one tree of the forest F containing the given vertex.
      template <class OtherGraph>
      static inline void copy_tree_containing(Vertex root, const Graph& F, OtherGraph& G, const DateType& delta = 0);

      //! Same as before, but store the vertices of F in their order of insertion in G, and return them in the output iterator.
      template <class OtherGraph, class OutputIterator>
      static inline OutputIterator copy(const Graph& F, OtherGraph& G, const DateType& delta, OutputIterator out);

      //! Copy the Disconnectivity graph in F in another Graph data
      //! structure, only copying the vertices and edges that are
      //! persistent. The input parameter allows also to group
      //! together the internal vertices by range.
      template <class OtherGraph>
      static inline void copy(const Graph& F, OtherGraph& G, const DateType& delta = 0);


      //! @}
      //! \name Accessing Vertices
      //! @{  

    private:

      static inline std::pair<All_leaves_iterator, All_leaves_iterator> all_leaves(const Graph& G);

    public:

      static inline const DataType& get_data(Vertex u, const Graph& G);

      static inline DataType& get_data(Vertex u, Graph& G);

      static inline const DateType& get_date(Vertex u, const Graph& G);

      static inline unsigned get_number_of_leaves(const Graph& G);

      static inline bool is_leaf(Vertex u, const Graph& G);

      static inline unsigned get_number_of_internal_vertices(const Graph& G);

      static inline bool is_internal_vertex(Vertex u, const Graph& G);

      static inline std::pair<Leaves_iterator, Leaves_iterator> leaves(const Graph& G);

      static inline std::pair<Internal_vertices_iterator, Internal_vertices_iterator> internal_vertices(const Graph& G);

      static inline std::pair<Roots_iterator, Roots_iterator> roots(const Graph& G);

      template <class OutputIterator>
      static inline OutputIterator incident_vertices(Vertex u, const Graph& G, OutputIterator out);

      template <class OutputIterator>
      static inline OutputIterator leaves(Vertex u, const Graph& G, OutputIterator out);

      //! @}
      //! \name Accessing Connected Components
      //! @{  

    private:

      static inline Union_find& get_union_find_for_connected_components(Graph& G);

      static inline void make_connected_component(Vertex u, Graph& G);

      static inline Vertex find_connected_component(Vertex u, Graph& G);

      static inline Vertex union_connected_components(Vertex u, Vertex v, Graph& G);

      //! During the building, find the anchor of a connected component.
      static inline Vertex get_anchor_of(Vertex u, Graph& G);

      //! Set the anchor of v as the anchor of v.
      static inline void set_anchor_of(Vertex u, Vertex v, Graph& G);

    public:

      template <class OutputIterator>
      static inline OutputIterator get_critical_levels(Graph& G, OutputIterator out);

      static inline unsigned get_number_of_connected_components(const DateType& level, Graph& G);

      static inline std::pair<Anchors_iterator, Anchors_iterator> anchors(const DateType& level, Graph& G);

      //iterate over the vertices of the tree containing u at the input level
      static inline std::pair<Tree_vertices_iterator, Tree_vertices_iterator> tree_vertices(const DateType& level, Leaf u, Graph& G);

      //iterate over the leaves of the c.c. containing u at the input level
      static inline std::pair<Connected_component_iterator, Connected_component_iterator> connected_component(const DateType& level, Leaf u, Graph& G);
      
      //! @}
      //! \name Persistence
      //! @{  

    private:

      static inline Union_find& get_union_find_for_persistence(Graph& G);

      static inline Vertex find_basin(Vertex u, Graph& G);

      static inline Vertex merge_basins(Vertex u, Vertex v, Graph& G);

      static inline Vertex merge_basins(Internal_vertex w, Graph& G);

      static inline void rewind_before_merge(Leaf u, Graph& G);

      static inline typename std::multimap<DateType, Leaf>::const_iterator leaves_by_persistence_begin(Graph& G);

      static inline typename std::multimap<DateType, Leaf>::const_iterator leaves_by_persistence_end(Graph& G);

      static inline typename std::multimap<DateType, Leaf>::const_iterator leaves_by_persistence_lower_bound(const DateType& persistence, Graph& G);

      static inline typename std::multimap<DateType, Leaf>::const_iterator leaves_by_persistence_lower_bound(Graph& G);

      static inline typename std::multimap<DateType, Leaf>::const_iterator leaves_by_persistence_upper_bound(const DateType& persistence, Graph& G);

      static inline typename std::multimap<DateType, Leaf>::const_iterator leaves_by_persistence_upper_bound(Graph& G);

    public:

      static inline const DateType& get_persistence_threshold(Graph& G);

      static inline void set_persistence_threshold(const DateType& persistence, Graph& G);

      static inline DateType get_persistence_of_leaf(Leaf u, Graph& G);

      template <class OutputIterator>
      static inline OutputIterator get_finite_persistence_intervals(Graph& G, OutputIterator out);

      template <class OutputIterator>
      static inline OutputIterator get_critical_persistences(Graph& G, OutputIterator out);

      template <class OutputIterator>
      static inline OutputIterator get_leaves_gathered_with(Vertex u, Graph& G, OutputIterator out);

      template <class OutputIterator>
      static inline OutputIterator get_internal_vertices_gathered_with(Vertex u, Graph& G, OutputIterator out);

      static inline unsigned get_number_of_leaves_gathered_with(Vertex u, Graph& G);

      static inline unsigned get_number_of_internal_vertices_gathered_with(Vertex u, Graph& G);

      //! @}

    };//end class T_Disconnectivity_forest_with_persistence_traits 

    //Implementation

    template <class DateType, class DataType>
    struct T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Vertex_property
      {
	DataType           data;   

	DateType           date;

	bool               is_available;

	bool               has_internal_vertex_merge;

	Internal_vertex    internal_vertex_merge;

	bool               is_persistent_leaf;

	bool               is_persistent_internal_vertex;

	inline Vertex_property(const DateType& de = 0)
	  : data(),
	    date(de),
	    is_available(true),
	    has_internal_vertex_merge(false),
	    is_persistent_leaf(false),
	    is_persistent_internal_vertex(false)	    
	{
	}	

	inline Vertex_property(const DataType& da, const DateType& de)
	  : data(da),
	    date(de),
	    is_available(true),
	    has_internal_vertex_merge(false),
	    is_persistent_leaf(false),
	    is_persistent_internal_vertex(false)	    
	{
	}	

      };//end struct Vertex_property

    template <class DateType, class DataType>
    struct T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Graph_property_base
      {

	bool               is_initialized_order;

	bool               is_increasing_order;

	DateType           persistence_threshold;

	std::multimap<DateType, Leaf> leaves_by_persistence;

	Union_find         union_find_persistences;

	Union_find         union_find_ccs;

	std::vector<Vertex> anchors_map;

	inline Graph_property_base(void)
	  : is_initialized_order(false),
	    is_increasing_order(true),
	    persistence_threshold(0)
	{
	}

      };//end struct Graph_property_base

    template <class DateType, class DataType>
    struct T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Is_leaf
      {

	const Graph& m_G;

	bool         m_only_persistent;

	inline Is_leaf(const Graph& G, bool only_persistent)
	  : m_G(G),
	    m_only_persistent(only_persistent)
	{
	}

	inline bool operator()(Leaf u)const
	{
	  return
	    boost::out_degree(u, this->m_G) == 0 &&
	    (!this->m_only_persistent || this->m_G[u].is_persistent_leaf);
	}
      };//end struct Is_leaf

    template <class DateType, class DataType>
    struct T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Is_internal_vertex
      {

	const Graph& m_G;

	inline Is_internal_vertex(const Graph& G)
	  : m_G(G)
	{
	}

	inline bool operator()(Leaf u)const
	{
	  return 
	    boost::out_degree(u, this->m_G) != 0 &&
	    this->m_G[u].is_persistent_internal_vertex;
	}
      };//end struct Is_internal_vertex

    template <class DateType, class DataType>
    struct T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Is_root
      {
	const Graph& m_G;

	inline Is_root(const Graph& G)
	  : m_G(G)
	{
	}

	inline bool operator()(Vertex u)const
	{
	  if(boost::in_degree(u, this->m_G) == 0)
	    {
	      return boost::out_degree(u, this->m_G) > 1 && this->m_G[u].is_persistent_internal_vertex;
	    }
	  else
	    {
	      if(!this->m_G[u].is_persistent_leaf && !this->m_G[u].is_persistent_internal_vertex)
		return false;

	      Internal_vertex v = boost::source(*boost::in_edges(u, this->m_G).first, this->m_G);

	      while(boost::in_degree(v, this->m_G) > 0 && !this->m_G[v].is_persistent_internal_vertex)
		v = boost::source(*boost::in_edges(v, this->m_G).first, this->m_G);
	      
	      return !this->m_G[v].is_persistent_internal_vertex ;
	    }
	}
      };//end struct Is_root

    template <class DateType, class DataType>
    struct T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Is_anchor
      {

	const Graph& m_G;

	DateType     m_threshold;

	std::vector<Vertex> m_cc_map;

	template <class InputIterator>
	inline Is_anchor(const Graph& G, const DateType& threshold, InputIterator begin, InputIterator end)
	  : m_G(G),
	    m_threshold(threshold),
	    m_cc_map(begin, end)
	{
	}

	inline bool operator()(Leaf u)const
	{
	  assert(boost::out_degree(u, this->m_G) == 0);

	  if(Self::is_lower_date(Self::get_date(u, this->m_G), this->m_threshold, this->m_G))
	    return false;

	  return this->m_cc_map[u] == u;
	}
      };//end struct Is_anchor
    

    template <class DateType, class DataType>
    struct T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Is_in_connected_component
      {

	const Graph& m_G;

	Vertex       m_u;

	std::vector<Vertex> m_cc_map;

	template <class InputIterator>
	inline Is_in_connected_component(const Graph& G, Vertex u, InputIterator begin, InputIterator end)
	  : m_G(G),
	    m_u(u),
	    m_cc_map(begin, end)
	{
	}

	inline bool operator()(Leaf u)const
	{
	  return this->m_cc_map[u] == this->m_u;
	}
      };//end struct Is_in_connected_component
    
    template <class DateType, class DataType>
    bool
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    is_lower_date(const DateType& date_1, const DateType& date_2, Graph& G)
    {
      return date_1 != date_2 && (date_1 < date_2 == boost::get_property(G, boost::graph_name).is_increasing_order);
    }
    
    template <class DateType, class DataType>
    bool
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    is_lower_vertex_date(Vertex u, Vertex v, Graph& G)
    {
      return Self::is_lower_date(Self::get_date(u, G), Self::get_date(v, G), G);
    }
    
    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaf
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    add_new_vertex(const DateType& date, Graph& G, bool is_leaf)
    {
      Vertex u = boost::add_vertex(date, G);
      //I change is_leaf onto is_persistent_leaf, let see what happen
      G[u].is_persistent_leaf = is_leaf;
      G[u].is_persistent_internal_vertex = !is_leaf;

      Self::make_connected_component(u, G);
      return u;
    }
    
    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Internal_vertex
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    add_new_internal_vertex(const DateType& date, Graph& G)
    {
      return Self::add_new_vertex(date, G, false);
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Internal_vertex
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    add_new_internal_vertex(const DataType& data, const DateType& date, Graph& G)
    {
      Internal_vertex u = Self::add_new_vertex(date, G, false);
      G[u].data = data;
      return u;
    }
    
    template <class DateType, class DataType>
    void
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    initialize_order(const DateType& date1, const DateType& date2, Graph& G)
    {
      if(!boost::get_property(G, boost::graph_name).is_initialized_order)
	if(date1 != date2)
	  {
	    boost::get_property(G, boost::graph_name).is_increasing_order = date1 < date2;
	    boost::get_property(G, boost::graph_name).is_initialized_order = true;
	  }
    }
    
    template <class DateType, class DataType>
    bool
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    is_ordering_respected(Leaf u, const DateType& date, Graph& G)
    {
      return
	!boost::get_property(G, boost::graph_name).is_initialized_order || 
	!Self::is_lower_date(date, Self::get_date(Self::get_root_from_vertex(u, G), G), G);
    }

    template <class DateType, class DataType>
    template <class InputIterator>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Internal_vertex
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    connect_leaves(InputIterator begin, InputIterator end, const DateType& date, Graph& G)
    {
      assert(begin != end);
	
      for(InputIterator it = begin; it != end; it++)
	Self::initialize_order(Self::get_date(*it, G), date, G);

      Internal_vertex w = Self::add_new_internal_vertex(date, G);

      InputIterator it = begin;
      assert(Self::is_ordering_respected(*it, date, G));
      Vertex first = Self::get_root_from_vertex(*it, G);
      boost::add_edge(w, first, G);
      Self::union_connected_components(w, first, G);
      
      it++;
      for(; it != end; it++)
	{
	  assert(Self::is_ordering_respected(*it, date, G));

	  Vertex u = Self::get_root_from_vertex(*it, G);
	  if(u == w)
	    continue;

	  boost::add_edge(w, u, G);

	  Leaf anchor_u = Self::get_anchor_of(u, G);
	  Leaf anchor_w = Self::get_anchor_of(w, G);
	  Vertex leader = Self::union_connected_components(u, w, G);
	  Leaf anchor_leader = Self::get_anchor_of(leader, G);
	  Leaf l;
	  if(anchor_leader == anchor_u)
	    l = anchor_w;
	  else
	    l = anchor_u;
	  DateType persistence;
	  if(Self::get_date(l, G) < date)
	    persistence = date - Self::get_date(l, G);
	  else
	    persistence = Self::get_date(l, G) - date;
	  boost::get_property(G, boost::graph_name).leaves_by_persistence.insert(std::make_pair(persistence, l));
	  G[l].is_available = false;
	  G[l].internal_vertex_merge = w;
	  G[l].has_internal_vertex_merge = true;

	  if(persistence <= boost::get_property(G, boost::graph_name).persistence_threshold)
	    {
	      Self::merge_basins(w, G);
	      G[l].is_persistent_leaf = false;
	      G[w].is_persistent_internal_vertex = false;      
	    }

	}

      //eliminate the persistence of saddles that do not connect different ccs.
      if(boost::out_degree(w, G) == 1)
	G[w].is_persistent_internal_vertex = false;
      return w;
    }

    template <class DateType, class DataType>
    template <class InputIterator>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Internal_vertex
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    connect_leaves(InputIterator begin, InputIterator end, const DataType& data, const DateType& date, Graph& G)
    {
      Internal_vertex u = Self::connect_leaves(begin, end, date, G);
      G[u].data = data;
      return u;
    }
    
    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaf
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    add_new_leaf(const DateType& date, Graph& G)
    {
      return Self::add_new_vertex(date, G, true);
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaf
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    add_new_leaf(const DataType& data, const DateType& date, Graph& G)
    {
      Leaf u = Self::add_new_vertex(date, G, true);
      G[u].data = data;
      return u;
    }

    template <class DateType, class DataType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Internal_vertex, bool>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    connect_leaves(Leaf u, Leaf v, const DateType& date, Graph& G)
    {
      Self::initialize_order(Self::get_date(u, G), date, G);
      Self::initialize_order(Self::get_date(v, G), date, G);
 
      assert(Self::is_ordering_respected(u, date, G));
      assert(Self::is_ordering_respected(v, date, G));

      Vertex r_u = Self::get_root_from_vertex(u, G);
      Vertex r_v = Self::get_root_from_vertex(v, G);
      if(r_u == r_v)
	return std::make_pair(r_u, false);

      std::list<Vertex> vertices;
      vertices.push_back(r_u);
      vertices.push_back(r_v);
      return std::make_pair(Self::connect_leaves(vertices.begin(), vertices.end(), date, G), true);

    }

    template <class DateType, class DataType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Internal_vertex, bool>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    connect_leaves(Leaf u, Leaf v, const DataType& data, const DateType& date, Graph& G)
    {
      std::pair<Internal_vertex, bool> internal_vertex = Self::connect_leaves(u, v, date, G);
      if(internal_vertex.second)
	G[internal_vertex.first].data = data;
      return internal_vertex;
    }

    template <class DateType, class DataType>
    template <class OtherGraph, class OutputIterator>
    OutputIterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    copy_tree_containing(Vertex root, const Graph& F, OtherGraph& G, const DateType& delta, OutputIterator out)
    {
      Union_find union_find;

      //initialize the union find engine
      for(Vertices_iterator it = boost::vertices(F).first; it != boost::vertices(F).second; it++)
	union_find.make_set();

      //if delta is positive, we group the internal vertices together using union-find
      if(delta > 0)
	{
	  std::multimap<DateType, Vertex> date_to_vertex;
	  for(Internal_vertices_iterator it = Self::internal_vertices(F).first; it != Self::internal_vertices(F).second; it++)
	    date_to_vertex.insert(std::make_pair(Self::get_date(*it, F), *it));

	  DateType threshold = date_to_vertex.begin()->first + delta;
	  typename std::multimap<DateType, Vertex>::const_iterator it = date_to_vertex.begin(); 
	  do
	    {
	      typename std::multimap<DateType, Vertex>::const_iterator begin = it;
	      typename std::multimap<DateType, Vertex>::const_iterator end = date_to_vertex.upper_bound(threshold);
	      for(; it != end; it++)
		union_find.union_sets(union_find[(*begin).second], union_find[(*it).second]);
	      threshold += delta;
	    }
	  while(it != date_to_vertex.end());
	}


      //now, we construct the output graph
      std::stack<Vertex> vertices;
      std::map<Vertex, Vertex> vertices_map;

      //1) add the root : first check that there is no in edge, second
      //check that it is in the simplified DG, third update the stack.
      while(boost::in_degree(root, F) != 0)
	root = boost::source(*boost::in_edges(root, F).first, F);
      while(!Self::is_leaf(root, F) && !Self::is_internal_vertex(root, F))
	root = boost::target(*boost::out_edges(root, F).first, F);
      vertices.push(root);
      Vertex root_G = boost::add_vertex(G);
      G[root_G] = Self::get_date(root, F);
      *out = root;
      vertices_map.insert(std::make_pair(root, root_G));
		
      //2) visit recursevely the children, do not record the saddles
      //that are in the same set as the current internal vertex, but add his
      //children to the children of the current internal vertex.
      while(!vertices.empty())
	{
	  Vertex v = vertices.top();
	  vertices.pop();
	  Vertex v_G = vertices_map[v];
	  std::list<Vertex> children;
	  Self::incident_vertices(v, F, std::back_inserter(children));
	  typename Union_find::Vertex* uf_v = union_find.find_set(union_find[v]);
	  typename std::list<Vertex>::iterator jt = children.begin();
	  while(jt != children.end())
	    if(*union_find.find_set(union_find[*jt]) == *uf_v)
	      {
		Self::incident_vertices(*jt, F, std::back_inserter(children));
		jt++;
	      }
	    else
	      {
		vertices.push(*jt);
		Vertex child = boost::add_vertex(G);
		G[child] = Self::get_date(*jt, F);
		*out = *jt;
		vertices_map.insert(std::make_pair(*jt, child));
		boost::add_edge(v_G, child, G).second;
		jt++; 
	      }
	}

      return out;
    }

    template <class DateType, class DataType>
    template <class OtherGraph>
    void
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    copy_tree_containing(Vertex root, const Graph& F, OtherGraph& G, const DateType& delta)
    {
      std::vector<Vertex> vertex_map;
      Self::copy_tree_containing(root, F, G, delta, std::back_inserter(vertex_map));
    }

    template <class DateType, class DataType>
    template <class OtherGraph, class OutputIterator>
    OutputIterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    copy(const Graph& F, OtherGraph& G, const DateType& delta, OutputIterator out)
    {
      Union_find union_find;

      //initialize the union find engine
      for(Vertices_iterator it = boost::vertices(F).first; it != boost::vertices(F).second; it++)
	union_find.make_set();

      //if delta is positive, we group the internal vertices together using union-find
      if(delta > 0)
	{
	  std::multimap<DateType, Vertex> date_to_vertex;
	  for(Internal_vertices_iterator it = Self::internal_vertices(F).first; it != Self::internal_vertices(F).second; it++)
	    date_to_vertex.insert(std::make_pair(Self::get_date(*it, F), *it));

	  DateType threshold = date_to_vertex.begin()->first + delta;
	  typename std::multimap<DateType, Vertex>::const_iterator it = date_to_vertex.begin(); 
	  do
	    {
	      typename std::multimap<DateType, Vertex>::const_iterator begin = it;
	      typename std::multimap<DateType, Vertex>::const_iterator end = date_to_vertex.upper_bound(threshold);
	      for(; it != end; it++)
		union_find.union_sets(union_find[(*begin).second], union_find[(*it).second]);
	      threshold += delta;
	    }
	  while(it != date_to_vertex.end());
	}


      //now, we construct the output graph
      std::stack<Vertex> vertices;
      std::map<Vertex, Vertex> vertices_map;

      //1) add the roots
      for(Roots_iterator it = Self::roots(F).first; it != Self::roots(F).second; it++)
	{
	  Vertex u = *it;
	  vertices.push(u);
	  Vertex u_G = boost::add_vertex(G);
	  G[u_G] = Self::get_date(u, F);
	  *out = u;
	  vertices_map.insert(std::make_pair(u, u_G));
	}
	
      //2) visit recursevely the children, do not record the saddles
      //that are in the same set as the current internal vertex, but add his
      //children to the children of the current internal vertex.
      while(!vertices.empty())
	{
	  Vertex v = vertices.top();
	  vertices.pop();
	  Vertex v_G = vertices_map[v];
	  std::list<Vertex> children;
	  Self::incident_vertices(v, F, std::back_inserter(children));
	  typename Union_find::Vertex* uf_v = union_find.find_set(union_find[v]);
	  typename std::list<Vertex>::iterator jt = children.begin();
	  while(jt != children.end())
	    if(*union_find.find_set(union_find[*jt]) == *uf_v)
	      {
		Self::incident_vertices(*jt, F, std::back_inserter(children));
		jt++;
	      }
	    else
	      {
		vertices.push(*jt);
		Vertex child = boost::add_vertex(G);
		G[child] = Self::get_date(*jt, F);
		*out = *jt;
		vertices_map.insert(std::make_pair(*jt, child));
		boost::add_edge(v_G, child, G).second;
		jt++; 
	      }
	}

      return out;
    }

    template <class DateType, class DataType>
    template <class OtherGraph>
    void
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    copy(const Graph& F, OtherGraph& G, const DateType& delta)
    {
      std::vector<Vertex> vertex_map;
      Self::copy(F, G, delta, std::back_inserter(vertex_map));
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Union_find&
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_union_find_for_persistence(Graph& G)
    {
      return boost::get_property(G, boost::graph_name).union_find_persistences;
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Vertex
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    find_basin(Vertex u, Graph& G)
    {
      return Self::get_union_find_for_persistence(G).find_set(Self::get_union_find_for_persistence(G)[u])->get_union_find_index();
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Vertex
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    merge_basins(Vertex u, Vertex v, Graph& G)
    {
      return Self::get_union_find_for_persistence(G).union_sets(Self::get_union_find_for_persistence(G)[u],
								Self::get_union_find_for_persistence(G)[v])->get_union_find_index();
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Vertex
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    merge_basins(Internal_vertex w, Graph& G)
    {
      std::vector<Vertex> children;
      Self::incident_vertices(w, G, std::back_inserter(children));
      assert(children.size() == 2);
      Leaf u;
      if(Self::is_lower_vertex_date(children.front(), children.back(), G))
	{
	  Self::merge_basins(children.back(), w, G);
	  u = Self::merge_basins(children.front(), w, G);
	}
      else
	{
	  Self::merge_basins(children.front(), w, G);
	  u = Self::merge_basins(children.back(), w, G);
	}
	  
      return u;
    }

    template <class DateType, class DataType>
    void
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    rewind_before_merge(Leaf u, Graph& G)
    {
      Self::get_union_find_for_persistence(G).rewind_before_union_sets(Self::get_union_find_for_persistence(G)[u],
								       Self::get_union_find_for_persistence(G)[G[u].internal_vertex_merge]);
    }

    template <class DateType, class DataType>
    typename std::multimap<DateType, typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaf>::const_iterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    leaves_by_persistence_begin(Graph& G)
    {
      return boost::get_property(G, boost::graph_name).leaves_by_persistence.begin();
    }

    template <class DateType, class DataType>
    typename std::multimap<DateType, typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaf>::const_iterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    leaves_by_persistence_end(Graph& G)
    {
      return boost::get_property(G, boost::graph_name).leaves_by_persistence.end();
    }

    template <class DateType, class DataType>
    typename std::multimap<DateType, typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaf>::const_iterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    leaves_by_persistence_lower_bound(const DateType& persistence, Graph& G)
    {
      return boost::get_property(G, boost::graph_name).leaves_by_persistence.lower_bound(persistence);
    }

    template <class DateType, class DataType>
    typename std::multimap<DateType, typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaf>::const_iterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    leaves_by_persistence_lower_bound(Graph& G)
    {
      return Self::leaves_by_persistence_lower_bound(Self::get_persistence_threshold(G), G);
    }

    template <class DateType, class DataType>
    typename std::multimap<DateType, typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaf>::const_iterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    leaves_by_persistence_upper_bound(const DateType& persistence, Graph& G)
    {
      return boost::get_property(G, boost::graph_name).leaves_by_persistence.upper_bound(persistence);
    }

    template <class DateType, class DataType>
    typename std::multimap<DateType, typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaf>::const_iterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    leaves_by_persistence_upper_bound(Graph& G)
    {
      return Self::leaves_by_persistence_upper_bound(Self::get_persistence_threshold(G), G);
    }

    template <class DateType, class DataType>
    const DateType&
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_persistence_threshold(Graph& G)
    {
      return boost::get_property(G, boost::graph_name).persistence_threshold;
    }    

    template <class DateType, class DataType>
    void
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    set_persistence_threshold(const DateType& persistence, Graph& G)
    {     	
      if(persistence > Self::get_persistence_threshold(G))
	for(typename std::multimap<DateType, Leaf>::const_iterator 
	      it =  Self::leaves_by_persistence_lower_bound(G); it != Self::leaves_by_persistence_upper_bound(persistence, G); it++)
	  {
	    Leaf u = (*it).second;
	    Internal_vertex w = G[u].internal_vertex_merge;
	    Self::merge_basins(w, G);
	    G[u].is_persistent_leaf = false;
	    G[w].is_persistent_internal_vertex = false;
	  }	

      else if(persistence < Self::get_persistence_threshold(G))
	for(typename std::multimap<DateType, Leaf>::const_iterator 
	      it = Self::leaves_by_persistence_lower_bound(persistence, G); it != Self::leaves_by_persistence_upper_bound(G); it++)
	  {
	    Leaf u = (*it).second;
	    Internal_vertex w = G[u].internal_vertex_merge;

	    G[u].is_persistent_leaf = true;
	    G[w].is_persistent_internal_vertex = true;

	    Self::rewind_before_merge(u, G);
	  }	

      boost::get_property(G, boost::graph_name).persistence_threshold = persistence;
    }

    template <class DateType, class DataType>
    DateType
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_persistence_of_leaf(Leaf u, Graph& G)
    {
      assert(Self::is_leaf(u, G));
      if(G[u].has_internal_vertex_merge)
	{
	  if(boost::get_property(G, boost::graph_name).is_increasing_order)
	    return Self::get_date(G[u].internal_vertex_merge, G) - Self::get_date(u, G);
	  else
	    return Self::get_date(u, G) - Self::get_date(G[u].internal_vertex_merge, G);
	}
      else
	{
	  if(boost::get_property(G, boost::graph_name).is_increasing_order)
	    {
	      if(std::numeric_limits<DateType>::has_infinity)
		return std::numeric_limits<DateType>::infinity();
	      else
		return std::numeric_limits<DateType>::max();
	    }
	  else
	    {
	      return std::numeric_limits<DateType>::min();
	    }
	    
	}
    }

    template <class DateType, class DataType>
    template <class OutputIterator>
    OutputIterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_finite_persistence_intervals(Graph& G, OutputIterator out)
    {     
      for(typename std::multimap<DateType, Leaf>::const_iterator 
	    it = Self::leaves_by_persistence_upper_bound(G); it != Self::leaves_by_persistence_end(G); it++)
	{
	  if(boost::get_property(G, boost::graph_name).is_increasing_order)
	    *out = std::make_pair(Self::get_date((*it).second, G), Self::get_date((*it).second, G) + (*it).first);
	  else
	    *out = std::make_pair(Self::get_date((*it).second, G), Self::get_date((*it).second, G) - (*it).first);
	}
      return out;
    }

    template <class DateType, class DataType>
    template <class OutputIterator>
    OutputIterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_critical_persistences(Graph& G, OutputIterator out)
    {
      for(typename std::multimap<DateType, Leaf>::const_iterator 
	    it = boost::get_property(G, boost::graph_name).leaves_by_persistence.begin();
	  it != boost::get_property(G, boost::graph_name).leaves_by_persistence.end(); it++)
	*out = (*it).first;
      
      return out;
    }

    template <class DateType, class DataType>
    template <class OutputIterator>
    OutputIterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_leaves_gathered_with(Vertex u, Graph& G, OutputIterator out)
    {
      typename Union_find::Vertex* uf_u = boost::get_property(G, boost::graph_name).union_find_persistences.
	find_set(boost::get_property(G, boost::graph_name).union_find_persistences[u]);

      for(typename Union_find::Independent_set_iterator
	    it = boost::get_property(G, boost::graph_name).union_find_persistences.independent_set_begin(uf_u);
	  it != boost::get_property(G, boost::graph_name).union_find_persistences.independent_set_end(uf_u); it++)
	if(boost::out_degree((*it)->get_union_find_index(), G) == 0)
	  *out = (*it)->get_union_find_index();
	
      
      return out;
    }

    template <class DateType, class DataType>
    template <class OutputIterator>
    OutputIterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_internal_vertices_gathered_with(Vertex u, Graph& G, OutputIterator out)
    {
      typename Union_find::Vertex* uf_u = boost::get_property(G, boost::graph_name).union_find_persistences.
	find_set(boost::get_property(G, boost::graph_name).union_find_persistences[u]);

      for(typename Union_find::Independent_set_iterator
	    it = boost::get_property(G, boost::graph_name).union_find_persistences.independent_set_begin(uf_u);
	  it != boost::get_property(G, boost::graph_name).union_find_persistences.independent_set_end(uf_u); it++)
	if(boost::out_degree((*it)->get_union_find_index(), G) > 0)
	  *out = (*it)->get_union_find_index();
	
      
      return out;
    }

    template <class DateType, class DataType>
    unsigned
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_number_of_leaves_gathered_with(Vertex u, Graph& G)
    {
      std::vector<Vertex> leaves;
      Self::get_leaves_gathered_with(u, G, std::back_inserter(leaves));	
      return leaves.size();
    }

    template <class DateType, class DataType>
    unsigned
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_number_of_internal_vertices_gathered_with(Vertex u, Graph& G)
    {
      std::vector<Vertex> internal_vertices;
      Self::get_internal_vertices_gathered_with(u, G, std::back_inserter(internal_vertices));	
      return internal_vertices.size();
    }

    template <class DateType, class DataType>
    bool
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    is_descendant_of(Vertex u, Vertex v, const Graph& G)
    {
      while(u != v && boost::in_degree(u, G) != 0)
	u = boost::source(*boost::in_edges(u, G).first, G);

      return u == v;
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Vertex
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_root_from_vertex(Vertex u, const Graph& G)
    {
      if(boost::in_degree(u, G) == 0)
	return u;
      else
	return Self::get_root_from_vertex(boost::source(*boost::in_edges(u, G).first, G), G);
    }

    template <class DateType, class DataType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::All_leaves_iterator,
	      typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::All_leaves_iterator>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    all_leaves(const Graph& G)
    {
      return std::make_pair(All_leaves_iterator(Is_leaf(G, false), boost::vertices(G).first, boost::vertices(G).second),
			    All_leaves_iterator(Is_leaf(G, false), boost::vertices(G).second, boost::vertices(G).second));
    }

    template <class DateType, class DataType>
    DataType&
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_data(Vertex u, Graph& G)
    {
      return G[u].data;
    }

    template <class DateType, class DataType>
    const DataType&
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_data(Vertex u, const Graph& G)
    {
      return G[u].data;
    }

    template <class DateType, class DataType>
    const DateType&
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_date(Vertex u, const Graph& G)
    {
      return G[u].date;
    }

    template <class DateType, class DataType>
    unsigned
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_number_of_leaves(const Graph& G)
    {
      return std::distance(Self::leaves(G).first, Self::leaves(G).second);
    }

    template <class DateType, class DataType>
    bool
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    is_leaf(Vertex u, const Graph& G)
    {
      return Is_leaf(G, true)(u);
    }

    template <class DateType, class DataType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaves_iterator,
	      typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaves_iterator>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    leaves(const Graph& G)
    {
      return std::make_pair(Leaves_iterator(Is_leaf(G, true), boost::vertices(G).first, boost::vertices(G).second),
			    Leaves_iterator(Is_leaf(G, true), boost::vertices(G).second, boost::vertices(G).second));
    }

    template <class DateType, class DataType>
    unsigned
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_number_of_internal_vertices(const Graph& G)
    {
      return std::distance(Self::internal_vertices(G).first, Self::internal_vertices(G).second);
    }

    template <class DateType, class DataType>
    bool
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    is_internal_vertex(Vertex u, const Graph& G)
    {
      return Is_internal_vertex(G)(u);
    }

    template <class DateType, class DataType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Internal_vertices_iterator,
	      typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Internal_vertices_iterator>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    internal_vertices(const Graph& G)
    {
      return std::make_pair(Internal_vertices_iterator(Is_internal_vertex(G), boost::vertices(G).first, boost::vertices(G).second),
			    Internal_vertices_iterator(Is_internal_vertex(G), boost::vertices(G).second, boost::vertices(G).second));
    }

    template <class DateType, class DataType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Roots_iterator,
	      typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Roots_iterator>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    roots(const Graph& G)
    {
      return std::make_pair(Roots_iterator(Is_root(G), boost::vertices(G).first, boost::vertices(G).second),
			    Roots_iterator(Is_root(G), boost::vertices(G).second, boost::vertices(G).second));
    }

    template <class DateType, class DataType>
    template <class OutputIterator>
    OutputIterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    incident_vertices(Vertex u, const Graph& G, OutputIterator out)
    {
      std::stack<Internal_vertex> vertices;
      vertices.push(u);
      while(!vertices.empty())
	{
	  Vertex v = vertices.top();
	  vertices.pop();

	  for(Adjacency_iterator it = boost::adjacent_vertices(v, G).first; it != boost::adjacent_vertices(v, G).second; it++)
	    if(boost::out_degree(*it, G) == 0 && G[*it].is_persistent_leaf)
	      *out = *it;
	    else if(boost::out_degree(*it, G) > 0 && G[*it].is_persistent_internal_vertex)
	      *out = *it;
	    else if(boost::out_degree(*it, G) > 0 && !G[*it].is_persistent_internal_vertex)
	      vertices.push(*it);
	}

      return out;
    }

    template <class DateType, class DataType>
    template <class OutputIterator>
    OutputIterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    leaves(Vertex u, const Graph& G, OutputIterator out)
    {
      std::stack<Internal_vertex> vertices;
      vertices.push(u);
      while(!vertices.empty())
	{
	  Vertex v = vertices.top();
	  vertices.pop();

	  std::vector<Vertex> incidences;
	  Self::incident_vertices(v, G, std::back_inserter(incidences));
	  for(unsigned i = 0; i < incidences.size(); i++)
	    if(boost::out_degree(incidences[i], G) == 0 && G[incidences[i]].is_persistent_leaf)
	      *out = incidences[i];
	    else
	      vertices.push(incidences[i]);
	}

      return out;
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Union_find&
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_union_find_for_connected_components(Graph& G)
    {
      return boost::get_property(G, boost::graph_name).union_find_ccs;
    }

    template <class DateType, class DataType>
    void
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    make_connected_component(Vertex u, Graph& G)
    {
      Self::get_union_find_for_connected_components(G).make_set();
      Self::get_union_find_for_persistence(G).make_set();
      boost::get_property(G, boost::graph_name).anchors_map.push_back(u);
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Vertex
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    find_connected_component(Vertex u, Graph& G)
    {
      return Self::get_union_find_for_connected_components(G).find_set(Self::get_union_find_for_connected_components(G)[u])->get_union_find_index();
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Vertex
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    union_connected_components(Vertex u, Vertex v, Graph& G)
    {
      Vertex u_leader = Self::find_connected_component(u, G);
      Vertex v_leader = Self::find_connected_component(v, G);

      //maintain the map from UF leaders to anchors.
      if(Self::is_lower_vertex_date(Self::get_anchor_of(u, G), Self::get_anchor_of(v, G), G))
	Self::set_anchor_of(v, u, G);
      else
	Self::set_anchor_of(u, v, G);
      
      
      return Self::get_union_find_for_connected_components(G).union_sets(Self::get_union_find_for_connected_components(G)[u],
									 Self::get_union_find_for_connected_components(G)[v])->get_union_find_index();
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Vertex 
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::get_anchor_of(Vertex u, Graph& G)
    {
      return boost::get_property(G, boost::graph_name).anchors_map[Self::find_connected_component(u, G)];
    }
    
    template <class DateType, class DataType>
    void
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::set_anchor_of(Vertex u, Vertex v, Graph& G)
    {
      boost::get_property(G, boost::graph_name).anchors_map[Self::find_connected_component(u, G)] = Self::get_anchor_of(v, G);
    }

    template <class DateType, class DataType>
    template <class OutputIterator>
    OutputIterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_critical_levels(Graph& G, OutputIterator out)
    {
      for(Vertices_iterator it = boost::vertices(G).first; boost::vertices(G).second; it++)
	*out = Self::get_date(*it, G);
      return out;
    }

    template <class DateType, class DataType>
    unsigned
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_number_of_connected_components(const DateType& level, Graph& G)
    {
      return std::distance(Self::anchors(level, G).first, Self::anchors(level, G).second);
    }

    template <class DateType, class DataType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Anchors_iterator,
	      typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Anchors_iterator>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    anchors(const DateType& level, Graph& G)
    {
      Union_find uf;
      for(Vertices_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	uf.make_set();

      for(Internal_vertices_iterator it = Self::internal_vertices(G).first; it != Self::internal_vertices(G).second; it++)
	if(Self::is_lower_date(Self::get_date(*it, G), level, G))
	  {
	    std::vector<Vertex> vertices;
	    Self::incident_vertices(*it, G, std::back_inserter(vertices));
	    for(unsigned i = 0; i < vertices.size(); i++)
	      uf.union_sets(uf[*it], uf[vertices[i]]);
	  }

      //union by persistence
      for(Leaves_iterator it = Self::leaves(G).first; it != Self::leaves(G).second; it++)
	{
	  std::vector<Vertex> vertices;
	  Self::get_leaves_gathered_with(*it, G, std::back_inserter(vertices));
	  for(unsigned i = 0; i < vertices.size(); i++)
	    uf.union_sets(uf[*it], uf[vertices[i]]);
	}
      
      std::vector<Vertex> ccs;
      ccs.reserve(boost::num_vertices(G));
      ccs.resize(boost::num_vertices(G));
      for(typename Union_find::Leaders_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++)
	if(uf.get_size_of_independent_set(*it) > 1 || boost::out_degree((*it)->get_union_find_index(), G) == 0)
	  {
	    Vertex anchor = (*it)->get_union_find_index();
	    for(typename Union_find::Independent_set_iterator jt = uf.independent_set_begin(*it); jt != uf.independent_set_end(*it); jt++)
	      if(!Self::is_leaf(anchor, G) && Self::is_leaf((*jt)->get_union_find_index(), G))
		anchor = (*jt)->get_union_find_index();
	      else if(Self::is_lower_date((*jt)->get_union_find_index(), anchor, G))
		anchor = (*jt)->get_union_find_index();
	    
	    //anchor is a leaf or an internal vertex that is isolated
	    assert(Self::is_leaf(anchor, G) || (boost::out_degree(anchor, G) > 0 && uf.get_size_of_independent_set(uf.find_set(uf[anchor])) == 1));

	    for(typename Union_find::Independent_set_iterator jt = uf.independent_set_begin(*it); jt != uf.independent_set_end(*it); jt++)
	      ccs[(*jt)->get_union_find_index()] = anchor;
	  }

      unsigned n = 0;
      unsigned m = 0;
      for(unsigned i = 0; i < ccs.size(); i++)
	{
	  if(ccs[i] == i && boost::out_degree(ccs[i], G) == 0)
	    {
	      m++;
	    }
	  if(ccs[i] == i && Self::is_leaf(ccs[i], G))
	    n++;
	}
      return std::make_pair(Anchors_iterator(Is_anchor(G, level, ccs.begin(), ccs.end()), Self::leaves(G).first, Self::leaves(G).second),
			    Anchors_iterator(Is_anchor(G, level, ccs.begin(), ccs.end()), Self::leaves(G).second, Self::leaves(G).second));
    }

    template <class DateType, class DataType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Tree_vertices_iterator,
	      typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Tree_vertices_iterator>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    tree_vertices(const DateType& level, Vertex u, Graph& G)
    {
      assert(!Self::is_lower_date(level, Self::get_date(u, G), G));
      //can be improved
      Union_find uf;
      for(Vertices_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	uf.make_set();

      for(Internal_vertices_iterator it = Self::internal_vertices(G).first; it != Self::internal_vertices(G).second; it++)
	if(Self::is_lower_date(Self::get_date(*it, G), level, G))
	  {
	    std::vector<Vertex> vertices;
	    Self::incident_vertices(*it, G, std::back_inserter(vertices));
	    for(unsigned i = 0; i < vertices.size(); i++)
	      uf.union_sets(uf[*it], uf[vertices[i]]);
	  }

      //union by persistence
      for(typename Union_find::Leaders_iterator it = boost::get_property(G, boost::graph_name).union_find_persistences.leaders_begin(); 
	  it != boost::get_property(G, boost::graph_name).union_find_persistences.leaders_end(); it++)
	for(typename Union_find::Independent_set_iterator jt = boost::get_property(G, boost::graph_name).union_find_persistences.independent_set_begin(*it);
	    jt != boost::get_property(G, boost::graph_name).union_find_persistences.independent_set_end(*it); jt++)
	  uf.union_sets(uf[(*it)->get_union_find_index()], uf[(*jt)->get_union_find_index()]);
      
      std::vector<Vertex> ccs;
      ccs.reserve(boost::num_vertices(G));
      ccs.resize(boost::num_vertices(G));
      for(typename Union_find::Leaders_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++)
	{
	  Vertex l = (*it)->get_union_find_index();
	  if(uf.find_set(uf[u]) == uf.find_set(*it))
	    l = u;
	  for(typename Union_find::Independent_set_iterator jt = uf.independent_set_begin(*it); jt != uf.independent_set_end(*it); jt++)
	    ccs[(*jt)->get_union_find_index()] = l;
	}

	
      return std::make_pair(Tree_vertices_iterator(Is_in_connected_component(G, u, ccs.begin(), ccs.end()), boost::vertices(G).first, boost::vertices(G).second),
			    Tree_vertices_iterator(Is_in_connected_component(G, u, ccs.begin(), ccs.end()), boost::vertices(G).second, boost::vertices(G).second));
    }

    template <class DateType, class DataType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Connected_component_iterator,
	      typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Connected_component_iterator>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    connected_component(const DateType& level, Vertex u, Graph& G)
    {
      assert(!Self::is_lower_date(level, Self::get_date(u, G), G));
      //can be improved
      Union_find uf;
      for(Vertices_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	uf.make_set();

      for(Internal_vertices_iterator it = Self::internal_vertices(G).first; it != Self::internal_vertices(G).second; it++)
	if(Self::is_lower_date(Self::get_date(*it, G), level, G))
	  {
	    std::vector<Vertex> vertices;
	    Self::incident_vertices(*it, G, std::back_inserter(vertices));
	    for(typename std::vector<Vertex>::const_iterator jt = vertices.begin(); jt != vertices.end(); jt++)
	      {
		uf.union_sets(uf[*it], uf[*jt]);
	      }
	  }

      //union by persistence
      for(Leaves_iterator it = Self::leaves(G).first; it != Self::leaves(G).second; it++)
	{
	  std::vector<Vertex> vertices;
	  Self::get_leaves_gathered_with(*it, G, std::back_inserter(vertices));
	  for(unsigned i = 0; i < vertices.size(); i++)
	    uf.union_sets(uf[*it], uf[vertices[i]]);
	}

      std::vector<Vertex> ccs;
      ccs.reserve(boost::num_vertices(G));
      ccs.resize(boost::num_vertices(G));
      for(typename Union_find::Leaders_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++)
	{
	  Vertex l = (*it)->get_union_find_index();
	  if(uf.find_set(uf[u]) == uf.find_set(*it))
	    l = u;
	  for(typename Union_find::Independent_set_iterator jt = uf.independent_set_begin(*it); jt != uf.independent_set_end(*it); jt++)
	    {
	      ccs[(*jt)->get_union_find_index()] = l;
	    }
	}

      return std::make_pair(Connected_component_iterator(Is_in_connected_component(G, u, ccs.begin(), ccs.end()), Self::all_leaves(G).first, Self::all_leaves(G).second),
			    Connected_component_iterator(Is_in_connected_component(G, u, ccs.begin(), ccs.end()), Self::all_leaves(G).second, Self::all_leaves(G).second));
    }

  }//end namespace CADS

}//end namespace SBL


#endif
