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
       \addPackageComponent{Disconnectivity_forest_traits,
     
       \class T_Disconnectivity_forest_with_persistence_traits
     
       \brief Traits class defining a disconnectivity forest where the persistence of the leaves is considered.

       The functionality are related to:

       \li manipulating the disconnectivity forest, or DF for short (access to leaves, what are in the basins, lowest values, etc...)

       \li modifying the persistence of the DF

       \li modifying the Date threshold of the DF

       Il faut choisir une politique...

       on a deux threshold: pour la persistence, et pour les dates.

       mais on a aussi deux manieres de visiter l'arbre: en regardant sa structure, ou en collectant les clusters

       si on se focalise dans un premier temps uniquement sur la
       structure, on doit pouvoir definir apres les operations sur la
       structure permettant de collecter les donnees qu'on souhaite.

       par example, on modifie la structure avec la persistence et
       avec le threshold de date, puis on collecte les donnees par
       composante connexe.

       Alors que modifier le threshold de date permet de retirer ou
       ajouter des noeuds, la persistence ne fait que modifier les
       arretes (les noeuds "disparaissant" etant rattaches a d'autres noeuds par glissement)


       on peut se fixer sur la persistence (le plus important dans un
       premier temps), puis fournir la possibilite de mettre une
       "barre horizontal" pour couper l'arbre apres avoir fait la
       persistence. Cette "barre" est un parametre optionel des
       methodes d'acces ou requetes sur l'arbre, alors que la
       persistence est intrinseque a l'arbre.

       \tparam DataType blabla (default is bool, cannot be void)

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

      struct Is_internal_vertex;
      //iterate over the internal_vertexs of the disconnectivity forest
      typedef boost::filter_iterator<Is_internal_vertex, Vertices_iterator>  Internal_vertices_iterator;

      struct Is_root;
      //iterate over the roots of the disconnectivity forest
      typedef boost::filter_iterator<Is_root, Vertices_iterator>             Roots_iterator;

      typedef typename Graph_traits::adjacency_iterator                      Adjacency_iterator;

      struct Is_incident_vertex;
      //iterate over the incident vertices of a given vertex in the disconnectivity forest
      typedef boost::filter_iterator<Is_incident_vertex, 
				     Vertices_iterator>                      Incident_vertices_iterator;

      struct Is_anchor;
      //iterate over the roots of the disconnectivity forest
      typedef boost::filter_iterator<Is_anchor, Leaves_iterator>             Anchors_iterator;

      struct Is_in_connected_component;
      //iterate over the roots of the disconnectivity forest
      typedef boost::filter_iterator<Is_in_connected_component, Vertices_iterator> Tree_vertices_iterator;
      //iterate over the roots of the disconnectivity forest
      typedef boost::filter_iterator<Is_in_connected_component, Leaves_iterator>   Connected_component_iterator;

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

      static inline Vertex get_root_from_vertex(Vertex u, const Graph& G);

    public:

      static inline Vertex add_new_leaf(const DateType& date, Graph& G);

      static inline Leaf add_new_leaf(const DataType& data, const DateType& date, Graph& G);

      //connect a vertex to a internal_vertex: u has to be a root
      static inline void connect_vertex(Vertex u, Internal_vertex v, Graph& G);

      //! The returned boolean indicates if a new internal_vertex was
      //! constructed. If not, the highest common internal_vertex between u and
      //! v is returned.
      static inline std::pair<Internal_vertex, bool> connect_leaves(Leaf u, Leaf v, const DateType& date, Graph& G);

      //! Same as before, but insert data in the internal_vertex if a new one is created.
      static inline std::pair<Internal_vertex, bool> connect_leaves(Leaf u, Leaf v, const DataType& data, const DateType& date, Graph& G);


      //! @}
      //! \name Accessing Vertices
      //! @{  

    public:

      static inline std::pair<Leaves_iterator, Leaves_iterator> leaves(const Graph& G);

      static inline std::pair<Internal_vertices_iterator, Internal_vertices_iterator> internal_vertices(const Graph& G);

      static inline std::pair<Roots_iterator, Roots_iterator> roots(const Graph& G);

      static inline std::pair<Incident_vertices_iterator, Incident_vertices_iterator> incident_vertices(Vertex u, const Graph& G);

      //! @}
      //! \name Accessing Connected Components
      //! @{  

    public:

      static inline unsigned get_number_of_connected_components(const DateType& level, const Graph& G);

      static inline std::pair<Anchors_iterator, Anchors_iterator> anchors(const DateType& level, const Graph& G);

      //iterate over the vertices of the tree containing u at the input level
      static inline std::pair<Tree_vertices_iterator, Tree_vertices_iterator> tree_vertices(const DateType& level, Leaf u, const Graph& G);

      //iterate over the leaves of the c.c. containing u at the input level
      static inline std::pair<Connected_component_iterator, Connected_component_iterator> connected_component(const DateType& level, Leaf u, const Graph& G);

      //! @}
      //! \name Persistence
      //! @{  

    private:

      static inline Leaf get_anchor_of_connected_component_dying_at(Internal_vertex w, Graph& G);

    public:

      static inline void set_persistence_threshold(const DateType& persistence, Graph& G);

      //! @}

    };//end class T_Disconnectivity_forest_with_persistence_traits 

    //Implementation

    template <class DateType, class DataType>
    struct T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Vertex_property
      {
	DataType           data;   

	DateType           date;

	bool               is_persistent_leaf;

	bool               is_persistent_internal_vertex;

	std::set<DataType> merged_leaves;

	inline Vertex_property(const DateType& de = 0)
	  : data(),
	    date(de),
	    is_persistent_leaf(false),
	    is_persistent_internal_vertex(false)	    
	{
	}	

	inline Vertex_property(const DataType& da, const DateType& de)
	  : data(da),
	    date(de),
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

	bool               has_persistence_threshold;

	DateType           persistence_threshold;

	std::multimap<DateType, Vertex> internal_vertices_by_persistence;

	Union_find         union_find;

	inline Graph_property_base(void)
	  : has_persistence_threshold(false),
	    persistence_threshold(0),
	    is_initialized_order(false),
	    is_increasing_order(true)
	{
	}

      };//end struct Graph_property_base

    template <class DateType, class DataType>
    struct T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Is_leaf
      {

	const Graph& m_G;

	inline Is_leaf(const Graph& G)
	  : m_G(G)
	{
	}

	inline bool operator()(Leaf u)const
	{
	  return
	    boost::out_degree(u, this->m_G) == 0 &&
	    this->m_G[u].is_persistent_leaf;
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
	    return this->m_G[u].is_persistent_internal_vertex;
	  else
	    {
	      Vertex r = Self::get_root_from_vertex(u, this->m_G);
	      return this->m_G[u].is_persistent_leaf && !this->m_G[r].is_persistent_internal_vertex; 
	    }
	}
      };//end struct Is_root

    template <class DateType, class DataType>
    struct T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Is_incident_vertex
      {

	const Graph& m_G;

	Vertex       m_u;

	inline Is_incident_vertex(const Graph& G, Vertex u)
	  : m_G(G),
	    m_u(u)
	{
	  assert(this->m_G[u].is_persistent_leaf || this->m_G[u].is_persistent_internal_vertex);
	}

	inline bool operator()(Vertex u)const
	{
	  if(this->m_G[this->m_u].is_persistent_leaf)
	    return false;

	  if(!this->m_G[u].is_persistent_leaf && !this->m_G[u].is_persistent_internal_vertex)
	    return false;

	  if(u == this->m_u)
	    return false;
	      
	  while(boost::in_degree(u, this->m_G) > 0 &&
		!this->m_G[u].is_persistent_internal_vertex &&
		u != this->m_u)
	    u = boost::source(*boost::in_edges(u, this->m_G).first, this->m_G);

	  return u == this->m_u;
	}
      };//end struct Is_incident_vertex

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
	  if(this->m_G[u].date != this->m_threshold && 
	     boost::get_property(this->m_G, boost::graph_name).is_increasing_order != (this->m_G[u].date < this->m_threshold))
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
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaf
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    add_new_vertex(const DateType& date, Graph& G, bool is_leaf)
    {
      Vertex u = boost::add_vertex(date, G);
      //I change is_leaf onto is_persistent_leaf, let see what happen
      G[u].is_persistent_leaf = is_leaf;
      G[u].is_persistent_internal_vertex = !is_leaf;

      //originally, it was false, but can we do with (!is_leaf) ?
      //      G[u].is_persistent_internal_vertex = false;

      boost::get_property(G, boost::graph_name).union_find.make_set();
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
      return G[Self::get_root_from_vertex(u, G)].date == date || 
	(G[Self::get_root_from_vertex(u, G)].date < date) == boost::get_property(G, boost::graph_name).is_increasing_order;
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
    void
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    connect_vertex(Vertex u, Internal_vertex v, Graph& G)
    {
      assert(Self::is_ordering_respected(u, G[v].date, G));
      assert(boost::in_degree(u, G) == 0);

      Vertex r_u = Self::get_root_from_vertex(u, G);
      Vertex r_v = Self::get_root_from_vertex(v, G);
      if(r_u != r_v)
	boost::add_edge(v, r_u, G);
    }

    template <class DateType, class DataType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Internal_vertex, bool>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    connect_leaves(Leaf u, Leaf v, const DateType& date, Graph& G)
    {
      Self::initialize_order(G[u].date, date, G);
      Self::initialize_order(G[v].date, date, G);
 
      assert(Self::is_ordering_respected(u, date, G));
      assert(Self::is_ordering_respected(v, date, G));

      Vertex r_u = Self::get_root_from_vertex(u, G);
      Vertex r_v = Self::get_root_from_vertex(v, G);
      if(r_u == r_v)
	return std::make_pair(r_u, false);

      Internal_vertex w = Self::add_new_internal_vertex(date, G);
      Self::connect_vertex(r_u, w, G);
      Self::connect_vertex(r_v, w, G);

      Leaf l = Self::get_anchor_of_connected_component_dying_at(w, G);
      DateType persistence;
      if(G[l].date < date)
	persistence = date - G[l].date;
      else
	persistence = G[l].date - date;
      boost::get_property(G, boost::graph_name).internal_vertices_by_persistence.insert(std::make_pair(persistence, w));

      return std::make_pair(w, true);
    }

    template <class DateType, class DataType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Internal_vertex, bool>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    connect_leaves(Leaf u, Leaf v, const DataType& data, const DateType& date, Graph& G)
    {
      std::pair<Internal_vertex, bool> internal_vertex = Self::connect_leaves(u, v, date, G);
      if(internal_vertex.second)
	G[internal_vertex].data = data;
      return internal_vertex;
    }


    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaf
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_anchor_of_connected_component_dying_at(Internal_vertex w, Graph& G)
    {
      //here, we should find the leaf that leads to the minimal
      //persistence with w that is available. May be we can use an
      //available tag, together with a union find structure dedicated
      //to this work.
      assert(false);
      return w;
    }

    template <class DateType, class DataType>
    void
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    set_persistence_threshold(const DateType& persistence, Graph& G)
    {
      boost::get_property(G, boost::graph_name).persistence_threshold = persistence;
      boost::get_property(G, boost::graph_name).has_persistence_threshold = true;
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
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaves_iterator,
	      typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaves_iterator>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    leaves(const Graph& G)
    {
      return std::make_pair(Leaves_iterator(Is_leaf(G), boost::vertices(G).first, boost::vertices(G).second),
			    Leaves_iterator(Is_leaf(G), boost::vertices(G).second, boost::vertices(G).second));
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
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Incident_vertices_iterator,
	      typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Incident_vertices_iterator>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    incident_vertices(Vertex u, const Graph& G)
    {
      return std::make_pair(Incident_vertices_iterator(Is_incident_vertex(G, u), 
						       boost::vertices(G).first, 
						       boost::vertices(G).second),
			    Incident_vertices_iterator(Is_incident_vertex(G, u), 
						       boost::vertices(G).second, 
						       boost::vertices(G).second));
    }

    template <class DateType, class DataType>
    unsigned
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_number_of_connected_components(const DateType& level, const Graph& G)
    {
      unsigned n = 0;
      for(Leaves_iterator it = Self::leaves(G).first; it != Self::leaves(G).second; it++)
	if(G[*it].date == level || boost::get_property(G, boost::graph_name).is_increasing_order == (G[*it].date < level))
	  n++;

      for(Internal_vertices_iterator it = Self::internal_vertices(G).first; it != Self::internal_vertices(G).second; it++)
	if(G[*it].date == level || boost::get_property(G, boost::graph_name).is_increasing_order == (G[*it].date < level))
	  n -= boost::out_degree(*it, G) - 1;
      
      return n;
    }

    template <class DateType, class DataType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Anchors_iterator,
	      typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Anchors_iterator>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    anchors(const DateType& level, const Graph& G)
    {
      Union_find uf;
      for(Vertices_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	uf.make_set();

      for(Internal_vertices_iterator it = Self::internal_vertices(G).first; it != Self::internal_vertices(G).second; it++)
	if(G[*it].date == level || boost::get_property(G, boost::graph_name).is_increasing_order == (G[*it].date < level))
	  for(Incident_vertices_iterator jt = Self::incident_vertices(*it, G).first; jt != Self::incident_vertices(*it, G).second; jt++)
	    uf.union_sets(uf[*it], uf[*jt]);
      
      std::vector<Vertex> ccs;
      ccs.reserve(boost::num_vertices(G));
      ccs.resize(boost::num_vertices(G));
      for(typename Union_find::Leaders_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++)
	{
	  Vertex anchor = (*it)->get_union_find_index();
	  for(typename Union_find::Independent_set_iterator jt = uf.independent_set_begin(*it); jt != uf.independent_set_end(*it); jt++)
	    if((G[anchor].date == G[(*jt)->get_union_find_index()].date) ||
	       (G[anchor].date > G[(*jt)->get_union_find_index()].date) == boost::get_property(G, boost::graph_name).is_increasing_order)
	      anchor = (*jt)->get_union_find_index();

	  for(typename Union_find::Independent_set_iterator jt = uf.independent_set_begin(*it); jt != uf.independent_set_end(*it); jt++)
	    ccs[(*jt)->get_union_find_index()] = anchor;
	}

	
      return std::make_pair(Anchors_iterator(Is_anchor(G, level, ccs.begin(), ccs.end()), Self::leaves(G).first, Self::leaves(G).second),
			    Anchors_iterator(Is_anchor(G, level, ccs.begin(), ccs.end()), Self::leaves(G).second, Self::leaves(G).second));
    }

    template <class DateType, class DataType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Tree_vertices_iterator,
	      typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Tree_vertices_iterator>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    tree_vertices(const DateType& level, Vertex u, const Graph& G)
    {
      assert(G[u].date == level || boost::get_property(G, boost::graph_name).is_increasing_order == (G[u].date < level));
      //can be improved
      Union_find uf;
      for(Vertices_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	uf.make_set();

      for(Internal_vertices_iterator it = Self::internal_vertices(G).first; it != Self::internal_vertices(G).second; it++)
	if(G[*it].date == level || boost::get_property(G, boost::graph_name).is_increasing_order == (G[*it].date < level))
	  for(Incident_vertices_iterator jt = Self::incident_vertices(*it, G).first; jt != Self::incident_vertices(*it, G).second; jt++)
	    uf.union_sets(uf[*it], uf[*jt]);
      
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
    connected_component(const DateType& level, Vertex u, const Graph& G)
    {
      assert(G[u].date == level || boost::get_property(G, boost::graph_name).is_increasing_order == (G[u].date < level));
      //can be improved
      Union_find uf;
      for(Vertices_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	uf.make_set();

      for(Internal_vertices_iterator it = Self::internal_vertices(G).first; it != Self::internal_vertices(G).second; it++)
	if(G[*it].date == level || boost::get_property(G, boost::graph_name).is_increasing_order == (G[*it].date < level))
	  for(Incident_vertices_iterator jt = Self::incident_vertices(*it, G).first; jt != Self::incident_vertices(*it, G).second; jt++)
	    uf.union_sets(uf[*it], uf[*jt]);
      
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

	
      return std::make_pair(Connected_component_iterator(Is_in_connected_component(G, u, ccs.begin(), ccs.end()), Self::leaves(G).first, Self::leaves(G).second),
			    Connected_component_iterator(Is_in_connected_component(G, u, ccs.begin(), ccs.end()), Self::leaves(G).second, Self::leaves(G).second));
    }

  }//end namespace CADS

}//end namespace SBL


#endif
