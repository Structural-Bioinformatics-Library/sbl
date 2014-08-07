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

      struct Vertex_property;

      typedef boost::no_property                                             Edge_property;

      struct Graph_property_base;

      typedef boost::property<boost::graph_name_t, Graph_property_base>      Graph_property;

      typedef boost::adjacency_list<boost::vecS, boost::vecS,
				    boost::bidirectionalS, Vertex_property,
				    Edge_property,
				    Graph_property>                          Graph;

      typedef boost::graph_traits<Graph>                                     Graph_traits;

      typedef typename Graph_traits::vertex_descriptor                       Leaf;

      typedef typename Graph_traits::vertex_descriptor                       Connexion;

      typedef typename Graph_traits::edge_descriptor                         Edge;

      typedef typename Graph_traits::vertex_iterator                         Vertices_iterator;

      struct Is_leaf;
      //iterate over the leaves of the disconnectivity forest
      typedef boost::filter_iterator<Is_leaf, Vertices_iterator>             Leaves_iterator;

      struct Is_connexion;
      //iterate over the connexions of the disconnectivity forest
      typedef boost::filter_iterator<Is_connexion, Vertices_iterator>        Connexions_iterator;

      struct Is_root;
      //iterate over the roots of the disconnectivity forest
      typedef boost::filter_iterator<Is_root, Vertices_iterator>             Roots_iterator;

      //! \name Construction
      //! @{  

    public:

      static inline Leaf add_new_leaf(const DateType& date, Graph& G);

      static inline Leaf add_new_leaf(const DataType& data, const DateType& date, Graph& G);

      //! The returned boolean indicates if a new connexion was
      //! constructed. If not, the highest common connexion between u and
      //! v is returned.
      static inline std::pair<Connexion, bool> connect_leaves(Leaf u, Leaf v, const DateType& date, Graph& G);

      //! Same as before, but insert data in the connexion if a new one is created.
      static inline std::pair<Connexion, bool> connect_leaves(Leaf u, Leaf v, const DataType& data, const DateType& date, Graph& G);

      static inline void set_persistence_threshold(const DateType& persistence, Graph& G);

      //! @}
      //! \name Accessors
      //! @{  

    public:

      static inline Connexion get_highest_connexion(Leaf u, const Graph& G);

      static inline unsigned get_number_of_connected_components(const Graph& G);

      //! @}
      //! \name Queries
      //! @{  

    public:

      

      //! @}
      //! \name Traversals
      //! @{  

    public:

      static inline Leaves_iterator leaves_begin(const Graph& G);

      static inline Leaves_iterator leaves_end(const Graph& G);

      static inline Connexions_iterator connexions_begin(const Graph& G);

      static inline Connexions_iterator connexions_end(const Graph& G);

      static inline Roots_iterator roots_begin(const Graph& G);

      static inline Roots_iterator roots_end(const Graph& G);

      //! @}

    };//end class T_Disconnectivity_forest_with_persistence_traits 

    //Implementation

    template <class DateType, class DataType>
    struct T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Vertex_property
      {
	DataType           data;   

	DateType           date;

	bool               has_data;

	bool               is_leaf;

	bool               is_connexion;

	std::set<DataType> merged_minima;

	inline Vertex_property(const DateType& de = 0)
	  : data(),
	    date(de),
	    has_data(false),
	    is_leaf(false),
	    is_connexion(false)	    
	{
	}	

	inline Vertex_property(const DataType& da, const DateType& de)
	  : data(da),
	    date(de),
	    has_data(true),
	    is_leaf(false),
	    is_connexion(false)	    
	{
	}	

      };//end struct Vertex_property

    template <class DateType, class DataType>
    struct T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Graph_property_base
      {

	unsigned           nb_cc;

	bool               is_initialized_order;

	bool               is_increasing_order;

	bool               has_persistence_threshold;

	DateType           persistence_threshold;

	std::multimap<DateType, Edge> edges_by_persistence;

	inline Graph_property_base(void)
	  : nb_cc(0),
	    has_persistence_threshold(false),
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
	    boost::out_degree(u, this->m_G) == 0;
	}
      };//end struct Is_leaf

    template <class DateType, class DataType>
    struct T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Is_connexion
      {

	const Graph& m_G;

	inline Is_connexion(const Graph& G)
	  : m_G(G)
	{
	}

	inline bool operator()(Leaf u)const
	{
	  return 
	    boost::out_degree(u, this->m_G) != 0;
	}
      };//end struct Is_connexion

    template <class DateType, class DataType>
    struct T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Is_root
      {

	const Graph& m_G;

	inline Is_root(const Graph& G)
	  : m_G(G)
	{
	}

	inline bool operator()(Leaf u)const
	{
	  return boost::in_degree(u, this->m_G) == 0;
	}
      };//end struct Is_root
    
    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaf
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    add_new_leaf(const DateType& date, Graph& G)
    {
      Leaf u = boost::add_vertex(date, G);
      G[u].is_leaf = true;
      G[u].is_connexion = false;

      boost::get_property(G, boost::graph_name).nb_cc++;

      return u;
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaf
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    add_new_leaf(const DataType& data, const DateType& date, Graph& G)
    {
      Leaf u = boost::add_vertex(Vertex_property(data, date), G);
      G[u].is_leaf = true;
      G[u].is_connexion = false;

      boost::get_property(G, boost::graph_name).nb_cc++;

      return u;
    }

    template <class DateType, class DataType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Connexion, bool>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    connect_leaves(Leaf u, Leaf v, const DateType& date, Graph& G)
    {
      if(!boost::get_property(G, boost::graph_name).is_initialized_order)
	{
	  if(G[u].date != date)
	    {
	      boost::get_property(G, boost::graph_name).is_increasing_order = G[u].date < date;
	      boost::get_property(G, boost::graph_name).is_initialized_order = true;
	    }
	  else if(G[v].date != date)
	    {
	      boost::get_property(G, boost::graph_name).is_increasing_order = G[v].date < date;
	      boost::get_property(G, boost::graph_name).is_initialized_order = true;
	    }
	}

      assert(G[u].date == date || (G[u].date < date) == boost::get_property(G, boost::graph_name).is_increasing_order);
      assert(G[v].date == date || (G[v].date < date) == boost::get_property(G, boost::graph_name).is_increasing_order);

      Connexion s_u = Self::get_highest_connexion(u, G);
      Connexion s_v = Self::get_highest_connexion(v, G);
      if(s_u == s_v)
	return std::make_pair(s_u, false);

      Leaf w = boost::add_vertex(date, G);
      G[w].is_leaf = false;
      G[w].is_connexion = true;
      DateType persistence_uw;
      if(G[u].date <= date)
	persistence_uw = date - G[u].date;
      else
	persistence_uw = G[u].date - date;
      boost::get_property(G, boost::graph_name).edges_by_persistence.
	insert(std::make_pair(persistence_uw, boost::add_edge(w, s_u, G).first));

      DateType persistence_vw;
      if(G[v].date <= date)
	persistence_vw = date - G[v].date;
      else
	persistence_vw = G[v].date - date;

      boost::get_property(G, boost::graph_name).edges_by_persistence.
	insert(std::make_pair(persistence_vw, boost::add_edge(w, s_v, G).first));

      boost::get_property(G, boost::graph_name).nb_cc--;
      return std::make_pair(w, true);
    }

    template <class DateType, class DataType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Connexion, bool>
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    connect_leaves(Leaf u, Leaf v, const DataType& data, const DateType& date, Graph& G)
    {
      std::pair<Connexion, bool> connexion = Self::connect_leaves(u, v, date, G);
      if(connexion.second)
	G[connexion].data = data;
      return connexion;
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
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Connexion
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_highest_connexion(Leaf u, const Graph& G)
    {
      if(boost::in_degree(u, G) == 0)
	return u;
      else
	return Self::get_highest_connexion(boost::source(*boost::in_edges(u, G).first, G), G);
    }

    template <class DateType, class DataType>
    unsigned
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    get_number_of_connected_components(const Graph& G)
    {
      return boost::get_property(G, boost::graph_name).nb_cc;
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaves_iterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    leaves_begin(const Graph& G)
    {
      return Leaves_iterator(Is_leaf(G), boost::vertices(G).first, boost::vertices(G).second);
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Leaves_iterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    leaves_end(const Graph& G)
    {
      return Leaves_iterator(Is_leaf(G), boost::vertices(G).second, boost::vertices(G).second);
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Connexions_iterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    connexions_begin(const Graph& G)
    {
      return Connexions_iterator(Is_connexion(G), boost::vertices(G).first, boost::vertices(G).second);
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Connexions_iterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    connexions_end(const Graph& G)
    {
      return Connexions_iterator(Is_connexion(G), boost::vertices(G).second, boost::vertices(G).second);
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Roots_iterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    roots_begin(const Graph& G)
    {
      return Roots_iterator(Is_root(G), boost::vertices(G).first, boost::vertices(G).second);
    }

    template <class DateType, class DataType>
    typename T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::Roots_iterator
    T_Disconnectivity_forest_with_persistence_traits<DateType, DataType>::
    roots_end(const Graph& G)
    {
      return Roots_iterator(Is_root(G), boost::vertices(G).second, boost::vertices(G).second);
    }


  }//end namespace CADS

}//end namespace SBL


#endif
