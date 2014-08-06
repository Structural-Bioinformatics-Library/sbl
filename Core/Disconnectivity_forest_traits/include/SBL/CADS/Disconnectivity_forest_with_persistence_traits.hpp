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
    template <class DataType, class DateType> class  T_Disconnectivity_forest_with_persistence_traits;
 
    /**
       \addPackageComponent{Disconnectivity_forest_traits,
     
       \class T_Disconnectivity_forest_with_persistence_traits
     
       \brief Traits class defining a disconnectivity forest where the persistence of the leaves is considered.

       \tparam VertexProperty Information attached to the vertices (default is Directed_acyclic_graph_default_property).

       \tparam EdgeProperty Information attached to the edges (default is Directed_acyclic_graph_default_property).
       }
    */
    template <class DataType, class DateType>
    class T_Disconnectivity_forest_with_persistence_traits
    {

      //Types

    public:

      typedef T_Disconnectivity_forest_with_persistence_traits<DataType, 
							       DateType>     Self;

      struct Vertex_property;

      typedef boost::no_property Edge_property;

      typedef boost::property<boost::graph_name_t, DateType> Graph_property;

      typedef boost::adjacency_list<boost::vecS, boost::vecS,
				    boost::bidirectionalS, Vertex_property,
				    Edge_property,
				    Graph_property>                          Graph;

      typedef boost::graph_traits<Graph>                                     Graph_traits;

      typedef typename Graph_traits::vertex_descriptor                       Basin;

      typedef typename Graph_traits::vertex_descriptor                       Saddle;

      //! \name Construction
      //! @{  

    public:

      static inline Basin add_new_basin(const DataType& data, Graph& G);

      //! The returned boolean indicates if a new saddle was
      //! constructed. If not, the highest common saddle between u and
      //! v is returned.
      static inline std::pair<Saddle, bool> merge_basins(Basin u, Basin v, Graph& G);

      //! Same as before, but insert data in the saddle if a new one is created.
      static inline std::pair<Saddle, bool> merge_basins(Basin u, Basin v, const DataType& data, Graph& G);

      //! \name Accessors
      //! @{  

    public:

      static inline Saddle get_highest_saddle(Basin u, const Graph& G);

      //! @}

    };//end class T_Disconnectivity_forest_with_persistence_traits 

    //Implementation

    template <class DataType, class DateType>
    struct T_Disconnectivity_forest_with_persistence_traits<DataType, DateType>::Vertex_property
      {
	DataType           data;   

	bool               is_minimum;

	bool               is_saddle;

	std::set<DataType> merged_minima;

	inline Vertex_property(const DataType& d = DataType())
	  : data(d),
	    is_minimum(false),
	    is_saddle(false),
	{
	}	
      };//end struct Vertex_property

    template <class DataType, class DateType>
    typename T_Disconnectivity_forest_with_persistence_traits<DataType, DateType>::Basin
    T_Disconnectivity_forest_with_persistence_traits<DataType, DateType>::
    add_new_basin(const DataType& data, Graph& G)
    {
      Basin u = boost::add_vertex(data, G);
      G[u].is_minimum = true;
      G[u].is_saddle = false;
      return u;
    }

    template <class DataType, class DateType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DataType, DateType>::Saddle, bool>
    T_Disconnectivity_forest_with_persistence_traits<DataType, DateType>::
    merge_basins(Basin u, Basin v, Graph& G)
    {
      Saddle s_u = Self::get_highest_saddle(u, G);
      Saddle s_v = Self::get_highest_saddle(v, G);
      if(s_u == s_v)
	return std::make_pair(s_u, false);

      Basin w = boost::add_vertex(G);
      G[w].is_minimum = false;
      G[w].is_saddle = false;
      boost::add_edge(w, s_u, G);
      boost::add_edge(w, s_v, G);
      return std::make_pair(w, true);
    }

    template <class DataType, class DateType>
    std::pair<typename T_Disconnectivity_forest_with_persistence_traits<DataType, DateType>::Saddle, bool>
    T_Disconnectivity_forest_with_persistence_traits<DataType, DateType>::
    merge_basins(Basin u, Basin v, const DataType& data, Graph& G)
    {
      std::pair<Saddle, bool> saddle = Self::merge_basins(u, v, G);
      if(saddle.second)
	G[saddle].data = data;
      return saddle;
    }

    template <class DataType, class DateType>
    typename T_Disconnectivity_forest_with_persistence_traits<DataType, DateType>::Saddle
    T_Disconnectivity_forest_with_persistence_traits<DataType, DateType>::
    get_highest_saddle(Basin u, const Graph& G)
    {
      if(boost::in_degree(u, G) == 0)
	return u;
      else
	return Self::get_highest_saddle(boost::source(*boost::in_edges(u, G).first, G), G);
    }


  }//end namespace CADS

}//end namespace SBL


#endif
