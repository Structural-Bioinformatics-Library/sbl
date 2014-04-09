#ifndef _SBL_CADS_PRODUCT_GRAPH_TRAITS_HPP_
#define _SBL_CADS_PRODUCT_GRAPH_TRAITS_HPP_

/**
   \file Product_graph_traits.hpp
   \brief Traits clas defining types for a product graph
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#ifndef BOOST_NO_HASH
#define BOOST_NO_HASH
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

namespace SBL
{ 

  namespace CADS
  { 

    //List of classes
    template <class Graph1, class Graph2, class EdgeProperty>
    class T_Vertex_product_graph_traits;
    template <class Graph1, class Graph2, class EdgeProperty>
    class T_Edge_product_graph_traits;

    /**
       \addPackageComponent{Product_graph,
       \class T_Vertex_product_graph_traits
     
       \brief Traits clas defining types for a vertex product graph.

       }
    */
    template <class Graph1, class Graph2 = Graph1, class EdgeProperty = boost::no_property>
    class T_Vertex_product_graph_traits
    {  

    public:

      typedef T_Vertex_product_graph_traits<Graph1, Graph2, EdgeProperty> Self;

      typedef Graph1                                               Graph_1;

      typedef Graph2                                               Graph_2;

      typedef boost::graph_traits<Graph1>                          Graph_1_traits;

      typedef boost::graph_traits<Graph2>                          Graph_2_traits;

      typedef typename Graph_1_traits::vertex_descriptor           Element_type_1;

      typedef typename Graph_2_traits::vertex_descriptor           Element_type_2;

      struct Product_graph_vertex_property
      {  
	Element_type_1 element_1;
	Element_type_2 element_2;
      };

      typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				    Product_graph_vertex_property, EdgeProperty>  Product_graph;

    };//end class T_Vertex_product_graph_traits

    /**
       \addPackageComponent{Product_graph,
       \class T_Edge_product_graph_traits
     
       \brief Traits clas defining types for an edge product graph.

       }
    */
    template <class Graph1, class Graph2 = Graph1, class EdgeProperty = boost::no_property>
    class T_Edge_product_graph_traits
    {  

    public:

      typedef T_Edge_product_graph_traits<Graph1, Graph2, EdgeProperty> Self;

      typedef Graph1                                               Graph_1;

      typedef Graph2                                               Graph_2;

      typedef boost::graph_traits<Graph1>                          Graph_1_traits;

      typedef boost::graph_traits<Graph2>                          Graph_2_traits;

      typedef typename Graph_1_traits::edge_descriptor             Element_type_1;

      typedef typename Graph_2_traits::edge_descriptor             Element_type_2;

      struct Product_graph_vertex_property
      {  
	Element_type_1 element_1;
	Element_type_2 element_2;
      };

      typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				    Product_graph_vertex_property, EdgeProperty>  Product_graph;

    };//end class T_Edge_product_graph_traits

  }//end namespace CADS
  
}//end namespace SBL

#endif
