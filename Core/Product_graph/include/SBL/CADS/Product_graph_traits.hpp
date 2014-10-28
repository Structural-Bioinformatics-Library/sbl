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
