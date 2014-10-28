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
#ifndef _SBL_CADS_PRODUCT_GRAPH_BUILDER_HPP_
#define _SBL_CADS_PRODUCT_GRAPH_BUILDER_HPP_

/**
   \file Product_graph_builder.hpp
   \brief Builder class for product graphs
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
    class Is_product_vertex_default;
    class Is_product_edge_default;
    template <class ProductGraphTraits, class IsProductVertex, class IsProductEdge>
    class T_Product_graph_builder;
    template <class ProductGraphTraits, class IsProductVertex, class IsProductEdge>
    class T_Vertex_product_graph_builder;
    template <class ProductGraphTraits, class IsProductVertex, class IsProductEdge>
    class T_Edge_product_graph_builder;

    /**
       \addPackageComponent{Product_graph,
       \class Is_product_vertex_default
     
       \brief Default functor for product vertex always returning true.

       }
    */
    class Is_product_vertex_default
    {  
    public:
      template <class Element1, class Element2, class Graph1, class Graph2>
      inline bool operator()(Element1 e1, Element2 e2, const Graph1& G1, const Graph2& G2)const;

    };//end class Is_product_vertex_default

    /**
       \addPackageComponent{Product_graph,
       \class Is_product_edge_default
     
       \brief Default functor for product edge always returning true.

       }
    */
    class Is_product_edge_default
    {  
    public:
      template <class Element1, class Element2, class Graph1, class Graph2>
      inline bool operator()(Element1 e11, Element1 e12, Element2 e21, Element2 e22, const Graph1& G1, const Graph2& G2)const;

    };//end class Is_product_edge_default

    /**
       \addPackageComponent{Product_graph,
       \class T_Product_graph_builder
     
       \brief  Builder class for product graphs.

       }
    */
    template <class ProductGraphTraits, 
	      class IsProductVertex = Is_product_vertex_default, 
	      class IsProductEdge = Is_product_edge_default>
    class T_Product_graph_builder
    {  

    public:

      typedef T_Product_graph_builder<ProductGraphTraits,
				      IsProductVertex, 
				      IsProductEdge>                Self;

      typedef typename ProductGraphTraits::Graph_1                  Graph_1;

      typedef typename ProductGraphTraits::Graph_2                  Graph_2;

      typedef typename ProductGraphTraits::Product_graph            Product_graph;

    private:           

      typedef boost::graph_traits<Product_graph>                    Product_graph_traits_base;

      typedef typename Product_graph_traits_base::vertex_descriptor Product_vertex;

      typedef typename Product_graph_traits_base::vertex_iterator   Product_vertices_iterator;

    public:

      template <class InputIterator1, class InputIterator2>
      inline void operator()(InputIterator1 begin1, InputIterator1 end1, InputIterator2 begin2, InputIterator2 end2,
			     const Graph_1& G1, const Graph_2& G2, Product_graph& P,
			     const IsProductVertex& is_vertex = IsProductVertex(),
			     const IsProductEdge& is_edge = IsProductEdge())const;

    };//end class T_Product_graph_builder

    /**
       \addPackageComponent{Product_graph,
       \class T_Vertex_product_graph_builder
     
       \brief  Builder class for vertex product graphs.

       }
    */
    template <class ProductGraphTraits, 
	      class IsProductVertex = Is_product_vertex_default, 
	      class IsProductEdge = Is_product_edge_default>
    class T_Vertex_product_graph_builder : private T_Product_graph_builder<ProductGraphTraits, IsProductVertex, IsProductEdge>
    {  

    public:

      typedef T_Vertex_product_graph_builder<ProductGraphTraits,
					     IsProductVertex, 
					     IsProductEdge>          Self;

      typedef T_Product_graph_builder<ProductGraphTraits,
				      IsProductVertex,
				      IsProductEdge>                 Base;

      typedef typename ProductGraphTraits::Graph_1                  Graph_1;

      typedef typename ProductGraphTraits::Graph_2                  Graph_2;

      typedef typename ProductGraphTraits::Product_graph            Product_graph;

    public:

      inline void operator()(const Graph_1& G1, const Graph_2& G2, Product_graph& P,
			     const IsProductVertex& is_vertex = IsProductVertex(),
			     const IsProductEdge& is_edge = IsProductEdge())const;

    };//end class T_Vertex_product_graph_builder

    /**
       \addPackageComponent{Product_graph,
       \class T_Edge_product_graph_builder
     
       \brief  Builder class for edge product graphs.

       }
    */
    template <class ProductGraphTraits, 
	      class IsProductVertex = Is_product_vertex_default, 
	      class IsProductEdge = Is_product_edge_default>
    class T_Edge_product_graph_builder : private T_Product_graph_builder<ProductGraphTraits, IsProductVertex, IsProductEdge>
    {  

    public:

      typedef T_Edge_product_graph_builder<ProductGraphTraits,
					   IsProductVertex, 
					   IsProductEdge>          Self;

      typedef T_Product_graph_builder<ProductGraphTraits,
				      IsProductVertex,
				      IsProductEdge>                 Base;

      typedef typename ProductGraphTraits::Graph_1                  Graph_1;

      typedef typename ProductGraphTraits::Graph_2                  Graph_2;

      typedef typename ProductGraphTraits::Product_graph            Product_graph;

    public:

      inline void operator()(const Graph_1& G1, const Graph_2& G2, Product_graph& P,
			     const IsProductVertex& is_vertex = IsProductVertex(),
			     const IsProductEdge& is_edge = IsProductEdge())const;

    };//end class T_Edge_product_graph_builder

    //Implementation

    template <class Element1, class Element2, class Graph1, class Graph2>
    bool
    Is_product_vertex_default::
    operator()(Element1 e1, Element2 e2, const Graph1& G1, const Graph2& G2)const
    {  
      return true;
    }

    template <class Element1, class Element2, class Graph1, class Graph2>
    bool
    Is_product_edge_default::
    operator()(Element1 e11, Element1 e12, Element2 e21, Element2 e22, const Graph1& G1, const Graph2& G2)const
    {  
      return true;
    }

    template <class ProductGraphTraits, class IsProductVertex, class IsProductEdge>
    template <class InputIterator1, class InputIterator2>
    void
    T_Product_graph_builder<ProductGraphTraits, IsProductVertex, IsProductEdge>::
    operator()(InputIterator1 begin1, InputIterator1 end1, InputIterator2 begin2, InputIterator2 end2,
	       const Graph_1& G1, const Graph_2& G2, Product_graph& P,
	       const IsProductVertex& is_vertex, const IsProductEdge& is_edge)const
    {  
      for(InputIterator1 it1 = begin1; it1 != end1; it1++)
	for(InputIterator2 it2 = begin2; it2 != end2; it2++)
	  if(is_vertex(*it1, *it2, G1, G2))
	    {  
	      Product_vertex v = boost::add_vertex(P);
	      P[v].element_1 = *it1;
	      P[v].element_2 = *it2;
	    }

      for(Product_vertices_iterator it = boost::vertices(P).first; it != boost::vertices(P).second; it++)
	for(Product_vertices_iterator jt = it; jt != boost::vertices(P).second; jt++)
	  if(it != jt && is_edge(P[*it].element_1, P[*jt].element_1, P[*it].element_2, P[*jt].element_2, G1, G2))
	    boost::add_edge(*it, *jt, P);	  
    }

    template <class ProductGraphTraits, class IsProductVertex, class IsProductEdge>
    void
    T_Vertex_product_graph_builder<ProductGraphTraits, IsProductVertex, IsProductEdge>::
    operator()(const Graph_1& G1, const Graph_2& G2, Product_graph& P,
	       const IsProductVertex& is_vertex, const IsProductEdge& is_edge)const
    {  
      Base::operator()(boost::vertices(G1).first, boost::vertices(G1).second, 
		       boost::vertices(G2).first, boost::vertices(G2).second,
		       G1, G2, P,
		       is_vertex, is_edge);
    }

    template <class ProductGraphTraits, class IsProductVertex, class IsProductEdge>
    void
    T_Edge_product_graph_builder<ProductGraphTraits, IsProductVertex, IsProductEdge>::
    operator()(const Graph_1& G1, const Graph_2& G2, Product_graph& P,
	       const IsProductVertex& is_vertex, const IsProductEdge& is_edge)const
    {  
      Base::operator()(boost::edges(G1).first, boost::edges(G1).second, 
		       boost::edges(G2).first, boost::edges(G2).second, 
		       G1, G2, P,
		       is_vertex, is_edge);
    }

  }//end namespace CADS

}//end namespace SBL

#endif
