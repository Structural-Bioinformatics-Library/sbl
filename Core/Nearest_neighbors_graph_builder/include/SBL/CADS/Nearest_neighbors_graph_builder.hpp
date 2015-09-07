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
#ifndef _SBL_CADS_NEAREST_NEIGHBORS_GRAPH_BUILDER_HPP_
#define _SBL_CADS_NEAREST_NEIGHBORS_GRAPH_BUILDER_HPP_

/**
   \file Nearest_neighbors_graph_builder.hpp
   \brief Builder for nearest neighbors graphs.
   \author A. Roth
   \details
   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include<boost/graph/adjacency_list.hpp>
#endif

namespace SBL
{

  namespace CADS
  {

    //List of classes
    class Nearest_neighbors_graph_builder;
    class Nearest_neighbors_graph_builder_with_edge_weight;

    /**
       \sbl_add_package_main_class{Nearest_neighbors_graph_builder, Nearest_neighbors_graph_builder,
       Builder for nearest neighbors graphs.,
       \details ...
       }
    */
    class Nearest_neighbors_graph_builder{

      //Types

    public:

      typedef Nearest_neighbors_graph_builder                                Self;  

      //Functor

    public:

      //Clear G and fill it with data in the input range
      //requierments:
      //-- G is a boost graph such that: 
      //-- -- VertexProperty can be initialized with the input data, 
      template<class InputIterator, class Graph>
      inline void operator()(InputIterator begin, InputIterator end, Graph& G)const;

      template<class Vertex, class NearestNeighborsQuery, class Graph>
      inline void operator()(Vertex u, NearestNeighborsQuery& query, Graph& G)const;

      //Clear edges of G and build the edges of G based on the input query and vertices of G
      //requierments:
      //-- NearestNeighborsQuery is a query such that: 
      //-- -- points of NearestNeighborsQuery are vertices of G,
      //-- -- there is an operator taking a point and returning the nearest neighbors in an output iterator
      //-- -- there is a get_distance method computing the distance between two points 
      template<class NearestNeighborsQuery, class Graph>
      inline void operator()(NearestNeighborsQuery& query, Graph& G)const;

      //Building

    private:

      template <class Vertex, class InputIterator, class NearestNeighborsQuery, class Graph>
      inline void build_edges(Vertex u, InputIterator begin, InputIterator end, NearestNeighborsQuery& query, Graph& G)const;
  
    };//end class Nearest_neighbors_graph_builder

    /**
       \sbl_add_package_main_class{Nearest_neighbors_graph_builder, Nearest_neighbors_graph_builder_with_edge_weight,
       Builder for nearest neighbors graphs.,
       \details ...
       }
    */
    class Nearest_neighbors_graph_builder_with_edge_weight{

      //Types

    public:

      typedef Nearest_neighbors_graph_builder_with_edge_weight                                Self;  

      //Functor

    public:

      //Clear G and fill it with data in the input range
      //requierments:
      //-- G is a boost graph such that: 
      //-- -- VertexProperty can be initialized with the input data, 
      template<class InputIterator, class Graph>
      inline void operator()(InputIterator begin, InputIterator end, Graph& G)const;

      template<class Vertex, class NearestNeighborsQuery, class Graph>
      inline void operator()(Vertex u, NearestNeighborsQuery& query, Graph& G)const;

      //Clear edges of G and build the edges of G based on the input query and vertices of G
      //requierments:
      //-- G is a boost graph such that: 
      //-- -- EdgeProperty has the boost::edge_weight property, 
      //-- NearestNeighborsQuery is a query such that: 
      //-- -- points of NearestNeighborsQuery are vertices of G,
      //-- -- there is an operator taking a point and returning the nearest neighbors in an output iterator
      //-- -- there is a get_distance method computing the distance between two points 
      template<class NearestNeighborsQuery, class Graph>
      inline void operator()(NearestNeighborsQuery& query, Graph& G)const;

      //Building

    private:

      template <class Vertex, class InputIterator, class NearestNeighborsQuery, class Graph>
      inline void build_edges(Vertex u, InputIterator begin, InputIterator end, NearestNeighborsQuery& query, Graph& G)const;
  
    };//end class Nearest_neighbors_graph_builder_with_edge_weight

    //Implementation

    template<class InputIterator, class Graph>
    void Nearest_neighbors_graph_builder::
    operator()(InputIterator begin, InputIterator end, Graph& G)const
    {
      G.clear();
      for(InputIterator it = begin; it != end; it++)
	boost::add_vertex(*it, G);
    }

    template<class Vertex, class NearestNeighborsQuery, class Graph>
    void Nearest_neighbors_graph_builder::
    operator()(Vertex u, NearestNeighborsQuery& query, Graph& G)const
    {
      std::list<typename boost::graph_traits<Graph>::vertex_descriptor> vertices;
      query(u, false, std::back_inserter(vertices));
      this->build_edges(u, vertices.begin(), vertices.end(), query, G);
    }

    template<class NearestNeighborsQuery, class Graph>
    void Nearest_neighbors_graph_builder::
    operator()(NearestNeighborsQuery& query, Graph& G)const
    {
      for(typename boost::graph_traits<Graph>::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	boost::clear_vertex(*it, G);

      query.clear();
      query.insert(boost::vertices(G).first, boost::vertices(G).second);

      for(typename boost::graph_traits<Graph>::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	(*this)(*it, query, G);
    }

    template<class Vertex, class InputIterator, class NearestNeighborsQuery, class Graph>
    void Nearest_neighbors_graph_builder::
    build_edges(Vertex u, InputIterator begin, InputIterator end, NearestNeighborsQuery& query, Graph& G)const
    {
      for(InputIterator it = begin; it != end; it++)
	if(u != *it && !boost::edge(u, *it, G).second && !boost::edge(*it, u, G).second)
	  boost::add_edge(u, *it, G);
    }

    template<class InputIterator, class Graph>
    void Nearest_neighbors_graph_builder_with_edge_weight::
    operator()(InputIterator begin, InputIterator end, Graph& G)const
    {
      G.clear();
      for(InputIterator it = begin; it != end; it++)
	boost::add_vertex(*it, G);
	
    }

    template<class Vertex, class NearestNeighborsQuery, class Graph>
    void Nearest_neighbors_graph_builder_with_edge_weight::
    operator()(Vertex u, NearestNeighborsQuery& query, Graph& G)const
    {
      std::list<typename boost::graph_traits<Graph>::vertex_descriptor> vertices;
      query(u, false, std::back_inserter(vertices));
      this->build_edges(u, vertices.begin(), vertices.end(), query, G);
    }

    template<class NearestNeighborsQuery, class Graph>
    void Nearest_neighbors_graph_builder_with_edge_weight::
    operator()(NearestNeighborsQuery& query, Graph& G)const
    {
      for(typename boost::graph_traits<Graph>::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	boost::clear_vertex(*it, G);

      query.clear();
      query.insert(boost::vertices(G).first, boost::vertices(G).second);

      for(typename boost::graph_traits<Graph>::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	(*this)(*it, query, G);
    }

    template<class Vertex, class InputIterator, class NearestNeighborsQuery, class Graph>
    void Nearest_neighbors_graph_builder_with_edge_weight::
    build_edges(Vertex u, InputIterator begin, InputIterator end, NearestNeighborsQuery& query, Graph& G)const
    {
      for(InputIterator it = begin; it != end; it++)
	if(u != *it && !boost::edge(u, *it, G).second && !boost::edge(*it, u, G).second)
	  {
	    typename boost::graph_traits<Graph>::edge_descriptor e = boost::add_edge(u, *it, G).first;
	    boost::put(boost::edge_weight, G, e, query.get_distance(u, *it));
	  }
    }
    

  }//end namespace CADS

}//end namespace SBL
  
#endif
