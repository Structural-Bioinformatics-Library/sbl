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
#ifndef _SBL_GT_NEAREST_NEIGHBORS_GRAPH_BUILDER_HPP_
#define _SBL_GT_NEAREST_NEIGHBORS_GRAPH_BUILDER_HPP_

/**
   \file Nearest_neighbors_graph_builder.hpp
   \brief Builder for nearest neighbors graphs.
   \author A. Roth
   \details
   <b>Namespace</b>: GT\n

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

  namespace GT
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

      //Attributes

    private:

      std::vector<std::vector<bool> > m_edges;

    public:
      
      bool                            compute_sym;
      

      //Functor

    public:

      //Clear G and fill it with data in the input range
      //requierments:
      //-- G is a boost graph such that: 
      //-- -- VertexProperty can be initialized with the input data, 
      template<class InputIterator, class Graph>
      inline void operator()(InputIterator begin, InputIterator end, Graph& G);

      template<class Vertex, class NearestNeighborsQuery, class Graph>
      inline void operator()(Vertex u, NearestNeighborsQuery& query, Graph& G);

      //Clear edges of G and build the edges of G based on the input query and vertices of G
      //requierments:
      //-- NearestNeighborsQuery is a query such that: 
      //-- -- points of NearestNeighborsQuery are vertices of G,
      //-- -- there is an operator taking a point and returning the nearest neighbors in an output iterator
      //-- -- there is a get_distance method computing the distance between two points 
      template<class NearestNeighborsQuery, class Graph>
      inline void operator()(NearestNeighborsQuery& query, Graph& G);

      //Building

    private:

      template <class Vertex, class InputIterator, class NearestNeighborsQuery, class Graph>
      inline void build_edges(Vertex u, InputIterator begin, InputIterator end, NearestNeighborsQuery& query, Graph& G);
  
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

      //Attributes

    private:

      std::vector<std::vector<bool> > m_edges;

    public :
      
      bool                            compute_sym;

      //Functor

    public:

      //Clear G and fill it with data in the input range
      //requierments:
      //-- G is a boost graph such that: 
      //-- -- VertexProperty can be initialized with the input data, 
      template<class InputIterator, class Graph>
      inline void operator()(InputIterator begin, InputIterator end, Graph& G);

      template<class Vertex, class NearestNeighborsQuery, class Graph>
      inline void operator()(Vertex u, NearestNeighborsQuery& query, Graph& G);

      //Clear edges of G and build the edges of G based on the input query and vertices of G
      //requierments:
      //-- G is a boost graph such that: 
      //-- -- EdgeProperty has the boost::edge_weight property, 
      //-- NearestNeighborsQuery is a query such that: 
      //-- -- points of NearestNeighborsQuery are vertices of G,
      //-- -- there is an operator taking a point and returning the nearest neighbors in an output iterator
      //-- -- there is a get_distance method computing the distance between two points 
      template<class NearestNeighborsQuery, class Graph>
      inline void operator()(NearestNeighborsQuery& query, Graph& G);

      //Building

    private:

      template <class Vertex, class InputIterator, class NearestNeighborsQuery, class Graph>
      inline void build_edges(Vertex u, InputIterator begin, InputIterator end, NearestNeighborsQuery& query, Graph& G);
  
    };//end class Nearest_neighbors_graph_builder_with_edge_weight

    //Implementation

    template<class InputIterator, class Graph>
    void Nearest_neighbors_graph_builder::
    operator()(InputIterator begin, InputIterator end, Graph& G)
    {
      G.clear();
      this->m_edges.clear();      
      for(InputIterator it = begin; it != end; it++)
	boost::add_vertex(*it, G);

      if(this->compute_sym)
	this->m_edges.resize(boost::num_vertices(G),std::vector<bool>(boost::num_vertices(G), false));
	
    }

    template<class Vertex, class NearestNeighborsQuery, class Graph>
    void Nearest_neighbors_graph_builder::
    operator()(Vertex u, NearestNeighborsQuery& query, Graph& G)
    {
      std::list<typename boost::graph_traits<Graph>::vertex_descriptor> vertices;
      query(u, false, std::back_inserter(vertices));
      this->build_edges(u, vertices.begin(), vertices.end(), query, G);
    }

    template<class NearestNeighborsQuery, class Graph>
    void Nearest_neighbors_graph_builder::
    operator()(NearestNeighborsQuery& query, Graph& G)
    {
      for(typename boost::graph_traits<Graph>::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	boost::clear_vertex(*it, G);

      this->m_edges.clear();
      if(this->compute_sym)
	this->m_edges.resize(boost::num_vertices(G),std::vector<bool>(boost::num_vertices(G), false));
      query.clear();
      query.insert(boost::vertices(G).first, boost::vertices(G).second);

      for(typename boost::graph_traits<Graph>::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	(*this)(*it, query, G);
    }

    template<class Vertex, class InputIterator, class NearestNeighborsQuery, class Graph>
    void Nearest_neighbors_graph_builder::
    build_edges(Vertex u, InputIterator begin, InputIterator end, NearestNeighborsQuery& query, Graph& G)
    {
      for(InputIterator it = begin; it != end; it++)
	if(u != *it && !boost::edge(u, *it, G).second && !boost::edge(*it, u, G).second)
	  {
	    if(this->compute_sym)
	      {
		this->m_edges[boost::get(boost::vertex_index, G, u)][boost::get(boost::vertex_index, G, *it)] = true;
		if(this->m_edges[boost::get(boost::vertex_index, G, *it)][boost::get(boost::vertex_index, G, u)])
		  boost::add_edge(u, *it, G).first;
	      }
	    else
	      {
		boost::add_edge(u, *it, G).first;
	      }
	  }
    }

    template<class InputIterator, class Graph>
    void Nearest_neighbors_graph_builder_with_edge_weight::
    operator()(InputIterator begin, InputIterator end, Graph& G)
    {
      G.clear();
      this->m_edges.clear();
      for(InputIterator it = begin; it != end; it++)
	boost::add_vertex(*it, G);

      if(this->compute_sym)
	this->m_edges.resize(boost::num_vertices(G),std::vector<bool>(boost::num_vertices(G), false));
	
    }

    template<class Vertex, class NearestNeighborsQuery, class Graph>
    void Nearest_neighbors_graph_builder_with_edge_weight::
    operator()(Vertex u, NearestNeighborsQuery& query, Graph& G)
    {
      std::list<typename boost::graph_traits<Graph>::vertex_descriptor> vertices;
      query(u, false, std::back_inserter(vertices));
      this->build_edges(u, vertices.begin(), vertices.end(), query, G);
    }

    template<class NearestNeighborsQuery, class Graph>
    void Nearest_neighbors_graph_builder_with_edge_weight::
    operator()(NearestNeighborsQuery& query, Graph& G)
    {
      for(typename boost::graph_traits<Graph>::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	boost::clear_vertex(*it, G);

      this->m_edges.clear();
      if(this->compute_sym)
	this->m_edges.resize(boost::num_vertices(G),std::vector<bool>(boost::num_vertices(G), false));
      query.clear();
      query.insert(boost::vertices(G).first, boost::vertices(G).second);

      for(typename boost::graph_traits<Graph>::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	(*this)(*it, query, G);
    }

    template<class Vertex, class InputIterator, class NearestNeighborsQuery, class Graph>
    void Nearest_neighbors_graph_builder_with_edge_weight::
    build_edges(Vertex u, InputIterator begin, InputIterator end, NearestNeighborsQuery& query, Graph& G)
    {
      for(InputIterator it = begin; it != end; it++)
	if(u != *it && !boost::edge(u, *it, G).second && !boost::edge(*it, u, G).second)
	  {
	    if(this->compute_sym)
	      {
		this->m_edges[boost::get(boost::vertex_index, G, u)][boost::get(boost::vertex_index, G, *it)] = true;
		if(this->m_edges[boost::get(boost::vertex_index, G, *it)][boost::get(boost::vertex_index, G, u)])
		  {
		    typename boost::graph_traits<Graph>::edge_descriptor e = boost::add_edge(u, *it, G).first;
		    boost::put(boost::edge_weight, G, e, query.get_distance(u, *it));
		  }
	      }
	    else
	      {
		typename boost::graph_traits<Graph>::edge_descriptor e = boost::add_edge(u, *it, G).first;
		boost::put(boost::edge_weight, G, e, query.get_distance(u, *it));
	      }
	  }
    }
    

  }//end namespace GT

}//end namespace SBL
  
#endif
