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
//                 Christine Roth <christine.roth@inria.fr>
//                
//                
#ifndef _SBL_GT_MORSE_SMALE_WITTEN_CHAIN_COMPLEX_FROM_WEIGHTED_GRAPH_BUILDER_HPP_
#define _SBL_GT_MORSE_SMALE_WITTEN_CHAIN_COMPLEX_FROM_WEIGHTED_GRAPH_BUILDER_HPP_

/**
   \file Morse_Smale_Witten_chain_complex_from_weighted_graph_builder.hpp
   \brief Builds the Morse Smale Witten chain complex from a weighted graph.
   \author F. Cazals and T. Dreyfus and C. Roth
   \details
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#include <SBL/GT/Morse_Smale_Witten_chain_complex.hpp>

#include <boost/graph/adjacency_list.hpp>

namespace SBL
{ 

  namespace GT
  { 

    //List of classes
    template <class GraphType, class GetWeight>
    class T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder;
    template <class GraphType, class GetVertexWeight>
    class T_Morse_Smale_Witten_chain_complex_from_vertex_weighted_graph_builder;
  
    /**
       \sbl_add_package_main_class{Morse_Smale_Witten_chain_complex, T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder,
       Builds the Morse Smale Witten chain complex from a weighted graph,

       \details 

       \tparam GraphType Graph from which the complex is constructed.

       \tparam MorseFunctionBase Base height function returning the height of a vertex or of an edge of a given graph.

       }
    */
    template <class GraphType, class GetWeight>
    class T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder
    {

      //Types

    public:

      typedef T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder<GraphType, GetWeight>          Self;

      typedef GraphType                                                                                     Graph;

      typedef boost::graph_traits<GraphType>                                                                Graph_traits;

      typedef typename Graph_traits::vertex_descriptor                                                      Vertex;

      typedef typename Graph_traits::edge_descriptor                                                        Edge;

      class Morse_function
      {

      public:

	typedef typename GetWeight::value_type Point;
	
	typedef typename GetWeight::FT         FT;

      private:

	const Graph* m_graph;

      public:

	inline Morse_function(const Graph* graph = NULL)
	  : m_graph(graph)
	{
	}

	inline void set_graph(const Graph* graph)
	{
	  this->m_graph = graph;
	}

	template <class VertexOrEdge>
	inline FT operator()(const VertexOrEdge& p)const
	{
	  return GetWeight()(p, *this->m_graph);
	}

      };

      typedef T_Stable_manifold_as_list_traits<typename Morse_function::Point>                              Stable_manifold_traits;

      typedef T_Morse_Smale_Witten_chain_complex<Morse_function, Stable_manifold_traits>                    Morse_Smale_Witten_chain_complex;

    private:

      typedef typename Morse_Smale_Witten_chain_complex::Critical_vertex                                    Critical_vertex;

      //! \name Functors
      //! @{

    public:  

      inline void operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex, const Morse_function& function)const;

      inline void operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex)const;

      //! @}

    };//end class T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder
  
    /**
       \sbl_add_package_main_class{Morse_Smale_Witten_chain_complex, T_Morse_Smale_Witten_chain_complex_from_vertex_weighted_graph_builder,
       Builds the Morse Smale Witten chain complex from a vertex weighted graph,

       \details 

       \tparam GraphType Graph from which the complex is constructed.

       \tparam MorseFunctionBase Base height function returning the height of a vertex of a given graph.

       }
    */
    template <class GraphType, class GetVertexWeight>
    class T_Morse_Smale_Witten_chain_complex_from_vertex_weighted_graph_builder 
    {

      //Types

    public:

      typedef T_Morse_Smale_Witten_chain_complex_from_vertex_weighted_graph_builder<GraphType, 
										    GetVertexWeight>        Self;

      typedef GraphType                                                                                     Graph;

      typedef boost::graph_traits<GraphType>                                                                Graph_traits;

      typedef typename Graph_traits::vertex_descriptor                                                      Vertex;

      typedef typename Graph_traits::edge_descriptor                                                        Edge;

      class Morse_function
      {

      public:

	typedef typename GetVertexWeight::value_type Point;
	
	typedef typename GetVertexWeight::FT         FT;

      private:

	const Graph* m_graph;

      public:

	inline Morse_function(const Graph* graph = NULL)
	  : m_graph(graph)
	{
	}

	inline void set_graph(const Graph* graph)
	{
	  this->m_graph = graph;
	}

	inline FT operator()(const Point& p)const
	{
	  return GetVertexWeight()(p, *this->m_graph);
	}

      };

      typedef T_Stable_manifold_as_list_traits<typename Morse_function::Point>                              Stable_manifold_traits;

      typedef T_Morse_Smale_Witten_chain_complex<Morse_function, Stable_manifold_traits>                    Morse_Smale_Witten_chain_complex;

    private:

      typedef typename Morse_Smale_Witten_chain_complex::Critical_vertex                                    Critical_vertex;

      //! \name Functors
      //! @{

    public:  

      inline void operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex, const Morse_function& function)const;

      inline void operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex)const;

      //! @}

    };//end class T_Morse_Smale_Witten_chain_complex_from_vertex_weighted_graph_builder

    //Implementation

    template <class GraphType, class GetWeight>
    void
    T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder<GraphType, GetWeight>::
    operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex, const Morse_function& function)const
    {
      function.set_graph(&G);
      complex.set_Morse_function(function);

      std::map<Vertex, Critical_vertex> vertices_map;

      for(typename Graph_traits::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	{
	  Critical_vertex u = complex.add_critical_vertex(*it, 0);
	  vertices_map.insert(std::make_pair(*it, u));
	}
      
      for(typename Graph_traits::edge_iterator it = boost::edges(G).first; it != boost::edges(G).second; it++)
	{
	  Critical_vertex v = complex.add_abstract_critical_vertex(function(*it), 1);
	  complex.connect_critical_vertices(v, vertices_map[boost::source(*it, G)]);
	  complex.connect_critical_vertices(v, vertices_map[boost::target(*it, G)]);
	}
    }

    template <class GraphType, class GetWeight>
    void
    T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder<GraphType, GetWeight>::
    operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex)const
    {
      complex.get_Morse_function().set_graph(&G);

      std::map<Vertex, Critical_vertex> vertices_map;

      for(typename Graph_traits::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	{
	  Critical_vertex u = complex.add_critical_vertex(*it, 0);
	  vertices_map.insert(std::make_pair(*it, u));
	}
      
      for(typename Graph_traits::edge_iterator it = boost::edges(G).first; it != boost::edges(G).second; it++)
	{
	  Critical_vertex v = complex.add_abstract_critical_vertex(complex.get_Morse_function()(*it), 1);
	  complex.connect_critical_vertices(v, vertices_map[boost::source(*it, G)]);
	  complex.connect_critical_vertices(v, vertices_map[boost::target(*it, G)]);
	}
    }

    template <class GraphType, class GetVertexWeight>
    void
    T_Morse_Smale_Witten_chain_complex_from_vertex_weighted_graph_builder<GraphType, GetVertexWeight>::
    operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex, const Morse_function& function)const
    {
      function.set_graph(&G);
      complex.set_Morse_function(function);

      std::map<Vertex, Critical_vertex> vertices_map;

      for(typename Graph_traits::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	{
	  Critical_vertex u = complex.add_critical_vertex(*it, 0);
	  vertices_map.insert(std::make_pair(*it, u));
	}
      
      for(typename Graph_traits::edge_iterator it = boost::edges(G).first; it != boost::edges(G).second; it++)
	{
	  Critical_vertex v = complex.add_abstract_critical_vertex(function(*it), 1);
	  complex.connect_critical_vertices(v, vertices_map[boost::source(*it, G)]);
	  complex.connect_critical_vertices(v, vertices_map[boost::target(*it, G)]);
	}
    }

    template <class GraphType, class GetVertexWeight>
    void
    T_Morse_Smale_Witten_chain_complex_from_vertex_weighted_graph_builder<GraphType, GetVertexWeight>::
    operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex)const
    {
      complex.get_Morse_function().set_graph(&G);

      std::map<Vertex, Critical_vertex> vertices_map;

      for(typename Graph_traits::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	{
	  Critical_vertex u = complex.add_critical_vertex(*it, 0);
	  vertices_map.insert(std::make_pair(*it, u));
	}
      
      for(typename Graph_traits::edge_iterator it = boost::edges(G).first; it != boost::edges(G).second; it++)
	{
	  Critical_vertex v = complex.add_abstract_critical_vertex(1);
	  complex.connect_critical_vertices(v, vertices_map[boost::source(*it, G)]);
	  complex.connect_critical_vertices(v, vertices_map[boost::target(*it, G)]);
	}
    }


  }//end namespace GT

}//end namespace SBL


#endif

