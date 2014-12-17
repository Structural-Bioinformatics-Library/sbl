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
    template <class GraphType>
    class T_Morse_function_for_weighted_graph_default;
    template <class GraphType, class MorseFunctionBase>
    class T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder;
  
    /**
       \addPackageComponent{Morse_Smale_Witten_chain_complex, T_Morse_function_for_weighted_graph_default,
       Default height function for a edge-weighted graph returnind the weight of anedge or the min weight of the incident edges to a vertex.,

       \details 

       \tparam GraphType Graph from which the height is returned.

       }
    */
    template <class GraphType>
    class T_Morse_function_for_weighted_graph_default
    {

      //Types

    public:

      typedef T_Morse_function_for_weighted_graph_default<GraphType>  Self;

      typedef GraphType                                                Graph;

      typedef boost::graph_traits<GraphType>                           Graph_traits;

      typedef typename Graph_traits::vertex_descriptor                 Vertex;

      typedef typename Graph_traits::edge_descriptor                   Edge;

      typedef typename boost::property_map<Graph, boost::edge_weight_t>::type FT;

      //! \name Functors
      //! @{

      inline const FT& operator()(Edge e, Graph& G)const
      {
	return boost::get(boost::edge_weight, G, e);
      }

      //! Does not work for isolated vertices.
      inline const FT& operator()(Vertex u, Graph& G)const
      {
	assert(boost::out_degree(u, G) > 0);
	const FT& min_height = 0;
	for(typename Graph_traits::out_edge_iterator it = boost::out_edges(u, G).first; it != boost::out_edges(u, G).second; it++)
	  if(it == boost::out_edges(u, G).first || Self::operator()(*it, G) < min_height)
	    min_height = Self::operator()(*it, G);
	return min_height;
      }

      //! @}

    };//end class T_Morse_function_for_weighted_graph_default
  
    /**
       \addPackageComponent{Morse_Smale_Witten_chain_complex, T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder,
       Builds the Morse Smale Witten chain complex from a weighted graph,

       \details 

       \tparam GraphType Graph from which the complex is constructed.

       \tparam MorseFunctionBase Base height function returning the height of a vertex or of an edge of a given graph.

       }
    */
    template <class GraphType, class MorseFunctionBase = T_Morse_function_for_weighted_graph_default<GraphType> >
    class T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder
    {

      //Types

    public:

      typedef T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder<GraphType, MorseFunctionBase> Self;

      typedef GraphType                                                                                     Graph;

      typedef boost::graph_traits<GraphType>                                                                Graph_traits;

      typedef typename Graph_traits::vertex_descriptor                                                      Vertex;

      typedef typename Graph_traits::edge_descriptor                                                        Edge;

      struct Point_type
      {
	Vertex vertex;

	Edge   edge;

	bool   is_vertex;

	friend inline std::ostream& operator<<(std::ostream& out, const Point_type& p)
	{
	  if(p.is_vertex)
	    return out << p.vertex;
	  else
	    return out << p.edge;
	}
      };//end struct Point_type

      class Morse_function : public MorseFunctionBase
      {

      public:

	typedef MorseFunctionBase                Base;

	typedef Point_type                        Point;

	typedef typename Base::FT                 FT;

      private:

	const Graph* m_graph;

      public:

	inline Morse_function(const Graph* graph = NULL)
	  : Base(),
	    m_graph(graph)
	{
	}
	
	inline void set_graph(const Graph& graph)
	{
	  this->m_graph = &graph;
	}

	inline const FT& operator()(const Point& p)const
	{
	  assert(this->m_graph != NULL);
	  if(p.is_vertex)
	    return Base::operator()(p.vertex, *this->m_graph);
	  else
	    return Base::operator()(p.edge, *this->m_graph);
	}
	
      };//end class Morse_function

      typedef T_Stable_manifold_as_list_traits<Point_type>                                Stable_manifold_traits;

      typedef T_Morse_Smale_Witten_chain_complex<Morse_function, Stable_manifold_traits> Morse_Smale_Witten_chain_complex;

    private:

      typedef typename Morse_Smale_Witten_chain_complex::Critical_vertex                 Critical_vertex;

      //! \name Functors
      //! @{

    public:  

      inline void operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex, const Morse_function& function)const;

      inline void operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex)const;

      //! @}

    };//end class T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder

    //Implementation

    template <class GraphType, class MorseFunctionBase>
    void
    T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder<GraphType, MorseFunctionBase>::
    operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex, const Morse_function& function)const
    {
      function.set_graph(G);
      complex.set_Morse_function(function);

      std::map<Vertex, Critical_vertex> vertices_map;

      for(typename Graph_traits::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	{
	  Point_type p;
	  p.is_vertex = true;
	  p.vertex = *it;
	  Critical_vertex u = complex.add_critical_vertex(p, 0);
	  vertices_map.insert(std::make_pair(*it, u));
	}
      
      for(typename Graph_traits::edge_iterator it = boost::edges(G).first; it != boost::edges(G).second; it++)
	{
	  Point_type p;
	  p.is_vertex = false;
	  p.edge = *it;
	  Critical_vertex v = complex.add_critical_vertex(p, 1);
	  complex.connect_critical_vertices(v, vertices_map[boost::source(*it, G)]);
	  complex.connect_critical_vertices(v, vertices_map[boost::target(*it, G)]);
	}
    }

    template <class GraphType, class MorseFunctionBase>
    void
    T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder<GraphType, MorseFunctionBase>::
    operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex)const
    {
      complex.get_Morse_function().set_graph(G);

      std::map<Vertex, Critical_vertex> vertices_map;

      for(typename Graph_traits::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	{
	  Point_type p;
	  p.is_vertex = true;
	  p.vertex = *it;
	  Critical_vertex u = complex.add_critical_vertex(p, 0);
	  vertices_map.insert(std::make_pair(*it, u));
	}
      
      for(typename Graph_traits::edge_iterator it = boost::edges(G).first; it != boost::edges(G).second; it++)
	{
	  Point_type p;
	  p.is_vertex = false;
	  p.edge = *it;
	  Critical_vertex v = complex.add_critical_vertex(p, 1);
	  complex.connect_critical_vertices(v, vertices_map[boost::source(*it, G)]);
	  complex.connect_critical_vertices(v, vertices_map[boost::target(*it, G)]);
	}
    }


  }//end namespace GT

}//end namespace SBL


#endif

