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
#ifndef _MORSE_THEORY_BASED_ANALYZER_FOR_WEIGHTED_GRAPH_TRAITS_HPP_
#define _MORSE_THEORY_BASED_ANALYZER_FOR_WEIGHTED_GRAPH_TRAITS_HPP_

#include <boost/serialization/utility.hpp>
#include <boost/graph/adjacency_list.hpp>

//List of classes
template <class NT, bool IsReversedMorseFunction>
struct T_Morse_theory_based_analyzer_for_weighted_graph_traits;

template <class NT, bool IsReversedMorseFunction = false>
struct T_Morse_theory_based_analyzer_for_weighted_graph_traits
{

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				boost::no_property, 
				boost::property<boost::edge_weight_t, NT> >   Graph;

  class Morse_function
  {
  public:
    typedef NT                                                      FT;
    class Point
    {
      typename boost::graph_traits<Graph>::vertex_descriptor m_vertex;
      typename boost::graph_traits<Graph>::edge_descriptor   m_edge;
      bool                                                   m_is_vertex;
    public:
      inline Point(typename boost::graph_traits<Graph>::vertex_descriptor vertex)
	: m_vertex(vertex),
	  m_edge(),
	  m_is_vertex(true)
      {
      }
      inline Point(typename boost::graph_traits<Graph>::edge_descriptor edge)
	: m_vertex(),
	  m_edge(edge),
	  m_is_vertex(false)
      {
      }
    };

    const Graph* graph;
    inline Morse_function(void)
      : graph(NULL)
    {
    }
    inline FT operator()(const Point& u)const
    {
      assert(graph != NULL);

      FT value;
      if(!u.m_is_vertex)
	value = boost::get(boost::edge_weight, *graph, u.m_edge);
      else
	{
	  for(typename boost::graph_traits<Graph>::out_edge_iterator
		it = boost::out_edges(u.m_vertex, *graph).first; it != boost::out_edges(u.m_vertex, *graph).second; it++)
	    if(it == boost::out_edges(u.m_vertex, *graph).first || boost::get(boost::edge_weight, *graph, *it) < value)
	      value = boost::get(boost::edge_weight, *graph, *it);
	}

      if(IsReversedMorseFunction)
	return -value;
      else
	return value;
    }
  };

};//end Morse_theory_based_analyzer_for_NNG_traits


#endif
