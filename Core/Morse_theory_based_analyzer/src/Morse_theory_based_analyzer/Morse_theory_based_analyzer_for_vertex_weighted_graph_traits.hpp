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
#ifndef _MORSE_THEORY_BASED_ANALYZER_FOR_VERTEX_WEIGHTED_GRAPH_TRAITS_HPP_
#define _MORSE_THEORY_BASED_ANALYZER_FOR_VERTEX_WEIGHTED_GRAPH_TRAITS_HPP_

#include <boost/serialization/utility.hpp>
#include <boost/graph/adjacency_list.hpp>
// #include <SBL/IO/Index_wrapper.hpp>

//List of classes
template <class NT, bool IsReversedMorseFunction>
struct T_Morse_theory_based_analyzer_for_vertex_weighted_graph_traits;

template <class NT, bool IsReversedMorseFunction = false>
struct T_Morse_theory_based_analyzer_for_vertex_weighted_graph_traits
{

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
  				NT, 
  				boost::property<boost::edge_weight_t, NT> >   Graph;

  class Get_weight
  {
    
    //Types
    
    typedef boost::graph_traits<Graph>                               Graph_traits;
    
    typedef typename Graph_traits::vertex_descriptor                 Vertex;
    
  public:

    //typedef typename SBL::IO::T_Index_wrapper<Vertex>                value_type;
    typedef Vertex                                                   value_type;
    
    typedef NT                                                       FT;
    
    inline const FT& operator()(const value_type& v, const Graph& G)const
    {
      //return G[v.index()];
      if(IsReversedMorseFunction)
	return -G[v];
      else
	return G[v];
    }
    
  };
  
};//end Morse_theory_based_analyzer_forvertex_weighted_graph_traits


#endif
