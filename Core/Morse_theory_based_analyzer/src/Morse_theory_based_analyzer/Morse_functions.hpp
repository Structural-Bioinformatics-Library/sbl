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

#ifndef _MORSE_FUNCTIONS_HPP_
#define _MORSE_FUNCTIONS_HPP_

// #include <SBL/IO/Index_wrapper.hpp>

template <class Graph, class NT, bool IsReversedMorseFunction = false>
class T_Morse_function_for_elevated_NNG
{
public:
  typedef NT                                                      FT;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor  Vertex;
  // typedef SBL::IO::T_Index_wrapper<Vertex>                        Point;
  typedef Vertex                                                  Point;
  
  const Graph* graph;
  inline T_Morse_function_for_elevated_NNG(void)
    : graph(NULL)
  {
  }
  inline FT operator()(const Point& u)const
  {
    assert(graph != NULL);
    // if(IsReversedMorseFunction)
    //   return -(*graph)[u.index()].height;
    // else
    //   return (*graph)[u.index()].height;
    if(IsReversedMorseFunction)
      return -(*graph)[u].height;
    else
      return (*graph)[u].height;
  }
};

template <class Graph, class NT, bool IsReversedMorseFunction = false>
class T_Morse_function_for_NNG_density_from_neighbors
{
public:
  typedef NT                                                      FT;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor  Vertex;
  //typedef SBL::IO::T_Index_wrapper<Vertex>                        Point;
  typedef Vertex                                                  Point;
  
  const Graph* graph;
  inline T_Morse_function_for_NNG_density_from_neighbors(void)
    : graph(NULL)
  {
  }
  inline FT operator()(const Point& u)const
  {
    assert(graph != NULL);
    if(IsReversedMorseFunction)
      return -(FT)(boost::out_degree(u, *graph)+1) / (FT)boost::num_vertices(*graph);
    else
      return (FT)(boost::out_degree(u, *graph)+1) / (FT)boost::num_vertices(*graph);
  }
};

//we assume that the edges are stored in the weight of edges
template <class Graph, class NT, bool IsReversedMorseFunction = false>
class T_Morse_function_for_NNG_density_from_distance_to_neighbors
{
public:
  typedef NT                                                      FT;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor  Vertex;
  //typedef SBL::IO::T_Index_wrapper<Vertex>                        Point;
  typedef Vertex                                                  Point;
  
  const Graph* graph;
  inline T_Morse_function_for_NNG_density_from_distance_to_neighbors(void)
    : graph(NULL)
  {
  }
  inline FT operator()(const Point& u)const
  {
    assert(graph != NULL);
    FT mean = 0;
    for(typename boost::graph_traits<Graph>::out_edge_iterator
	  it = boost::out_edges(u, *graph).first;  it != boost::out_edges(u, *graph).second; it++)
      mean += boost::get(boost::edge_weight, *graph, *it);

    if(IsReversedMorseFunction)
      return - mean / boost::out_degree(u, *graph);
    else
      return mean / boost::out_degree(u, *graph);
  }
};

template <class Graph, class NT, bool IsReversedMorseFunction = false>
class T_Morse_function_for_NNG_density_from_inverse_distance_to_neighbors
{
public:
  typedef NT                                                      FT;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor  Vertex;
  //typedef SBL::IO::T_Index_wrapper<Vertex>                        Point;
  typedef Vertex                                                  Point;
  
  const Graph* graph;
  inline T_Morse_function_for_NNG_density_from_inverse_distance_to_neighbors(void)
    : graph(NULL)
  {
  }
  inline FT operator()(const Point& u)const
  {
    assert(graph != NULL);

    // FT dimension = (*graph)[u.index()].dimension();
    FT dimension = (*graph)[u].dimension();
    FT dimension_sum = 0;
    for(FT i = 1; i <= boost::out_degree(u, *graph); i++)
      dimension_sum += std::pow(i, ((FT)2)/dimension);

    FT dist_sum = 0;
    for(typename boost::graph_traits<Graph>::out_edge_iterator 
	  it = boost::out_edges(u, *graph).first;  it != boost::out_edges(u, *graph).second; it++)
      dist_sum += boost::get(boost::edge_weight, *graph, *it)*boost::get(boost::edge_weight, *graph, *it);
    
    if(IsReversedMorseFunction)
      return - std::log(dimension_sum / dist_sum)* dimension/((FT)2);
    else
      return std::log(dimension_sum / dist_sum)* dimension/((FT)2);
  }
};

template <class Graph, class NT, bool IsReversedMorseFunction = false>
class T_Morse_function_for_NNG_density_from_gaussian
{
public:
  typedef NT                                                      FT;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor  Vertex;
  //typedef SBL::IO::T_Index_wrapper<Vertex>                        Point;
  typedef Vertex                                                  Point;
  
  const Graph* graph;
  FT           variance;
  inline T_Morse_function_for_NNG_density_from_gaussian(void)
  : graph(NULL),
    variance(1)
  {
  }
  inline FT operator()(const Point& u)const
  {
    assert(graph != NULL);
    
    FT sum = 0;
    for(typename boost::graph_traits<Graph>::out_edge_iterator 
	  it = boost::out_edges(u, *graph).first;  it != boost::out_edges(u, *graph).second; it++)
      sum -= std::exp(CGAL::to_double(boost::get(boost::edge_weight, *graph, *it))*(-0.5)/variance);

    if(IsReversedMorseFunction)
      return -sum;
    else
      return sum;
  }
};

#endif
