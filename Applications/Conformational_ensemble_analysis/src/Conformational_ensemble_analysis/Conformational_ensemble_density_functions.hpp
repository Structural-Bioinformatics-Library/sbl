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

#ifndef _CONFORMATIONAL_ENSEMBLE_DENSITY_FUNCTIONS_HPP_
#define _CONFORMATIONAL_ENSEMBLE_DENSITY_FUNCTIONS_HPP_

/**
   \file Conformational_ensemble_density_functions.hpp

   \brief Definition of various density functions to be used for elevating a NNG.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth
*/

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#include<SBL/Models/Conformation_traits.hpp>


//List of classes
template <class Graph, class NT, bool IsReversedMorseFunction> class T_Morse_function_for_elevated_NNG;
template <class Graph, class NT, bool IsReversedMorseFunction> class T_Morse_function_for_NNG_density_from_neighbors;
template <class Graph, class NT, bool IsReversedMorseFunction> class T_Morse_function_for_NNG_density_from_distance_to_neighbors;
template <class Graph, class NT, bool IsReversedMorseFunction> class T_Morse_function_for_NNG_density_from_inverse_distance_to_neighbors;
template <class Graph, class NT, bool IsReversedMorseFunction> class T_Morse_function_for_NNG_density_from_gaussian;


/**
   \sbl_add_package_internal_class{Conformational_ensemble_analysis, 

   \class T_Morse_function_for_elevated_NNG

   \brief Density function where values are already computed and stored in the NNG

   \details This density function just returns the second element of a pair stored in the property of a given vertex.

   \tparam Graph Boost graph representation of the NNG

   \tparam NT Number type of the output density

   \tparam IsReversedMorseFunction Tag to reverse the elevation (minima become maxima\, and reciprocally) -- default is false
}

*/
template <class Graph, class NT, bool IsReversedMorseFunction = false>
class T_Morse_function_for_elevated_NNG
{
public:
  typedef NT                                                      FT;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor  Point;
  
  const Graph* graph;
  inline T_Morse_function_for_elevated_NNG(void)
    : graph(NULL)
  {
  }
  inline FT operator()(const Point& u)const
  {
    assert(graph != NULL);
    if(IsReversedMorseFunction)
      return -(*graph)[u].second;
    else
      return (*graph)[u].second;
  }
};

/**
   \sbl_add_package_internal_class{Conformational_ensemble_analysis, 

   \class  T_Morse_function_for_NNG_density_from_neighbors

   \brief Density function proportional to the number of neighbors of a vertex in the NNG.

   \details It simply returns the ratio of neighbors of a given vertex w.r.t the total number of vertices in the NNG.

   \tparam Graph Boost graph representation of the NNG

   \tparam NT Number type of the output density

   \tparam IsReversedMorseFunction Tag to reverse the elevation (minima become maxima\, and reciprocally) -- default is false
}

*/
template <class Graph, class NT, bool IsReversedMorseFunction = false>
class T_Morse_function_for_NNG_density_from_neighbors
{
public:
  typedef NT                                                      FT;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor  Point;
  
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

/**
   \sbl_add_package_internal_class{Conformational_ensemble_analysis, 

   \class T_Morse_function_for_NNG_density_from_distance_to_neighbors

   \brief Density function proportional to the mean distance between a given vertex and all his neighbors.

   \details It simply collects the distances to all its neighbors stored as a weight over the incident edges of the NNG\, and computes the mean distance.

   \tparam Graph Boost graph representation of the NNG

   \tparam NT Number type of the output density

   \tparam IsReversedMorseFunction Tag to reverse the elevation (minima become maxima\, and reciprocally) -- default is false
}

*/
//we assume that the edges are stored in the weight of edges
template <class Graph, class NT, bool IsReversedMorseFunction = false>
class T_Morse_function_for_NNG_density_from_distance_to_neighbors
{
public:
  typedef NT                                                      FT;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor  Point;
  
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

/**
   \sbl_add_package_internal_class{Conformational_ensemble_analysis, 

   \class T_Morse_function_for_NNG_density_from_inverse_distance_to_neighbors

   \brief Density function inversely proportional to the distance sum between a given vertex and all his neighbors.

   \details It computes the logarithm of the inverse of the sum of the distances between a given vertex and all his neighbors\, and normalizes it.

   \tparam Graph Boost graph representation of the NNG

   \tparam NT Number type of the output density

   \tparam IsReversedMorseFunction Tag to reverse the elevation (minima become maxima\, and reciprocally) -- default is false
}

*/
template <class Graph, class NT, bool IsReversedMorseFunction = false>
class T_Morse_function_for_NNG_density_from_inverse_distance_to_neighbors
{
public:
  typedef NT                                                      FT;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor  Point;
  
  const Graph* graph;
  inline T_Morse_function_for_NNG_density_from_inverse_distance_to_neighbors(void)
    : graph(NULL)
  {
  }
  inline FT operator()(const Point& u)const
  {
    assert(graph != NULL);

    FT dimension = SBL::Models::T_Conformation_traits<typename boost::vertex_bundle_type<Graph>::type>::dimension((*graph)[u]);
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

/**
   \sbl_add_package_internal_class{Conformational_ensemble_analysis, 

   \class T_Morse_function_for_NNG_density_from_gaussian

   \brief Density function proportional to a normal Gaussian estimation over the distances between a given vertex and all his neighbors.

   \details It simply sums all gaussians computed from the distances between the input vertex and all his neighbors.

   \tparam Graph Boost graph representation of the NNG

   \tparam NT Number type of the output density

   \tparam IsReversedMorseFunction Tag to reverse the elevation (minima become maxima\, and reciprocally) -- default is false
}

*/
template <class Graph, class NT, bool IsReversedMorseFunction = false>
class T_Morse_function_for_NNG_density_from_gaussian
{
public:
  typedef NT                                                      FT;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor  Point;
  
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
