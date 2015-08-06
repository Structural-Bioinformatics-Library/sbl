#ifndef _MORSE_FUNCTIONS_HPP_
#define _MORSE_FUNCTIONS_HPP_

#include <SBL/IO/Index_wrapper.hpp>

template <class Graph, class NT, bool IsReversedMorseFunction = false>
class T_Morse_function_for_elevated_NNG
{
public:
  typedef NT                                                      FT;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor  Vertex;
  typedef SBL::IO::T_Index_wrapper<Vertex>                        Point;
  
  const Graph* graph;
  inline T_Morse_function_for_elevated_NNG(void)
    : graph(NULL)
  {
  }
  inline FT operator()(const Point& u)const
  {
    assert(graph != NULL);
    if(IsReversedMorseFunction)
      return -(*graph)[u.index()].second;
    else
      return (*graph)[u.index()].second;
  }
};

template <class Graph, class NT, bool IsReversedMorseFunction = false>
class T_Morse_function_for_NNG_density_from_neighbors
{
public:
  typedef NT                                                      FT;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor  Vertex;
  typedef SBL::IO::T_Index_wrapper<Vertex>                        Point;
  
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
  typedef SBL::IO::T_Index_wrapper<Vertex>                        Point;
  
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
  typedef SBL::IO::T_Index_wrapper<Vertex>                        Point;
  
  const Graph* graph;
  inline T_Morse_function_for_NNG_density_from_inverse_distance_to_neighbors(void)
    : graph(NULL)
  {
  }
  inline FT operator()(const Point& u)const
  {
    assert(graph != NULL);

    FT dimension = (*graph)[u.index()].dimension();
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
  typedef SBL::IO::T_Index_wrapper<Vertex>                        Point;
  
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
