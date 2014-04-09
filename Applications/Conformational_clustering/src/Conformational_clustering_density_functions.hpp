#ifndef _CONFORMATIONAL_CLUSTERING_DENSITY_FUNCTIONS_HPP_
#define _CONFORMATIONAL_CLUSTERING_DENSITY_FUNCTIONS_HPP_

#ifndef _STL_MATH_H_
#define _STL_MATH_H_
#include <math.h>
#endif


//List of classes
template <class Kernel> struct T_Conformational_clustering_density_function_from_neighbors;
template <class Kernel> struct T_Conformational_clustering_density_function_from_distance_to_neighbors;
template <class Kernel> struct T_Conformational_clustering_density_function_from_gaussian;

template <class Kernel>
struct T_Conformational_clustering_density_function_from_neighbors
{

public:

  typedef typename Kernel::FT FT;

private:

  bool m_is_normalized;

public:

  inline T_Conformational_clustering_density_function_from_neighbors(void)
    : m_is_normalized(false) 
  { 
  }

  template <class Graph>
  inline FT operator()(typename boost::graph_traits<Graph>::vertex_descriptor u, const Graph& G)const
  {
    return (double)(boost::out_degree(u, G)+1) / (double)boost::num_vertices(G);
  }

  template <class Graph>
  inline FT operator()(typename boost::graph_traits<Graph>::edge_descriptor e, const Graph& G)const
  {
    if(this->m_is_normalized)
      return
	((*this)(boost::target(e, G), G) - (*this)(boost::source(e, G), G)) / 
	boost::get(boost::edge_weight, G, e);
    else
      return (*this)(boost::target(e, G), G) - (*this)(boost::source(e, G), G);
  }

  inline bool is_normalized(void)const
  {
    return this->m_is_normalized;
  }

  inline void set_is_normalized(bool b)
  {
    this->m_is_normalized = b;
  }

};//end T_Conformational_clustering_density_function_from_neighbors

template <class Kernel>
struct T_Conformational_clustering_density_function_from_distance_to_neighbors
{

public:

  typedef typename Kernel::FT FT;

private:

  bool m_is_normalized;

public:

  inline T_Conformational_clustering_density_function_from_distance_to_neighbors(void)
    : m_is_normalized(false) 
  { 
  }

  template <class Graph>
  inline FT operator()(typename boost::graph_traits<Graph>::vertex_descriptor u, const Graph& G)const
  {
    FT mean = 0;
    for(typename boost::graph_traits<Graph>::out_edge_iterator it = boost::out_edges(u, G).first;  it != boost::out_edges(u, G).second; it++)
      mean += boost::get(boost::edge_weight, G, *it);
    return mean / boost::out_degree(u, G);
  }

  template <class Graph>
  inline FT operator()(typename boost::graph_traits<Graph>::edge_descriptor e, const Graph& G)const
  {
    if(this->m_is_normalized)
      return
	((*this)(boost::target(e, G), G) - (*this)(boost::source(e, G), G)) / 
	boost::get(boost::edge_weight, G, e);
    else
      return (*this)(boost::target(e, G), G) - (*this)(boost::source(e, G), G);
  }

  inline bool is_normalized(void)const
  {
    return this->m_is_normalized;
  }

  inline void set_is_normalized(bool b)
  {
    this->m_is_normalized = b;
  }

};//end T_Conformational_clustering_density_function_from_distance_to_neighbors

template <class Kernel>
struct T_Conformational_clustering_density_function_from_gaussian
{

public:

  typedef typename Kernel::FT FT;

private:

  bool m_is_normalized;

  FT   m_variance;

public:

  inline T_Conformational_clustering_density_function_from_gaussian(void)
    : m_is_normalized(false),
      m_variance(1)
  { 
  }

  template <class Graph>
  inline FT operator()(typename boost::graph_traits<Graph>::vertex_descriptor u, const Graph& G)const
  {
    FT sum = 0;
    for(typename boost::graph_traits<Graph>::out_edge_iterator it = boost::out_edges(u, G).first;  it != boost::out_edges(u, G).second; it++)
      sum += std::exp(CGAL::to_double(boost::get(boost::edge_weight, G, *it))*(-0.5)/this->m_variance);
    return -sum;
  }

  template <class Graph>
  inline FT operator()(typename boost::graph_traits<Graph>::edge_descriptor e, const Graph& G)const
  {
    if(this->m_is_normalized)
      return
	((*this)(boost::target(e, G), G) - (*this)(boost::source(e, G), G)) / 
	boost::get(boost::edge_weight, G, e);
    else
      return (*this)(boost::target(e, G), G) - (*this)(boost::source(e, G), G);
  }

  inline bool is_normalized(void)const
  {
    return this->m_is_normalized;
  }

  inline void set_is_normalized(bool b)
  {
    this->m_is_normalized = b;
  }

  inline const FT& get_variance(void)const
  {
    return this->m_variance;
  }

  inline void set_variance(const FT& variance)
  {
    assert(variance > 0);
    this->m_variance = variance;
  }

};//end T_Conformational_clustering_density_function_from_gaussian
  

#endif
