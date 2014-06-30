#ifndef _CONFORMATIONAL_CLUSTERING_DENSITY_FUNCTIONS_HPP_
#define _CONFORMATIONAL_CLUSTERING_DENSITY_FUNCTIONS_HPP_

/**
   \file Conformational_clustering_density_functions.hpp

   \brief List of models for density functions used in the package.

   \author Tom Dreyfus

 */

#ifndef _STL_MATH_H_
#define _STL_MATH_H_
#include <math.h>
#endif


//List of classes
template <class Kernel> struct T_Conformational_clustering_density_function_from_neighbors;
template <class Kernel> struct T_Conformational_clustering_density_function_from_distance_to_neighbors;
template <class Kernel> struct T_Conformational_clustering_density_function_from_gaussian;

/**
   \addPackageInternalComponent{Conformational_clustering, 

   \struct T_Conformational_clustering_density_function_from_neighbors

   \brief Density function over the vertices\, and pseudo-gradient over the edges of a graph related the neighborhood.

   \details The density of a vertex is the number of neighbors over
   the number of vertices. Note that the pseudo-gradient may be
   normalized by the distance between the vertices (in this case\, the
   distance is stored as a weight of the edges).

   \tparam Kernel Geometric Kernel used for representing the samples.
      
 }
*/
template <class Kernel>
struct T_Conformational_clustering_density_function_from_neighbors
{

  //Types

public:

  typedef T_Conformational_clustering_density_function_from_neighbors<Kernel> Self;

  //! Distance type.
  typedef typename Kernel::FT                                                 FT;

  //! \name Attributes
  //! @{

private:

  //! Tag checking that the pseudo-gradient is normalized.
  bool m_is_normalized;

  //! @}
  //! \name Constructors
  //! @{

public:

  //! Default constructor (pseudo-gradient is not normalized)
  inline T_Conformational_clustering_density_function_from_neighbors(void);

  //! @}
  //! \name Functors
  //! @{

public:

  //! Compute the density of a vertex.
  template <class Graph>
  inline FT operator()(typename boost::graph_traits<Graph>::vertex_descriptor u, const Graph& G)const;

  //! Compute the pseudo-gradient of an edge.
  template <class Graph>
  inline FT operator()(typename boost::graph_traits<Graph>::edge_descriptor e, const Graph& G)const;

  //! @}
  //! \name Parameters
  //! @{

private:

  //! Check that the pseudo-gradient is normalized.
  inline bool is_normalized(void)const;

public:

  //! Set the normalization of the pseudo-gradient to true or false.
  inline void set_is_normalized(bool b);

  //! @}

};//end T_Conformational_clustering_density_function_from_neighbors

/**
   \addPackageInternalComponent{Conformational_clustering, 

   \struct T_Conformational_clustering_density_function_from_distance_to_neighbors

   \brief Density function over the vertices\, and pseudo-gradient over the edges of a graph related to the distance to the neighborhood.

   \details The density of a vertex is the mean distance of this
   vertex to all its neighbors. Note that the pseudo-gradient may be
   normalized by the distance between the vertices. In all cases\, the
   distance is stored as a weight of the edges.

   \tparam Kernel Geometric Kernel used for representing the samples.
      
 }
*/
template <class Kernel>
struct T_Conformational_clustering_density_function_from_distance_to_neighbors
{

  //Types

public:

  typedef T_Conformational_clustering_density_function_from_distance_to_neighbors<Kernel> Self;

  //! Distance type.
  typedef typename Kernel::FT                                                             FT;

  //! \name Attributes
  //! @{

private:

  //! Tag checking that the pseudo-gradient is normalized.
  bool m_is_normalized;

  //! @}
  //! \name Constructors
  //! @{

public:

  //! Default constructor (pseudo-gradient is not normalized)
  inline T_Conformational_clustering_density_function_from_distance_to_neighbors(void);

  //! @}
  //! \name Functors
  //! @{

public:


  //! Compute the density of a vertex.
  template <class Graph>
  inline FT operator()(typename boost::graph_traits<Graph>::vertex_descriptor u, const Graph& G)const;

  //! Compute the pseudo-gradient of an edge.
  template <class Graph>
  inline FT operator()(typename boost::graph_traits<Graph>::edge_descriptor e, const Graph& G)const;

  //! @}
  //! \name Parameters
  //! @{

private:

  //! Check that the pseudo-gradient is normalized.
  inline bool is_normalized(void)const;

public:

  //! Set the normalization of the pseudo-gradient to true or false.
  inline void set_is_normalized(bool b);

  //! @}

};//end T_Conformational_clustering_density_function_from_distance_to_neighbors

/**
   \addPackageInternalComponent{Conformational_clustering, 

   \struct T_Conformational_clustering_density_function_from_gaussian

   \brief Density function over the vertices\, and pseudo-gradient over the edges of a graph related to a gaussian distribution.

   \details The density of a vertex is the sum of the distributions of
   the distances to the neighbors. Note that the pseudo-gradient may
   be normalized by the distance between the vertices. In all cases\,
   the distance is stored as a weight of the edges.

   \tparam Kernel Geometric Kernel used for representing the samples.
      
 }
*/
template <class Kernel>
struct T_Conformational_clustering_density_function_from_gaussian
{

  //Types

public:

  typedef T_Conformational_clustering_density_function_from_gaussian<Kernel> Self;

  //! Distance type.
  typedef typename Kernel::FT                                                FT;

  //! \name Attributes
  //! @{

private:

  //! Tag checking that the pseudo-gradient is normalized.
  bool m_is_normalized;

  //! Variance of the Gaussian distribution.
  FT   m_variance;

  //! @}
  //! \name Constructors
  //! @{

public:

  //! Default constructor (pseudo-gradient is not normalized, and Gaussian distribution is normalized).
  inline T_Conformational_clustering_density_function_from_gaussian(void);

  //! @}
  //! \name Functors
  //! @{

public:

  //! Compute the density of a vertex.
  template <class Graph>
  inline FT operator()(typename boost::graph_traits<Graph>::vertex_descriptor u, const Graph& G)const;

  //! Compute the pseudo-gradient of an edge.
  template <class Graph>
  inline FT operator()(typename boost::graph_traits<Graph>::edge_descriptor e, const Graph& G)const;

  //! @}
  //! \name Parameters
  //! @{

private:

  //! Check that the pseudo-gradient is normalized.
  inline bool is_normalized(void)const;

  //! Return the variance of the distribution.
  inline const FT& get_variance(void)const;

public:

  //! Set the normalization of the pseudo-gradient to true or false.
  inline void set_is_normalized(bool b);

  //! Set the variance of the distribution.
  inline void set_variance(const FT& variance);

  //! @}

};//end T_Conformational_clustering_density_function_from_gaussian

//Implementation

template <class Kernel>
T_Conformational_clustering_density_function_from_neighbors<Kernel>::
T_Conformational_clustering_density_function_from_neighbors(void)
  : m_is_normalized(false) 
{ 
}

template <class Kernel>
template <class Graph>
typename T_Conformational_clustering_density_function_from_neighbors<Kernel>::FT
T_Conformational_clustering_density_function_from_neighbors<Kernel>::
operator()(typename boost::graph_traits<Graph>::vertex_descriptor u, const Graph& G)const
{
  return (double)(boost::out_degree(u, G)+1) / (double)boost::num_vertices(G);
}

template <class Kernel>
template <class Graph>
typename T_Conformational_clustering_density_function_from_neighbors<Kernel>::FT
T_Conformational_clustering_density_function_from_neighbors<Kernel>::
operator()(typename boost::graph_traits<Graph>::edge_descriptor e, const Graph& G)const
{
  if(this->m_is_normalized)
    return
      ((*this)(boost::target(e, G), G) - (*this)(boost::source(e, G), G)) / 
      boost::get(boost::edge_weight, G, e);
  else
    return (*this)(boost::target(e, G), G) - (*this)(boost::source(e, G), G);
}

template <class Kernel>
bool
T_Conformational_clustering_density_function_from_neighbors<Kernel>::
is_normalized(void)const
{
  return this->m_is_normalized;
}

template <class Kernel>
void
T_Conformational_clustering_density_function_from_neighbors<Kernel>::
set_is_normalized(bool b)
{
  this->m_is_normalized = b;
}

template <class Kernel>
T_Conformational_clustering_density_function_from_distance_to_neighbors<Kernel>::
T_Conformational_clustering_density_function_from_distance_to_neighbors(void)
  : m_is_normalized(false) 
{ 
}

template <class Kernel>
template <class Graph>
typename T_Conformational_clustering_density_function_from_distance_to_neighbors<Kernel>::FT
T_Conformational_clustering_density_function_from_distance_to_neighbors<Kernel>::
operator()(typename boost::graph_traits<Graph>::vertex_descriptor u, const Graph& G)const
{
  // FT mean = 0;
  // for(typename boost::graph_traits<Graph>::out_edge_iterator it = boost::out_edges(u, G).first;  it != boost::out_edges(u, G).second; it++)
  //   mean += boost::get(boost::edge_weight, G, *it);
  // return mean / boost::out_degree(u, G);
  FT mean = 0;
  for(typename boost::graph_traits<Graph>::out_edge_iterator it = boost::out_edges(u, G).first;  it != boost::out_edges(u, G).second; it++)
    mean += boost::get(boost::edge_weight, G, *it);
  return 1. /  mean;
}

template <class Kernel>
template <class Graph>
typename T_Conformational_clustering_density_function_from_distance_to_neighbors<Kernel>::FT
T_Conformational_clustering_density_function_from_distance_to_neighbors<Kernel>::
operator()(typename boost::graph_traits<Graph>::edge_descriptor e, const Graph& G)const
{
  if(this->m_is_normalized)
    return
      ((*this)(boost::target(e, G), G) - (*this)(boost::source(e, G), G)) / 
      boost::get(boost::edge_weight, G, e);
  else
    return (*this)(boost::target(e, G), G) - (*this)(boost::source(e, G), G);
}

template <class Kernel>
bool
T_Conformational_clustering_density_function_from_distance_to_neighbors<Kernel>::
is_normalized(void)const
{
  return this->m_is_normalized;
}

template <class Kernel>
void
T_Conformational_clustering_density_function_from_distance_to_neighbors<Kernel>::
set_is_normalized(bool b)
{
  this->m_is_normalized = b;
}


template <class Kernel>
T_Conformational_clustering_density_function_from_gaussian<Kernel>::
T_Conformational_clustering_density_function_from_gaussian(void)
  : m_is_normalized(false),
    m_variance(1)
{ 
}

template <class Kernel>
template <class Graph>
typename T_Conformational_clustering_density_function_from_gaussian<Kernel>::FT
T_Conformational_clustering_density_function_from_gaussian<Kernel>::
operator()(typename boost::graph_traits<Graph>::vertex_descriptor u, const Graph& G)const
{
  FT sum = 0;
  for(typename boost::graph_traits<Graph>::out_edge_iterator it = boost::out_edges(u, G).first;  it != boost::out_edges(u, G).second; it++)
    sum += std::exp(CGAL::to_double(boost::get(boost::edge_weight, G, *it))*(-0.5)/this->m_variance);
  return -sum;
}

template <class Kernel>
template <class Graph>
typename T_Conformational_clustering_density_function_from_gaussian<Kernel>::FT
T_Conformational_clustering_density_function_from_gaussian<Kernel>:: 
operator()(typename boost::graph_traits<Graph>::edge_descriptor e, const Graph& G)const
{
  if(this->m_is_normalized)
    return
      ((*this)(boost::target(e, G), G) - (*this)(boost::source(e, G), G)) / 
      boost::get(boost::edge_weight, G, e);
  else
    return (*this)(boost::target(e, G), G) - (*this)(boost::source(e, G), G);
}

template <class Kernel>
bool
T_Conformational_clustering_density_function_from_gaussian<Kernel>:: 
is_normalized(void)const
{
  return this->m_is_normalized;
}

template <class Kernel>
const typename T_Conformational_clustering_density_function_from_gaussian<Kernel>::FT&
T_Conformational_clustering_density_function_from_gaussian<Kernel>:: 
get_variance(void)const
{
  return this->m_variance;
}

template <class Kernel>
void
T_Conformational_clustering_density_function_from_gaussian<Kernel>:: 
set_is_normalized(bool b)
{
  this->m_is_normalized = b;
}

template <class Kernel>
void
T_Conformational_clustering_density_function_from_gaussian<Kernel>:: 
set_variance(const FT& variance)
{
  assert(variance > 0);
  this->m_variance = variance;
}

#endif
