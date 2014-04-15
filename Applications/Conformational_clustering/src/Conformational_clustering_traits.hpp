#ifndef _CONFORMATIONAL_CLUSTERING_TRAITS_HPP_
#define _CONFORMATIONAL_CLUSTERING_TRAITS_HPP_ 

/**
   \file Conformational_clustering_traits.hpp

   \brief Instantiations of the types in Core with types in Models for Conformational_clustering.

   \author Tom Dreyfus

 */

#ifndef _SBL_CADS_ELEVATED_GRAPH_TRAITS_HPP_
#include "SBL/CADS/Elevated_graph_traits.hpp"
#endif

#ifndef _SBL_CADS_MORSE_THEORY_BASED_WATERSHED_TRANSFORM_HPP_
#include <SBL/CADS/Morse_theory_based_watershed_transform.hpp>
#endif

#ifndef _SBL_CADS_ANN_METRIC_SPACE_PROXIMITY_TREE_HPP_
#include "SBL/CADS/ANN_metric_space_proximity_tree.hpp"
#endif

#ifndef _SBL_CADS_ANN_META_HPP_
#include "SBL/CADS/ANN_meta.hpp"
#endif

#ifndef _SBL_CADS_NEAREST_NEIGHBORS_GRAPH_BUILDER_HPP_
#include "SBL/CADS/Nearest_neighbors_graph_builder.hpp"
#endif

//List of classes
template <class SampleRep, class FileLoader, class DistanceFunction, class ElevatedGraphTraits>
class T_Conformational_clustering_traits;


/**
   \addPackageComponent{Conformational_clustering, T_Conformational_clustering_traits,

   Conformational_clustering_traits.hpp,

   Traits class defining the types used in the package,

   \tparam SampleRep Representation of a sample in a d-dimensional
   space.  There is no strict requirement on the representation of a
   sample\, so any model can be used at this point. A simple example
   of sample is the d-dimensional point from the CGAL library
   (CGAL::Point_d)\, allowing to represent for example a molecular
   conformation.
   

   \tparam FileLoader Model of a loader for a file containing the
   input samples.  A number of models are avalaible from the package
   \refPackage{FileLoader}. The \refPackage{FileLoader} has to comply
   with the SampleRep model (if SampleRep is CGAL::Point_d\, then the
   file loader will be a loader of CGAL::Point_d\, e.g
   SBL::Models::T_Points_d_file_loader)

   \tparam DistanceFunction Distance between two samples (e.g\, the
   euclidean distance in dimension d).  It is a functor taking as
   arguments two points and returning the distance between the
   points. It has to define the Point type (here\, a pointer over a
   sample)\, and the number type FT used for representing the
   distance.
   
   \tparam ElevatedGraphTraits Traits class defining the types for
   using an elevated graph. As referred in the package
   \refPackage{Elevated_graph_traits}\, an elevated graph is just a
   graph with a function defined over the vertices and edges of the
   graph: if a vertex is the argument\, the height of the vertex is
   returned; if an edge is the argument\, the pseudo-gradient is
   returned. Three example of elevating functions are proposed:
   T_Conformational_clustering_density_function_from_neighbors\,
   T_Conformational_clustering_density_function_from_distance_to_neighbors\,
   T_Conformational_clustering_density_function_from_gaussian . By
   default\, the second one is used.
   
 }
*/
template <class SampleRep, class FileLoader, class DistanceFunction, class ElevatedGraphTraits>
class T_Conformational_clustering_traits
{

      //Types

public:

  typedef SampleRep                                              Sample;

  typedef FileLoader                                             File_loader;

  typedef DistanceFunction                                       Distance_function;

  typedef ElevatedGraphTraits                                    Elevated_graph_traits;

  typedef T_Conformational_clustering_traits<SampleRep, 
					     FileLoader,
					     DistanceFunction,
					     ElevatedGraphTraits>Self;

  //! \name Nearest Neighbors Graph Types
  //! @{

public:

  //! The elevating function type (see \refPackage{Elevated_graph_traits}).
  typedef typename Elevated_graph_traits::Elevated_graph_function                       Elevated_graph_function;

  //! The elevated graph, used as a nearest neighbors graph over the samples (see \refPackage{Elevated_graph_traits}).
  typedef typename Elevated_graph_traits::Graph                                         Nearest_neighbors_graph;

  //! Representation of a vertex in the nearest neighbors graph.
  typedef typename boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor      NNG_vertex;
    
  //! @}
  //! \name Nearest Neighbors Graph Build
  //! @{

public:

  struct Distance_function_for_NNG_vertices;

  //! Randomized proximity tree algorithm for searching the nearest neighbors of a point (see \refPackage{Spatial_search}).
  typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Distance_function_for_NNG_vertices>    ANN_proximity_tree;

  //! Nearest Neighbors Query engine using the proximity forest algorithm (see \refPackage{Spatial_search}).
  typedef SBL::CADS::T_ANN_meta<ANN_proximity_tree>          Nearest_neighbors_query;

  //! Builder of a nearest neighbors graph (see \refPackage{Nearest_neighbors_graph_builder}).
  typedef SBL::CADS::Nearest_neighbors_graph_builder_with_edge_weight                       NNG_builder;

    
  //! @}
  //! \name Morse Theory Based Watershed Transform Engine
  //! @{

public:

  //! Maxima version of the engine used for building the clusters of samples (see \refPackage{Morse_theory_based_watershed_transform}).
  typedef SBL::CADS::T_Morse_theory_based_watershed_transform_for_maxima<Elevated_graph_traits>                            Watershed_transform_for_maxima;

  //! @}

};//end class T_Conformational_clustering_traits

//Implementation

//! \brief Distance function between the vertices of Nearest_neighbors_graph, deduced from DistanceFunction.
template <class SampleRep, class FileLoader, class DistanceFunction, class ElevatedGraphTraits>
struct T_Conformational_clustering_traits<SampleRep, FileLoader, DistanceFunction, ElevatedGraphTraits>::
Distance_function_for_NNG_vertices
{

  //Types

public:

  typedef Distance_function_for_NNG_vertices  Self;

  //! Distance type.
  typedef typename DistanceFunction::FT       FT;

  //! Point type, that is a vertex.
  typedef NNG_vertex                          Point;

private:

  //! Base function between the samples.
  DistanceFunction                      m_function;

  //! Nearest neighbors graph whose vertices are the samples.
  const Nearest_neighbors_graph*        m_G;

public:

  //! Default constructor (has to be defined, but not used).
  inline Distance_function_for_NNG_vertices(void)
    : m_G(NULL)
  {
    assert(false);
  }

  //! Constructor with the nearest neighbors graph.
  inline Distance_function_for_NNG_vertices(const Nearest_neighbors_graph& G)
    : m_G(&G)
  {
  }

  //! The functor returning the distance between two vertices.
  inline FT operator()(NNG_vertex u, NNG_vertex v)const
  {
    assert(this->m_G != NULL);
    return this->m_function((*this->m_G)[u], (*this->m_G)[v]);
  }

};//end struct Distance_function_for_NNG_vertices

#endif
