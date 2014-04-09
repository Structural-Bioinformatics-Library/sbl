#ifndef _CONFORMATIONAL_CLUSTERING_TRAITS_HPP_
#define _CONFORMATIONAL_CLUSTERING_TRAITS_HPP_ 

/**
\file Conformational_clustering_traits.hpp

\brief Instantiations of the types in Core with types in Models for Conformational_clustering.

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
\class T_Conformational_clustering_traits

\brief Instantiate the types for the application

 */

template <class SampleRep, class FileLoader, class DistanceFunction, class ElevatedGraphTraits>
class T_Conformational_clustering_traits
{

public:

  typedef SampleRep                                              Sample;

  typedef FileLoader                                             File_loader;

  typedef DistanceFunction                                       Distance_function;

  typedef ElevatedGraphTraits                                    Elevated_graph_traits;

  typedef T_Conformational_clustering_traits<SampleRep, 
					     FileLoader,
					     DistanceFunction,
					     ElevatedGraphTraits>Self;

  //NNG definitions

public:

  typedef typename Elevated_graph_traits::Elevated_graph_function                       Elevated_graph_function;

  typedef typename Elevated_graph_traits::Graph                                         Nearest_neighbors_graph;

  typedef typename boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor      NNG_vertex;

  //NNG building

public:

  struct Distance_function_vertices
  {
  public:
    typedef typename DistanceFunction::FT FT;
    typedef NNG_vertex                    Point;
  public:
    DistanceFunction               m_function;
    const Nearest_neighbors_graph* m_G;
  public:
    inline Distance_function_vertices(void)
      : m_G(NULL)
    {
      assert(false);
    }
    inline Distance_function_vertices(const Nearest_neighbors_graph& G)
      : m_G(&G)
    {
    }
    inline FT operator()(NNG_vertex u, NNG_vertex v)const
    {
      assert(this->m_G != NULL);
      return this->m_function((*this->m_G)[u], (*this->m_G)[v]);
    }
  };

  typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Distance_function_vertices>    ANN_proximity_tree;


  typedef SBL::CADS::T_ANN_meta<ANN_proximity_tree>          Nearest_neighbors_query;

  typedef SBL::CADS::Nearest_neighbors_graph_builder_with_edge_weight                       NNG_builder;

  //Morse_theory_based_watershed_transform engine

public:

  typedef SBL::CADS::T_Morse_theory_based_watershed_transform_for_minima<Elevated_graph_traits>                            Watershed_transform_for_minima;

  typedef SBL::CADS::T_Morse_theory_based_watershed_transform_for_maxima<Elevated_graph_traits>                            Watershed_transform_for_maxima;

};

#endif
