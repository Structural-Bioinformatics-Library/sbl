#include <SBL/CSB/TRRT_sampler.hpp>
// #include <string>
#include <iostream>
#include <fstream>
#include "Forest_embedder.hpp"
#include "Eps_graph_displayer.hpp"
#include <stdlib.h>     /* srand, rand */
#include <time.h> 
#include <SBL/CADS/Nearest_neighbours_graph.hpp>

#include <SBL/GT/Energy_landscape_graph.hpp>
#include <SBL/CADS/Tomato.hpp>
#include <SBL/CADS/Persistence_toolbox.hpp>

#include "Forest_with_roots_embedder.hpp"
#include "Forest_with_roots_embedder_random_leaves.hpp"
#include "Forest_with_roots_embedder_centered_minimal_y_coordinate.hpp"
#include "Eps_dendogram_displayer.hpp"

using namespace SBL;
using namespace SBL::CADS;
using namespace ::CADS;

template <class SampleGenerator, class NNGQuery, class HeightEvaluator>
class T_TRRT_sampler_traits
{
public:
  typedef SampleGenerator                       Sample_generator;

  typedef typename Sample_generator::Sample_rep Sample_rep;

  typedef NNGQuery                              NNG_query;

  typedef typename NNG_query::Distance          Distance_function;

  typedef HeightEvaluator                       Height_evaluator;

  struct Sampler_traits
  {
  public:
    typedef Sample_rep       SampleRep;
    typedef SampleGenerator  Sample_generator;
    typedef HeightEvaluator  Height_evaluator;
    typedef NNGQuery         NearestNeighborQueryEngine;
  };

  typedef T_RRT_sampler<Sampler_traits>      TRRT_sampler;

  typedef T_Forest_with_roots_embedder<typename TRRT_sampler::Tree, 
   				       typename TRRT_sampler::Vertex>  Forest_embedder;
  
  typedef T_Eps_graph_displayer<Forest_embedder>                       Eps_displayer;

  typedef T_ELSample<Sample_rep>                                                    EL_sample;
  typedef T_NN_graph_traits<EL_sample>                                            NNG_traits;

  typedef T_Energy_landscape_graph_data_structure<EL_sample, NNG_traits>             Energy_landscape_graph;
  typedef T_Nearest_neighbour_builder<NNG_traits>                                  NNG_builder;

  typedef T_Tomato<Energy_landscape_graph>                                          Tomato;


    struct Children_range
  {
    std::pair<typename Tomato::DAG::Children_iterator, typename Tomato::DAG::Children_iterator>
    operator()(typename Tomato::DAG::Vertex v, const typename Tomato::DAG& G)const
    {
      return std::make_pair(G.children_begin(v), G.children_end(v));
    }
  };
  
struct Get_energy
{
  const typename Tomato::DAG& m_G;
  Get_energy(const typename Tomato::DAG& G):m_G(G){}
  double operator()(typename Tomato::DAG::Vertex v)const
  {
    return this->m_G[v].cp->get_energy();
  }
};


  typedef T_Forest_with_roots_embedder_centered_minimal_y_coordinate
  <typename Tomato::DAG, typename Tomato::DAG::Vertex, Children_range>                   Forest_embedder_tomato;
  typedef T_Eps_dendogram_displayer<Forest_embedder_tomato>                                         Eps_displayer_tomato;
};
