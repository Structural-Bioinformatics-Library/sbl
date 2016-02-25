
#ifndef _TOMATO_TRAITS_HPP_
#define _TOMATO_TRAITS_HPP_ 

/**
\file Instantiations.hpp

\brief Instantiations of ...

\details blablabla
 */

#include<CGAL/Cartesian_d.h>
#include "ABS-core/CADS/Nearest_neighbours_graph.hpp"
#include "ABS-core/GT/Energy_landscape_graph.hpp"
#include "ABS-core/CADS/Tomato.hpp"

#include "Forest_with_roots_embedder.hpp"
#include "Forest_with_roots_embedder_random_leaves.hpp"
#include "Forest_with_roots_embedder_centered_minimal_y_coordinate.hpp"
#include "Eps_dendogram_displayer.hpp"
#include "Eps_graph_displayer.hpp"
#include <boost/program_options.hpp>

/**
\class T_saMSDiag_traits

\brief Instantiate the types for the application


 */

using namespace CADS;
template <class SampleRepresentation, class DistanceType, class OptionsManager>
class T_Tomato_traits
{

  //Parsing the Input
public:

  typedef OptionsManager                                         Options_manager;

  typedef SampleRepresentation                                   Sample_representation;

  typedef DistanceType                                           Distance_type;

public:

  typedef T_ELSample<Sample_representation>                                       EL_sample;

  typedef T_NN_graph_traits<EL_sample>                                            NNG_traits;

  typedef T_Energy_landscape_graph_data_structure<EL_sample,NNG_traits>           Energy_landscape_graph;

  typedef T_Nearest_neighbour_builder<NNG_traits>                                  NNG_builder;
  
  typedef T_Tomato<Energy_landscape_graph>                                         Tomato;   
 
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
  
  //typedef T_Forest_with_roots_embedder
  //typedef T_Forest_with_roots_embedder_random_leaves
  typedef T_Forest_with_roots_embedder_centered_minimal_y_coordinate
  <typename Tomato::DAG, typename Tomato::DAG::Vertex, Children_range>                   Forest_embedder;
  typedef T_Eps_dendogram_displayer<Forest_embedder>                                         Eps_displayer;
  // typedef T_Eps_graph_displayer<Forest_embedder>                                         Eps_displayer;
  
};

#endif
