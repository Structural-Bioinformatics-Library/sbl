
#ifndef _SAMSDIAG_TRAITS_HPP_
#define _SAMSDIAG_TRAITS_HPP_ 

/**
\file Instantiations.hpp

\brief Instantiations of ...

\details blablabla
 */

#include<CGAL/Cartesian_d.h>
#include "ABS-core/CADS/Nearest_neighbours_graph.hpp"
#include "ABS-core/GT/Energy_landscape_graph.hpp"

#include "Morse_vector_field.hpp"
#include "Morse_complex_data_structure.hpp"
#include "Morse_decomposition.hpp"
#include "Morse_decomposition_data_structure.hpp"

#include "Forest_with_roots_embedder_centered_connected_component.hpp"
#include "Forest_with_roots_embedder_sorted_leaves_by_y_coordinate.hpp"
#include "Eps_graph_displayer.hpp"

/**
\class T_saMSDiag_traits

\brief Instantiate the types for the application


 */
template <class SampleRepresentation, class DistanceType,
	  class OptionsManager>
class T_saMSDiag_traits
{

  //Parsing the Input
public:

  typedef OptionsManager                                         Options_manager;

  typedef SampleRepresentation                                   Sample_representation;

  typedef DistanceType                                           Distance_type;

public:

  typedef T_ELSample<Sample_representation>                                        EL_sample;
  typedef T_MorseSample<EL_sample>                                                 Morse_sample; 
  typedef T_NN_graph_traits<Morse_sample>                                          NNG_traits;

  typedef T_Energy_landscape_graph_data_structure<Morse_sample,NNG_traits>         Energy_landscape_graph;
  typedef T_Morse_vector_field_data_structure<Morse_sample>                        Morse_vector_field;
  typedef T_Morse_complex_data_structure<Morse_sample>                             Morse_complex;
  typedef T_Morse_decomposition<Morse_sample, Morse_vector_field, Morse_complex>   Morse_decomposition_algo;
  typedef T_Nearest_neighbour_builder<NNG_traits>                                  NNG_builder;
 
  struct Children_range
  {
    std::pair<typename  Morse_complex::Hasse_diagram_cp::Children_iterator, typename  Morse_complex::Hasse_diagram_cp::Children_iterator>
    operator()(typename  Morse_complex::Hasse_diagram_cp::Vertex v, const typename  Morse_complex::Hasse_diagram_cp& G)const
    {
      return std::make_pair(G.children_begin(v), G.children_end(v));
    }
  };
  
struct Get_energy
{
  const typename Morse_complex::Hasse_diagram_cp& m_G;
  Get_energy(const typename Morse_complex::Hasse_diagram_cp& G):m_G(G){}
  double operator()(typename Morse_complex::Hasse_diagram_cp::Vertex v)const
  {
    return this->m_G[v].cp->get_energy();
  }
};
  
  typedef T_Forest_with_roots_embedder_sorted_leaves_by_y_coordinate
  //typedef T_Forest_with_roots_embedder_centered_connected_component
 <typename Morse_complex::Hasse_diagram_cp, typename Morse_complex::Hasse_diagram_cp::Vertex, Children_range>                   Forest_embedder;
  typedef T_Eps_graph_displayer<Forest_embedder>                                         Eps_displayer;
};

#endif
