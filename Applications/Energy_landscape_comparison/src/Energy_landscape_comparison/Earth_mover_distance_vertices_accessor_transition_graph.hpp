// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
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
//                 Dorian Mazauric <dorian.mazauric@inria.fr>
//                
//
#ifndef  _EARTH_MOVER_DISTANCE_VERTICES_ACCESSOR_TRANSITION_GRAPH_HPP_
#define  _EARTH_MOVER_DISTANCE_VERTICES_ACCESSOR_TRANSITION_GRAPH_HPP_

/**
   \file Energy_landscape_comparison/Earth_mover_distance_vertices_accessor_transition_graph.hpp

   \brief EMD vertices accessor where the container is a transition graph (see package Transition_graphs)

   \author Frederic Cazals and Tom Dreyfus
*/


#include <vector>
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/graph_traits.hpp>

    
//List of classes
template <class TransitionGraphTraits> class T_Earth_mover_distance_vertices_accessor_transition_graph;

template <class TransitionGraphTraits>
class T_Earth_mover_distance_vertices_accessor_transition_graph
{
public:

  typedef T_Earth_mover_distance_vertices_accessor_transition_graph
  <TransitionGraphTraits>                                     Self;
 
  typedef typename TransitionGraphTraits::Graph               Vertices_container;
  
  typedef typename TransitionGraphTraits::Minimum             Vertex_rep;

  typedef boost::graph_traits<Vertices_container>             Graph_traits;
  
  typedef typename Graph_traits::vertex_iterator              Vertices_iterator;
      
  typedef typename Graph_traits::adjacency_iterator           Adjacent_vertices_iterator;

  typedef typename TransitionGraphTraits::Sample_weight       FT;

  typedef unsigned                                            Index_type;
  
  typedef typename TransitionGraphTraits::Sample_rep          Vertex_value;
  
  static inline unsigned get_number_of_vertices(const Vertices_container& C){return boost::num_vertices(C);}
  
  static inline unsigned get_number_of_edges(const Vertices_container& C){return boost::num_edges(C);}
  
  static inline Vertices_iterator vertices_begin(const Vertices_container& C){return boost::vertices(C).first;}
  
  static inline Vertices_iterator vertices_end(const Vertices_container& C){return boost::vertices(C).second;}
  
  static inline Adjacent_vertices_iterator vertices_begin(const Vertices_container& C, Vertex_rep v){return boost::adjacent_vertices(v, C).first;}
  
  static inline Adjacent_vertices_iterator vertices_end(const Vertices_container& C, Vertex_rep v){return boost::adjacent_vertices(v, C).second;}
  
  static inline bool are_adjacent(const Vertices_container& C, Vertex_rep u, Vertex_rep v){return boost::edge(u, v, C).second;}
      
  static inline Index_type get_index(const Vertices_container& C, Vertex_rep v){return boost::get(boost::vertex_index, C, v);}
  
  static inline Vertex_rep get_rep(const Vertices_container& C, Index_type i)
  {
    Vertices_iterator it = Self::vertices_begin(C);
    std::advance(it, i);
    return *it;
  }
  
  static inline const Vertex_value& get_value(Vertices_container& C, Vertex_rep v){return TransitionGraphTraits::get_sample(C, v);}

  static inline void set_mass(Vertices_container& C, Vertex_rep v, const FT& mass){TransitionGraphTraits::set_weight(C, v, mass);}

  static inline const FT& get_mass(Vertices_container& C, Vertex_rep v){return TransitionGraphTraits::get_weight(C, v);}
  
};//end class T_Earth_mover_distance_vertices_accessor_transition_graph
  


#endif
