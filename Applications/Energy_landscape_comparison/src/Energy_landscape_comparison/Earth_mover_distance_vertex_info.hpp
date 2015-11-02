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
//                 Dorian Mazauric <dorian.mazauric@inria.fr>
//                 Christine Roth <christine.roth@inria.fr>
//                
//

#ifndef _EARTH_MOVER_DISTANCE_VERTEX_INFO_HPP_
#define _EARTH_MOVER_DISTANCE_VERTEX_INFO_HPP_

/**
\file Energy_landscape_comparison/Earth_mover_distance_vertex_info.hpp

   \brief  Information for each vertex of the source or demand graph mass / static_mass (reference_mass) / indexGeneral information attached to transition graphs and vertices for EMD.

   \author Frederic Cazals and Tom Dreyfus and Dorian Mazauric and Christine Roth

*/


#include <boost/graph/visitors.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/breadth_first_search.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/graph/graph_utility.hpp>
#include <boost/graph/graph_traits.hpp>


/**
   \sbl_add_package_internal_class{Energy_landscape_comparison, 

   \class T_EMD_vertex_info

   \brief Information for each vertex of the source or demand graph mass / static_mass (reference_mass) / indexGeneral information attached to transition graphs and vertices for EMD.

   \details nformation for each vertex of the source or demand graph mass / static_mass (reference_mass) / indexGeneral information attached to transition graphs and vertices for EMD.

   \tparam TransitionGraphTraits Traits class for manipulating transition graphs.
 }
*/
template <class TransitionGraphTraits>
class T_EMD_vertex_info{
public:
  typedef TransitionGraphTraits                                            Transition_graph_traits;
  typedef typename Transition_graph_traits::Graph                          Transition_graph;
  typedef typename TransitionGraphTraits::Minimum                          Transition_graph_vertex;

  //typedef typename TransitionGraphTraits::Transition_graph_vertex_iterator Vertex_iterator;
  typedef typename boost::graph_traits<Transition_graph>::vertex_iterator Vertex_iterator;

  // Requirements for this class
  typedef typename boost::graph_traits<Transition_graph>::vertex_descriptor   Vertex_descriptor;
  typedef typename boost::graph_traits<Transition_graph>::vertices_size_type  Index_NT;
  
  typedef typename TransitionGraphTraits::Sample_weight                       Mass_NT;
  
protected:
  Transition_graph* m_g;
  double m_epsilon;
  // NB: the static mass is used as reference, and is set once for all at the beginning. 
  // the mass is update along the algorithm
  
  std::map<Transition_graph_vertex, double>   vertex_to_mass;

public:
  T_EMD_vertex_info(): m_g(NULL), m_epsilon(0) {}
  
  Vertex_iterator vertices_begin() {assert(m_g != NULL);return boost::vertices(*m_g).first;}
  Vertex_iterator vertices_end() {assert(m_g != NULL);return boost::vertices(*m_g).second;}
  
  // Iterate over the vertices; see the index and static mass
  void init(Transition_graph* g){
    m_g = g;

    unsigned index = 0;
    Transition_graph_vertex v;
    
    Vertex_iterator itb = vertices_begin(), ite = vertices_end();
    for(; itb != ite; itb++, index++){
      v = *itb;
      this->set_mass(v, TransitionGraphTraits::get_weight(*m_g, v));
    }
  }
  
  Transition_graph& get_graph(void)
  {
    return *this->m_g;
  }
  unsigned get_index(Transition_graph_vertex& v) const{
    assert(m_g != NULL);
    return boost::get(boost::vertex_index, *m_g, v);
  }
  // iff container is vecS; if not, use a map
  Vertex_descriptor get_vertex_descriptor(unsigned index) {
    return index;
    /*
    Vertex_iterator itb = vertices_begin(), ite = vertices_end();
    for(; itb != ite; itb++){
      Vertex_descriptor v = *itb;
      if (get_index(v) == index) return *itb;
    }
    assert(0);
    */
  }

  // the static mass is the reference mass each vertex of the input graph comes with
  // we thus retrieve this mass from the transition graph itself
  double get_mass_static(Transition_graph_vertex v) {
    assert(m_g != NULL);
    return TransitionGraphTraits::get_weight(*m_g, v) + m_epsilon;
  }
  void correct_static_mass_by_epsilon(double epsilon)
  {
    m_epsilon = epsilon;
  }
  void set_mass(Transition_graph_vertex v, double m)        {vertex_to_mass[v] = m;}
  double get_mass(Transition_graph_vertex v) {
    typename std::map<Transition_graph_vertex, double>::iterator it = vertex_to_mass.find(v);
    assert( it != vertex_to_mass.end() );
    return (*it).second;
  }

};


#endif
