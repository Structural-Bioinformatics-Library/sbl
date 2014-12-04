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
//                
//                
#ifndef _MORSE_THEORY_BASED_WATERSHED_TRANSFORM_TRAITS_HPP_
#define _MORSE_THEORY_BASED_WATERSHED_TRANSFORM_TRAITS_HPP_


#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>

#include <SBL/GT/Morse_theory_based_watershed_transform.hpp>

#include <boost/serialization/utility.hpp>

//List of classes
template <class Kernel, class DistanceBase>
struct T_Morse_theory_based_watershed_transform_traits;

template <class Kernel, class DistanceBase>
struct T_Morse_theory_based_watershed_transform_traits
{

  typedef typename Kernel::Point_d                                            Point_d;

  typedef typename Kernel::FT                                                 FT;

  typedef std::pair<Point_d,  typename Kernel::FT>                            Elevated_point;

  typedef boost::property<boost::edge_weight_t, typename DistanceBase::FT>    Edge_property;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				Elevated_point, Edge_property>                Nearest_neighbors_graph;

  struct Nearest_neighbors_distance : public DistanceBase
  {
    typedef Elevated_point Point;
    inline typename DistanceBase::FT operator()(const Point& p, const Point& q)const{return DistanceBase::operator()(p.first, q.first);}
  };//end struct Distance

  template <class DistanceType>
  struct Nearest_neighbors_query : public SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >
  {
    inline Nearest_neighbors_query(DistanceType& dist) : SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >(dist){}
  };//end struct Nearest_neighbors_query 
  
  //For Watershed Transform Engine
  typedef typename boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor Graph_vertex;

  class Get_adjacent_vertices
  {
  public:
    const Nearest_neighbors_graph* graph;
    template <class OutputIterator>
    OutputIterator operator()(Graph_vertex u, OutputIterator out)const
    {
      return std::copy(boost::adjacent_vertices(u, *graph).first, boost::adjacent_vertices(u, *graph).second, out);
    }
  };

  class Height_function
  {
  public:
    typedef typename Kernel::FT       FT;
    typedef Graph_vertex              Point;

    const Nearest_neighbors_graph* graph;
    const FT& operator()(Graph_vertex u)const
    {
      return (*graph)[u].second;
    }
  };

};//end Morse_theory_based_watershed_transform_traits


#endif
