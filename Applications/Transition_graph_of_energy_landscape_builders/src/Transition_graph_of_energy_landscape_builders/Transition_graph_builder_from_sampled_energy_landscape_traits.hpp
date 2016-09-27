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
//                 Christine Roth <christine.roth@inria.fr>
//                
//

#ifndef _TRANSITION_GRAPH_BUILDER_FROM_SAMPLED_ENERGY_LANDSCAPE_TRAITS_HPP_
#define _TRANSITION_GRAPH_BUILDER_FROM_SAMPLED_ENERGY_LANDSCAPE_TRAITS_HPP_

/**
\file Transition_graph_builder_from_sampled_energy_landscape_traits.hpp

   \brief  Traits class for instantiating the workflow T_Transition_graph_builder_from_sampled_energy_landscape_workflow.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

//Transition Graph

#ifndef _SBL_CSB_TRANSITION_GRAPH_TRAITS_COMPRESSED_HPP_
#include <SBL/CSB/Transition_graph_traits_compressed.hpp>
#endif

//Module Requirements

#ifndef _SBL_GT_ANN_METRIC_SPACE_PROXIMITY_TREE_HPP_
#include <SBL/GT/ANN_metric_space_proximity_tree.hpp>
#endif

#ifndef _SBL_GT_ANN_META_HPP_
#include <SBL/GT/ANN_meta.hpp>
#endif

#ifndef _CGAL_CARTESIAN_H_
#define _CGAL_CARTESIAN_H_
#include <CGAL/Cartesian.h>
#endif

//IO

// #ifndef _SBL_IO_INDEX_WRAPPER_HPP_
// #include <SBL/IO/Index_wrapper.hpp>
// #endif

//List of classes
template <class GeometricKernel, class DistanceFunction, template <class GraphType> class TDensityFunction>
class T_Transition_graph_builder_from_sampled_energy_landscape_traits;


/**
   \sbl_add_package_main_class{Transition_graph_of_energy_landscape_builders, T_Transition_graph_builder_from_sampled_energy_landscape_traits,
   Traits class for instantiating the workflow T_Transition_graph_builder_from_sampled_energy_landscape_workflow.,

   \details \sbl_applications_traits_doc_header{T_Transition_graph_builder_from_sampled_energy_landscape_workflow}

   \li what is the representation of a conformation (e.g number type of coordinates)

   \li what is the distance between two conformations

   \li what is the density of a conformation in the sample in a given nearest neighbor graph

   \tparam GeometricKernel Traits class defining various geometric objects\, in particular the number type used for representing the coordinates of a conformation\, and the base representation of a point in dimension D -- see class CGAL::Cartesian_d from the \CGAL library

   \tparam DistanceFunction Functor returning the distance between two conformations. It has to define the  types Point (alias for a Conformation) and FT (alias for the returned number type)

   \tparam TDensityFunction Functor returning the density of a conformation represented by a vertex in a nearest neighbor graph. The template parameter isthe type of the nearest neighbor graph.
 }
*/
template <class GeometricKernel, class DistanceFunction, template <class GraphType> class TDensityFunction>
class T_Transition_graph_builder_from_sampled_energy_landscape_traits
{ 
public:

  typedef DistanceFunction                                                    Distance;
  
  typedef Distance                                                            Nearest_neighbors_distance;

  typedef typename Distance::Point                                            EL_sample_rep;
  
  typedef boost::property<boost::edge_weight_t, typename GeometricKernel::FT>          Edge_property;
  
  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				EL_sample_rep, Edge_property>                 Nearest_neighbors_graph;

  template <class DistanceType>
  class Nearest_neighbors_query : public SBL::GT::T_ANN_meta<SBL::GT::T_ANN_metric_space_proximity_tree<DistanceType> >
  {
  public:
    inline Nearest_neighbors_query(DistanceType& dist) : SBL::GT::T_ANN_meta<SBL::GT::T_ANN_metric_space_proximity_tree<DistanceType> >(dist){}
  };//end class Nearest_neighbors_query 

  class Distance_graph_function
  {
  public:
    typedef typename GeometricKernel::FT FT;
    typedef typename boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor Vertex;
    // typedef SBL::IO::T_Index_wrapper<Vertex>                                         Point;
    typedef Vertex                                         Point;
  private:
    const Nearest_neighbors_graph* m_graph;
  public:
    inline Distance_graph_function(const Nearest_neighbors_graph* graph = NULL)
      : m_graph(graph)
    {
      assert(graph != NULL);
    }
    inline FT operator()(const Point& u, const Point& v)const
    {
      // return Nearest_neighbors_distance()((*this->m_graph)[u.index()], (*this->m_graph)[v.index()]);
      return Nearest_neighbors_distance()((*this->m_graph)[u], (*this->m_graph)[v]);
    } 
  };

  typedef TDensityFunction<Nearest_neighbors_graph>                           Morse_function;

  //Required by sampling diversity: representation of an atom of the conformation
  typedef typename CGAL::Cartesian<typename GeometricKernel::FT>::Point_3              Point_3;

  typedef typename GeometricKernel::FT                                                 FT;

  typedef SBL::CSB::T_Transition_graph_traits_compressed
  <EL_sample_rep, typename GeometricKernel::FT, boost::vecS>                           Transition_graph_traits;
  typedef typename Transition_graph_traits::Graph                             Transition_graph;

};//end class T_Transition_graph_builder_from_sampled_energy_landscape_traits

void operator>>(std::istream& in, std::pair<unsigned, unsigned>& p)
{
  in >> p.first;
  in >> p.second;
}

#endif
