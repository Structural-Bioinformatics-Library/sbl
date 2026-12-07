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

#ifndef _ENERGY_LANDSCAPE_COMPARISON_TRAITS_HPP_
#define _ENERGY_LANDSCAPE_COMPARISON_TRAITS_HPP_

/**
\file Energy_landscape_comparison_traits.hpp

   \brief  Traits class for instantiating the workflow T_Energy_landscape_analysis_workflow.

   \author Frederic Cazals and Tom Dreyfus and Dorian Mazauric and Christine Roth

*/

//Transition Graph

#ifndef _SBL_CSB_TRANSITION_GRAPH_TRAITS_STANDARD_HPP_
#include <SBL/CSB/Transition_graph_traits_standard.hpp>
#endif

#ifndef _SBL_CSB_TRANSITION_GRAPH_TRAITS_COMPRESSED_HPP_
#include <SBL/CSB/Transition_graph_traits_compressed.hpp>
#endif

#ifndef _SBL_IO_TRANSITION_GRAPH_SERIALIZE_HPP_
#include <SBL/IO/Transition_graph_serialize.hpp>
#endif

//EMD
#ifndef _EART_MOVER_DISTANCE_VERTICES_ACCESSOR_TRANSITION_GRAPH_HPP_
#include "Earth_mover_distance_vertices_accessor_transition_graph.hpp"
#endif

#include <iostream>

//List of classes
template <class GeometricKernel, class ELSample, class DistanceType>
class T_Energy_landscape_comparison_traits;


/**
   \sbl_add_package_main_class{Energy_landscape_comparison, T_Energy_landscape_comparison_traits,
   Traits class for instantiating the workflow T_Energy_landscape_comparison_workflow.,

   \details \sbl_applications_traits_doc_header{T_Energy_landscape_comparison_workflow}

   \li what is the representation of a conformation (e.g number type of coordinates).

   \tparam GeometricKernel Traits class defining various geometric objects\, in particular the number type used for representing the coordinates of a conformation\, and the base representation of a point in dimension D -- see class CGAL::Cartesian_d from the \CGAL library.

   \tparam ELSample Representation of a conformation enriched by a height that is typically its energy.

   \tparam Distance Functor returning the distance between two conformations. It has to define the types Point representing the conformation\, and the type FT representing the returned value type.
 }
*/
template <class GeometricKernel, class ELSample, class DistanceType>
class T_Energy_landscape_comparison_traits
{

public:

  typedef DistanceType                                                   Distance;

  typedef ELSample                                                       EL_sample;

  struct EMD_distance
  {
    typedef EL_sample               Point; 
    typedef typename Distance::FT   FT;
    inline FT operator()(const Point& p, const Point& q)const
    {
      return Distance()(p, q);
    }
  };

  typedef SBL::CSB::T_Transition_graph_traits_compressed
  <EL_sample, double, boost::vecS, boost::vecS>                         Transition_graph_traits;

  typedef typename Transition_graph_traits::Graph                       EMD_graph;

  typedef T_Earth_mover_distance_vertices_accessor_transition_graph
  <Transition_graph_traits>                                             EMD_vertices_accessor;

};//end class T_Energy_landscape_comparison_traits


#endif
