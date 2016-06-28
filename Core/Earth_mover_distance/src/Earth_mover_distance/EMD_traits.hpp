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
#ifndef _EMD_TRAITS_HPP_
#define _EMD_TRAITS_HPP_

#include <SBL/CSB/Transition_graph_traits_standard.hpp>

#include <SBL/CSB/Transition_graph_traits_compressed.hpp>

#include <SBL/IO/Transition_graph_serialize.hpp>

#include <boost/archive/xml_iarchive.hpp>

#include "Earth_mover_distance_vertices_accessor_transition_graph.hpp"

template <class Kernel, class Distance>
class T_EMD_traits
{
public:
  typedef typename Kernel::Point_d                                         Point_dD;
  typedef SBL::CSB::T_Transition_graph_traits_compressed
  <Point_dD, typename Kernel::FT>                                          Transition_graph_traits;

  typedef Distance                                                         EMD_distance;

  typedef T_Earth_mover_distance_vertices_accessor_transition_graph
  <Transition_graph_traits>                                                EMD_vertices_accessor;

};//end class EMD_traits

#endif
