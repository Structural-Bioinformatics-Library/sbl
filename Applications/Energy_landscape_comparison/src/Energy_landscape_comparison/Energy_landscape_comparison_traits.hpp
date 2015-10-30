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

//Biological models

#ifndef _SBL_MODELS_ELEVATED_SAMPLE_HPP_
#include <SBL/Models/Elevated_sample.hpp>
#endif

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
#include <SBL/Models/Elevated_sample.hpp>

//EMD
#ifndef _EART_MOVER_DISTANCE_VERTEX_INFO_HPP_
#include "Earth_mover_distance_vertex_info.hpp"
#endif

//Distance

#ifndef _SBL_CSB_LEAST_RMSD_CARTESIAN_HPP_
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#endif


//List of classes
template <class Kernel>
class T_Energy_landscape_comparison_traits;


/**
   \sbl_add_package_main_class{Energy_landscape_comparison, T_Energy_landscape_comparison_traits,
   Traits class for instantiating the workflow T_Energy_landscape_comparison_workflow.,

   \details \sbl_applications_traits_doc_header{T_Energy_landscape_comparison_workflow}

   \li what is the representation of a conformation (e.g number type of coordinates)

   \tparam Kernel Traits class defining various geometric objects\, in particular the number type used for representing the coordinates of a conformation\, and the base representation of a point in dimension D -- see class CGAL::Cartesian_d from the \CGAL library
 }
*/
template <class Kernel>
class T_Energy_landscape_comparison_traits
{

public:

  typedef SBL::Models::T_Elevated_sample<SBL::Models::T_Sample_as_point_d<typename Kernel::FT> >            EL_sample;

  typedef EL_sample                                                      EL_sample_rep;

  typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<EL_sample>     Least_RMSD;

  struct EMD_distance_base
  {
    typedef EL_sample_rep           Point; 
    typedef typename Least_RMSD::FT Distance_number_type;
    typedef typename Least_RMSD::FT FT;
    inline FT operator()(const Point& p, const Point& q)const
    {
      return Least_RMSD()(p, q);
    }
  };

  typedef SBL::CSB::T_Transition_graph_traits_compressed
  <EL_sample_rep, double, boost::vecS, boost::vecS>                     Transition_graph_traits;

  typedef typename Transition_graph_traits::Graph                       EMD_graph;

  typedef T_EMD_vertex_info<Transition_graph_traits>                    EMD_vertex_info_accessor;

};//end class T_Energy_landscape_comparison_traits


#endif
