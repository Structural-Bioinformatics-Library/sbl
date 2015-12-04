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

#ifndef _CONFORMATIONAL_ENSEMBLE_COMPARISON_TRAITS_HPP_
#define _CONFORMATIONAL_ENSEMBLE_COMPARISON_TRAITS_HPP_


/**
\file Conformational_ensemble_comparison_traits.hpp

   \brief  Traits class for instantiating the workflow T_Conformational_ensemble_comparison_workflow.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

 */

//Biological models

#ifndef _SBL_MODELS_SAMPLE_AS_POINT_D_HPP_
#include <SBL/Models/Sample_as_point_d.hpp>
#endif

//Requirements for modules

#ifndef _SBL_CADS_ANN_METRIC_SPACE_PROXIMITY_TREE_HPP_
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#endif

#ifndef _SBL_CADS_ANN_META_HPP_
#include <SBL/CADS/ANN_meta.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

//List of classes
template <class GeometricKernel, class DistanceFunctor>
class T_Conformational_ensemble_comparison_traits;


/**
   \sbl_add_package_main_class{Conformational_ensemble_comparison, T_Conformational_ensemble_comparison_traits,
   Traits class for instantiating the workflow T_Conformational_ensemble_comparison_workflow.,

   \details \sbl_applications_traits_doc_header{T_Conformational_ensemble_comparison_workflow}

   \li what is the representation of a conformation (e.g number type of coordinates)

   \li what is the distance between two conformations (e.g Euclidean or lRMSD)

   \tparam GeometricKernel Traits class defining various geometric objects\, in particular the number type used for representing the coordinates of a conformation\, and the base representation of a point in dimension D -- see class CGAL::Cartesian_d from the \CGAL library

   \tparam DistanceFunctor Functor computing the distance between two conformations. It has to define the type Point representing the geometric representation of a conformation and the type FT representing the number type of the distance.
 }
*/
template <class GeometricKernel, class DistanceFunctor>
class T_Conformational_ensemble_comparison_traits
{

public:

  typedef DistanceFunctor                                                                Distance;

  typedef typename Distance::Point                                                       Conformation;
  
  typedef std::vector<Conformation>                                                      Points_container;

  typedef SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<Distance> > Approximated_spatial_search_engine;
      
  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::bidirectionalS, 
				unsigned,        
				boost::property<boost::edge_weight_t,
						typename GeometricKernel::FT> >                   Bipartite_graph;

};//end class T_Conformational_ensemble_comparison_traits


#endif
