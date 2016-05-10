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

#ifndef _EXPLORATION_ALGORITHM_TRRT_WITH_VORONOI_EXTENDER_HPP_
#define _EXPLORATION_ALGORITHM_TRRT_WITH_VORONOI_EXTENDER_HPP_

/**
\file Exploration_algorithm_TRRT_with_Voronoi_extender.hpp

   \brief Model of exploration algorithm for TRRT with an extender
   ensuring that an extension is in the Voronoi cell of the selected
   point.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif


#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include<boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#define _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#include <boost/graph/connected_components.hpp>
#endif

//List of classes
template <class ELSampleType>
class T_Sample_extender_for_TRRT_with_Voronoi_extender;

/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Sample_extender_for_TRRT_with_Voronoi_extender

   \brief Model of extender engine for TRRT with the insurance the
   extended point belongs to the Voronoi cell of the selected
   conformation.

   \details Model of extender engine for TRRT with the insurance the
   extended point belongs to the Voronoi cell of the selected
   conformation.

   \tparam ELSampleType Representation of an elevated conformation (has to define a method get_point returning its representationas a D-dimensional point).
   }
*/
template <class ELSampleType>
class T_Sample_extender_for_TRRT
{
public:
  
  typedef T_Sample_extender_for_TRRT<ELSampleType> Self;
    
public:
  
  void add_options(boost::program_options::options_description& options)const
  {
  }
  
  bool check_options(std::string& message)const
  {
    return true;
  }
  
  std::string get_output_prefix(void)const
  {
    return "";
  }
  
  template <class ExplorationAlgorithm, class ExplorationParameters, class Moveset>
  typename ExplorationAlgorithm::EL_sample_type* operator()(ExplorationAlgorithm& explorer, ExplorationParameters& parameters, Moveset& moveset)
  {
    ELSampleType* e = moveset(parameters.get_displace_delta(explorer), *explorer.get_sample(explorer.get_selection()));
    typename ExplorationAlgorithm::EL_sample_rep s = explorer.get_selection();
    typename ExplorationAlgorithm::EL_sample_rep n = parameters.get_sample_rep(explorer.get_selector().find_nearest_sample(e));
									       
    while(s != n)
      {
	e = moveset(parameters.get_displace_delta(explorer), *explorer.get_sample(explorer.get_selection()));
	n = parameters.get_sample_rep(explorer.get_selector().find_nearest_sample(e));
      }
    return e;
  }
 
};//end class T_Sample_extender_for_TRRT_with_Voronoi_extender

#endif
