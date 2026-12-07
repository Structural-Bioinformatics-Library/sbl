// Copyright (C) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file Is Part Of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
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
// Author(s)     : Christine Roth
//                 Frédéric Cazals
//                 Tom Dreyfus
//                 
// Contact       : sbl-contact@inria.fr
//

#ifndef _LANDSCAPE_EXPLORER_TRAITS_HPP_
#define _LANDSCAPE_EXPLORER_TRAITS_HPP_


/**
   \file Landscape_explorer_traits.hpp

   \brief  Traits class for instantiating the workflow T_Landscape_explorer_workflow.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

#ifndef STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _STDLIB_H_
#define _STDLIB_H_
#include <stdlib.h>     /* srand, rand */
#endif

#ifndef _STL_TIME_H_
#define _STL_TIME_H_
#include <time.h>
#endif

//List of classes
template <class ExplorationAlgorithm, class ExplorationParameters, class DistanceFunction, class QuencherSample>
class T_Landscape_explorer_traits;


/**
   \sbl_add_package_main_class{Landscape_explorer, T_Landscape_explorer_traits,
   Traits class for instantiating the workflow T_Landscape_explorer_workflow.,

   \details \sbl_applications_traits_doc_header{T_Landscape_explorer_workflow}

   \li what is the algorithm used for exploring (e.g basins hopping\, TRRT\, etc.)\,

   \li what are the format of the parameters used for the exploration (e.g temperature\, displace delta etc.)\,

   \li what is the metric used for comparing two conformations (e.g lRMSD\, Euclidean distance)\,

   \li how to minimize a conformation following its energy and the gradient of its energy (e.g without any constraint)\,

   \tparam ExplorationAlgorithm Algorithm for exploring a landscape\, such as basins hopping (see T_Exploration_algorithm_basins_hopping). It provides base functionnalities for selecting\, extending and inserting a sample in a database of conformations.

   \tparam ExplorationParameters Data structure grouping the non contextual parameters used during the algorithm (i.e the parameters are not depending on the nature of the class ExplorationAlgorithm). It manages the way parameters are loaded\, stored\, updated and accessed. For example\, the class T_Exploration_parameters_default stores each parameter uniquely\, while the class T_Exploration_parameters_with_memory stores one set of parameters for each registered sample.

   \tparam DistanceFunction Functor taking two conformations as input and returning the distance between the two conformations. It has to define the types Point (alias for the conformation) and FT (alias for the number type). An example instantiation is the class SBL::CSB::T_Least_RMSD_cartesian from the package \sbl_ref_package{Molecular_distances} .

   \tparam QuencherSample functor taking a conformation as input and returning\, if possible\, a minimization of the input conformation. It uses the package \sbl_ref_package{Real_value_function_minimizer} for minimizing.
 }
*/
template <class ExplorationAlgorithm, class ExplorationParameters, class DistanceFunction, class QuencherSample>
class T_Landscape_explorer_traits
{
public:

  //! Algorithm for exploring a landscape, such as basins hopping (see T_Exploration_algorithm_basins_hopping). It provides base functionnalities for selecting, extending and inserting a sample in a database of conformations.
  typedef ExplorationAlgorithm                             Exploration_algorithm;

  //! Data structure grouping the non contextual parameters used during the algorithm (i.e the parameters are not depending on the nature of the class ExplorationAlgorithm). It manages the way parameters are loaded, stored, updated and accessed. For example, the class T_Exploration_parameters_default stores each parameter uniquely, while the class T_Exploration_parameters_with_memory stores one set of parameters for each registered sample.
  typedef ExplorationParameters                            Exploration_parameters;
  
  typedef DistanceFunction                                 Distance_function;

  typedef QuencherSample                                   Quencher;

  typedef typename Exploration_parameters::Is_lower_sample Is_lower_sample;

  typedef typename ExplorationAlgorithm::FT                FT;

  typedef typename ExplorationAlgorithm::EL_sample_type    EL_sample_type;

  typedef typename ExplorationAlgorithm::EL_sample_rep     EL_sample_rep;
  
};//end class T_Landscape_explorer_traits


#endif
