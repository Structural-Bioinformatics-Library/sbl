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

#ifndef _DISTANCE_FUNCTIONS_HPP_
#define _DISTANCE_FUNCTIONS_HPP_

/**
   \file Distance_functions.hpp

   \brief Models for the distance functions used by the landscape explorer algorithms.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

*/

//Geometry

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#ifndef _CGAL_CARTESIAN_H_
#define _CGAL_CARTESIAN_H_
#include <CGAL/Cartesian.h>
#endif

#ifndef _SBL_CSB_LEAST_RMSD_CARTESIAN_HPP_
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

//List of classes
template <class ELSampleType, class NumberType> class T_Euclidean_distance;
template <class ELSampleType, class NumberType> class T_Lrmsd_distance;

/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Euclidean_distance

   \brief Euclidean distance between two conformations.

   \details Euclidean distance between two conformations.

   \tparam ELSampleType Representation of an elevated conformation (has to define a method get_point returning its representationas a D-dimensional point).

   \tparam NumberType Output number type of the distance.
   }
*/
template <class ELSampleType, class NumberType>
class T_Euclidean_distance
{
public:
  typedef NumberType          FT;
  typedef ELSampleType*       Point;
  typedef SBL::Models::T_Conformation_traits<ELSampleType> Conformation_traits;
  
  FT operator()(const ELSampleType* p, const ELSampleType* q)const
  {
    FT d = 0;
    for(std::size_t i = 0; i < Conformation_traits::dimension(*p); i++)
      d += (Conformation_traits::at(*p, i) - Conformation_traits::at(*p, i))*(Conformation_traits::at(*p, i) - Conformation_traits::at(*p, i));
    return CGAL::sqrt(d);
  }
};


/**
   \sbl_add_package_internal_class{Landscape_explorer,

   \class T_Lrmsd_distance

   \brief Least RMSD between two conformations.

   \details Least RMSD between two conformations.

   \tparam ELSampleType Representation of an elevated conformation (has to define a method get_point returning its representationas a D-dimensional point).

   \tparam NumberType Output number type of the distance.
   }
*/
template <class ELSampleType, class NumberType>
class T_Lrmsd_distance
{
public:
  typedef NumberType          FT;
  typedef ELSampleType*      Point;
  typedef typename CGAL::Cartesian_d<FT>::Point_d Point_d;
  typedef SBL::CSB::T_Least_RMSD_cartesian<Point_d> Lrmsd;

  FT operator()(const ELSampleType* p, const ELSampleType* q)const
  {
    return Lrmsd()(p->get_point(), q->get_point());
  }
};


#endif
