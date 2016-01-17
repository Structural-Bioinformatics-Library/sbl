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

#ifndef _CONFORMATIONAL_ENSEMBLE_ANALYSIS_TRAITS_HPP_
#define _CONFORMATIONAL_ENSEMBLE_ANALYSIS_TRAITS_HPP_

/**
\file Conformational_ensemble_analysis_traits.hpp

   \brief  Traits class for instantiating the workflow T_Conformational_ensemble_analysis_workflow.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

 */

//Biological models

#ifndef _SBL_MODELS_GEOMETIC_CONFORMATION_TRAITS_HPP_
#include<SBL/Models/Geometric_conformation_traits.hpp>
#endif

//Requirements for modules

#ifndef _CGAL_CARTESIAN_H_
#define _CGAL_CARTESIAN_H_
#include <CGAL/Cartesian.h>
#endif

#ifndef _SBL_CADS_ANN_METRIC_SPACE_PROXIMITY_TREE_HPP_
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#endif

#ifndef _SBL_CADS_ANN_META_HPP_
#include <SBL/CADS/ANN_meta.hpp>
#endif

//List of classes
template <class GeometricKernel, class DistanceFunction, template <class GraphType> class TDensityFunction>
class T_Conformational_ensemble_analysis_traits;


/**
   \sbl_add_package_main_class{Conformational_ensemble_analysis, T_Conformational_ensemble_analysis_traits,
   Traits class for instantiating the workflow T_Conformational_ensemble_analysis_workflow.,

   \details \sbl_applications_traits_doc_header{T_Conformational_ensemble_analysis_workflow}

   \li what is the representation of a conformation (e.g number type of coordinates)\,

   \li what is the distance between two conformations (e.g Euclidean or lRMSD)\,

   \li what is the density calculation used for clustering conformations (e.g as a function of the number of neighbors)\,

   \tparam GeometricKernel Traits class defining various geometric objects\, in particular the number type used for representing the coordinates of a conformation\, and the base representation of a point in dimension D -- see class CGAL::Cartesian_d from the \CGAL library

   \tparam DistanceFunction Functor taking two conformations as input and returning the distance between the two conformations. It has to define the types Point (alias for the conformation) and FT (alias for the number type). An example instantiation is the class SBL::CSB::T_Least_RMSD_cartesian from the package \sbl_ref_package{Molecular_distances} .

   \tparam TDensityFunction Template functor representing a density function over the vertices of a NNG of conformations. The template parameter GraphType is a Boost graph where vertex properties are the conformations. It has to define the types Point (alias for the vertex of the graph) and FT (alias for the returned number type).
 }
*/
template <class GeometricKernel, class DistanceFunction, template <class GraphType> class TDensityFunction>
class T_Conformational_ensemble_analysis_traits
{
public:

  typedef SBL::Models::T_Geometric_conformation_traits<>              Conformation_traits;
  typedef Conformation_traits::Conformation                           Conformation;

  class Distance : public DistanceFunction
  {
  public:
    typedef Conformation Point;
    typename DistanceFunction::FT operator()(const Point& p, const Point& q)
    {
      return DistanceFunction::operator()(p, q);
    }

  };//end class Distance

  typedef Distance                                                            Nearest_neighbors_distance;

  typedef boost::property<boost::edge_weight_t, typename Distance::FT>        Edge_property;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				Conformation, Edge_property>                  Nearest_neighbors_graph;

  // template <class DistanceType>
  // class Nearest_neighbors_query : public SBL::CADS::T_NN_naive<DistanceType>
  // {
  // public:
  //   inline Nearest_neighbors_query(DistanceType& dist) : SBL::CADS::T_NN_naive<DistanceType>(dist){}
  // };//end class Nearest_neighbors_query     

  template <class DistanceType>
  class Nearest_neighbors_query : public SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >
  {
  public:
    inline Nearest_neighbors_query(DistanceType& dist) : SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >(dist){}
  };//end class Nearest_neighbors_query 

  class Distance_graph_function
  {
  public:
    typedef typename GeometricKernel::FT FT;
    typedef typename boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor Point;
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
      return Nearest_neighbors_distance()((*this->m_graph)[u], (*this->m_graph)[v]);
    } 
  };

  typedef TDensityFunction<Nearest_neighbors_graph>                           Morse_function;

  //Required by sampling diversity: representation of an atom of the conformation
  typedef typename CGAL::Cartesian<typename GeometricKernel::FT>::Point_3              Point_3;

  typedef typename GeometricKernel::FT                                                 FT;


};//end Conformational_ensemble_analysis_traits

#endif
