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

#ifndef _ENERGY_LANDSCAPE_ANALYSIS_TRAITS_HPP_
#define _ENERGY_LANDSCAPE_ANALYSIS_TRAITS_HPP_


/**
\file Energy_landscape_analysis_traits.hpp

   \brief  Traits class for instantiating the workflow T_Energy_landscape_analysis_workflow.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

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

//Distance

#ifndef _SBL_CSB_LEAST_RMSD_CARTESIAN_HPP_
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#endif

//IO

#ifndef _SBL_IO_INDEX_WRAPPER_HPP_
#include <SBL/IO/Index_wrapper.hpp>
#endif


//List of classes
template <class Kernel>
class T_Energy_landscape_analysis_traits;

/**
   \sbl_add_package_main_class{Energy_landscape_analysis, T_Energy_landscape_analysis_traits,
   Traits class for instantiating the workflow T_Energy_landscape_analysis_workflow.,

   \details \sbl_applications_traits_doc_header{T_Energy_landscape_analysis_workflow}

   \li what is the representation of a conformation (e.g number type of coordinates)

   \tparam Kernel Traits class defining various geometric objects\, in particular the number type used for representing the coordinates of a conformation\, and the base representation of a point in dimension D -- see class CGAL::Cartesian_d from the \CGAL library
 }
*/
template <class Kernel>
class T_Energy_landscape_analysis_traits
{
public:

  typedef SBL::Models::T_Elevated_sample<SBL::Models::T_Sample_as_point_d<typename Kernel::FT> >            EL_sample;

  typedef EL_sample                                                      EL_sample_rep;

  typedef SBL::CSB::T_Least_RMSD_cartesian<EL_sample>                    Distance;

  typedef SBL::CSB::T_Transition_graph_traits_compressed
  <EL_sample_rep, double, boost::vecS, boost::vecS>                      Transition_graph_traits;
  typedef SBL::CSB::T_Transition_graph_traits_standard
  <EL_sample_rep, double, boost::vecS, boost::vecS>                      Transition_graph_traits_standard;

  typedef typename Transition_graph_traits::Graph                        Transition_graph;


  //For Watershed Transform Engine

  typedef typename Transition_graph_traits_standard::Graph               Nearest_neighbors_graph;

  class Distance_graph_function
  {
  public:
    typedef typename Kernel::FT FT;
    typedef typename boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor Vertex;
    typedef SBL::IO::T_Index_wrapper<Vertex>                                         Point;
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
      return Distance()((*this->m_graph)[u.index()], (*this->m_graph)[v.index()]);
    } 
  };

  class Morse_function
  {
  public:
    typedef typename Kernel::FT FT;
    typedef typename Transition_graph_traits_standard::Vertex Vertex;
    typedef SBL::IO::T_Index_wrapper<Vertex>                  Point;
  private:
    Nearest_neighbors_graph* m_G;
  public:
    inline Morse_function(Nearest_neighbors_graph* G = NULL) : m_G(G){}
    inline const FT& operator()(const Point& u)const
    {
      return (*this->m_G)[u.index()].get_height();
    }
  };//end class Morse_function

};//end class T_Energy_landscape_analysis_traits

#endif
