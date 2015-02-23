#ifndef _ENERGY_LANDSCAPE_COMPARISON_TRAITS_HPP_
#define _ENERGY_LANDSCAPE_COMPARISON_TRAITS_HPP_

#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include "Earth_mover_distance_vertex_info.hpp"

#include <SBL/CSB/Transition_graph_traits_standard.hpp>
#include <SBL/CSB/Transition_graph_traits_compressed.hpp>
#include <SBL/IO/Transition_graph_serialize.hpp>


#include <SBL/CSB/Least_RMSD_cartesian.hpp>




//List of classes
template <class Kernel>
class T_Energy_landscape_comparison_traits;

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
      return Least_RMSD()(SBL::Models::get_sample(p), SBL::Models::get_sample(q));
    }
  };

  typedef SBL::CSB::T_Transition_graph_traits_compressed
  <EL_sample_rep, double, boost::vecS, boost::vecS>                     Transition_graph_traits;

  typedef typename Transition_graph_traits::Graph                       EMD_graph;

  typedef T_EMD_vertex_info<Transition_graph_traits>                    EMD_vertex_info_accessor;

};//end class T_Energy_landscape_comparison_traits


#endif
