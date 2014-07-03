#ifndef _ENERGY_LANDSCAPE_ANALYSIS_TRAITS_HPP_
#define _ENERGY_LANDSCAPE_ANALYSIS_TRAITS_HPP_

#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>

#include <SBL/CSB/Transition_graph_traits_with_vertex_transitions.hpp>

#include "Energy_landscape_transition_graph_topology_module.hpp"



//List of classes
struct Energy_landscape_analysis_traits;
class Transition_graph_topology_input;

struct Energy_landscape_analysis_traits
{

  typedef SBL::Models::T_Elevated_sample<>                               EL_sample;

  typedef EL_sample*                                                     EL_sample_rep;

  typedef SBL::CSB::T_Transition_graph_traits_with_vertex_transitions
  <EL_sample_rep, int, boost::listS, boost::listS>                       Transition_graph_traits;

};//end Energy_landscape_analysis_traits


// Sampling Diversity Module
//i===============================================================================
class Transition_graph_topology_input : public SBL::Modules::Module_input
{

public:

  inline Transition_graph_topology_input(void)
  {assert(false);}


  inline Energy_landscape_analysis_traits::Transition_graph_traits::Graph&
  get_transition_graph(void)
  {assert(false); return *new Energy_landscape_analysis_traits::Transition_graph_traits::Graph();}
}; 

typedef SBL::Modules::T_Energy_landscape_transition_graph_topology_module
<Transition_graph_topology_input, Energy_landscape_analysis_traits>        Transition_graph_topology_module;

#endif
