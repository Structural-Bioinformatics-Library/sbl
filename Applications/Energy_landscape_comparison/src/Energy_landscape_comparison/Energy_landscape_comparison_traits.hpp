#ifndef _ENERGY_LANDSCAPE_COMPARISON_TRAITS_HPP_
#define _ENERGY_LANDSCAPE_COMPARISON_TRAITS_HPP_

#include <SBL/Models/Elevated_sample.hpp>
#include "Numbers_file_loader.hpp"
#include "Transition_graph_loader.hpp"
#include "Earth_mover_distance_vertex_info.hpp"

#include <SBL/CSB/Transition_graph_traits_with_vertex_transitions.hpp>
#include <SBL/CSB/Transition_graph_traits_with_edge_transitions.hpp>
#include <SBL/IO/Transition_graph_serialize.hpp>


#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <SBL/Modules/Earth_mover_distance_module.hpp>




//List of classes
struct Energy_landscape_comparison_traits;
class EMD_input;

struct Energy_landscape_comparison_traits
{

  typedef SBL::Models::T_Elevated_sample<>                               EL_sample;

  typedef EL_sample*                                                     EL_sample_rep;

  typedef SBL::CSB::T_Least_RMSD_cartesian<EL_sample>                    Least_RMSD;

  struct EMD_distance_base
  {
    typedef EL_sample_rep           Point; 
    typedef typename Least_RMSD::FT Distance_number_type;
    typedef typename Least_RMSD::FT FT;
    inline FT operator()(const Point& p, const Point& q)const
    {
      return Least_RMSD()(*p, *q);
    }
  };

  typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions
  <EL_sample_rep, double, boost::vecS, boost::vecS>                     Transition_graph_traits;

  typedef typename Transition_graph_traits::Graph                       EMD_graph;

  typedef T_EMD_vertex_info<Transition_graph_traits>                    EMD_vertex_info_accessor;

};//end Energy_landscape_comparison_traits


typedef SBL::Models::T_Transition_graph_loader
<boost::archive::xml_iarchive,
 Energy_landscape_comparison_traits::Transition_graph_traits>  Transition_graph_loader;

typedef SBL::Models::T_Numbers_file_loader< Energy_landscape_comparison_traits::EL_sample::Kernel::FT>  Energies_loader;

// Sampling Diversity Module
//i===============================================================================
class EMD_input : public SBL::Modules::Module_input
{

public:
  Transition_graph_loader* m_loader;
  
  inline EMD_input(Transition_graph_loader* loader)
    : m_loader(loader)
  {
  }

  inline Energy_landscape_comparison_traits::EMD_graph&
  get_source_graph(void)
  {
    std::cerr << "source graph vertices: " << boost::num_vertices(this->m_loader->get_data(0)) << std::endl;
    return this->m_loader->get_data(0);
  }
  inline Energy_landscape_comparison_traits::EMD_graph&
  get_target_graph(void)
  {
    std::cerr << "target graph vertices: " << boost::num_vertices(this->m_loader->get_data(1)) << std::endl;
    return this->m_loader->get_data(1);
  }
}; 

typedef SBL::Modules::T_Earth_mover_distance_module
<EMD_input, Energy_landscape_comparison_traits>        EMD_module;

#endif
