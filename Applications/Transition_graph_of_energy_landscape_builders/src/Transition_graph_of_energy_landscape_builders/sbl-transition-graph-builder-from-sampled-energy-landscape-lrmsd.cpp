//! \sbl_add_program_to_Applications{sbl-transition-graph-builder-from-sampled-energy-landscape-lrmsd.exe, Build a transition graph from conformational ensembles or from database of conformations, Transition_graph_of_energy_landscape_builders}

#include "Transition_graph_builder_from_sampled_energy_landscape_traits.hpp"
#include "Transition_graph_builder_from_sampled_energy_landscape_workflow.hpp"

#include <CGAL/Cartesian_d.h>
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

typedef CGAL::Cartesian_d<double>                                   K;
typedef SBL::Models::T_Sample_as_point_d<K::FT>                     Sample;
typedef SBL::Models::T_Elevated_sample<Sample>                      EL_sample;
typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<EL_sample>  Distance;
template <class Graph>
class T_Get_height
{
public:
  typedef typename K::FT                                          FT;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor  Vertex;
  typedef SBL::IO::T_Index_wrapper<Vertex>                        Point;
  Graph* graph;

  inline FT operator()(Point p)const
  {
    return (*this->graph)[p.index()].get_height();
  }
};

typedef T_Transition_graph_builder_from_sampled_energy_landscape_traits<K, Distance, T_Get_height> Traits;
typedef T_Transition_graph_builder_from_sampled_energy_landscape_workflow<Traits>                  Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-transition-graph-builder-from-sampled-energy-landscape-lrmsd", " This application is designed for lRMSD distance.");
  workflow.start(argc, argv);
  workflow.save_transition_graph();
  return 0;
}
