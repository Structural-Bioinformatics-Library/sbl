#include "Transition_graph_builder_from_sampled_energy_landscape_traits.hpp"
#include "Transition_graph_builder_from_sampled_energy_landscape_workflow.hpp"

#include <CGAL/Cartesian_d.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

typedef CGAL::Cartesian_d<double>                                   K;
typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<K::Point_d> Distance;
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
    return SBL::Models::get_sample((*this->graph)[p.index()]).get_height();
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
