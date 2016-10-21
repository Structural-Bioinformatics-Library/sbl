//! \sbl_add_program_to_Applications{sbl-tg-builder-lrmsd.exe, Build a transition graph from conformational ensembles or from database of conformations, Transition_graph_of_energy_landscape_builders}

#include <boost/serialization/utility.hpp>

#include "Transition_graph_builder_from_sampled_energy_landscape_traits.hpp"
#include "Transition_graph_builder_from_sampled_energy_landscape_workflow.hpp"

#include <SBL/Models/Conformation_with_height_traits.hpp>

#include <SBL/CSB/Least_RMSD_cartesian.hpp>

typedef SBL::Models::T_Conformation_with_height_traits<> Conformation_traits;
typedef Conformation_traits::Conformation                EL_sample;
typedef Conformation_traits::Geometric_kernel            K;
typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<EL_sample>  Distance;
template <class Graph>
class T_Get_height
{
public:
  typedef typename K::FT                                          FT;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor  Vertex;
  // typedef SBL::IO::T_Index_wrapper<Vertex>                        Point;
  typedef Vertex                        Point;
  Graph* graph;

  inline FT operator()(Point p)const
  {
    // return (*this->graph)[p.index()].get_height();
    return (*this->graph)[p].get_height();
  }
};

typedef T_Transition_graph_builder_from_sampled_energy_landscape_traits<K, Distance, T_Get_height> Traits;
typedef T_Transition_graph_builder_from_sampled_energy_landscape_workflow<Traits>                  Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-tg-builder-lrmsd", " This program is designed for lRMSD distance.");
  workflow.start(argc, argv);
  workflow.save_transition_graph();
  return 0;
}
