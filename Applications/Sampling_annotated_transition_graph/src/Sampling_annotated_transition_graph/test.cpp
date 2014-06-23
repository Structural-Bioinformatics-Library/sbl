#include <SBL/CSB/Transition_graph_traits_with_edge_transitions.hpp>
#include <SBL/CSB/Transition_graph_traits_with_vertex_transitions.hpp>
#include <CGAL/Cartesian_d.h>
#include <iostream>
#include <SBL/Models/Sample_manipulators.hpp>
// #include <SBL/Models/BLN_quencher_with_unconstrained_optimization.hpp>

//Types
typedef int Sample;
typedef int  Weight;

typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions<Sample, Weight> TGT;
//typedef SBL::CSB::T_Transition_graph_traits_with_vertex_transitions<Sample, Weight> TGT;
typedef TGT::Graph                                                                Transition_graph;

typedef CGAL::Cartesian_d<double>::Point_d Sample_rep;



int main(int argv, char** argc)
{

  Transition_graph G;
  int i = 0; TGT::Minimum u = TGT::add_minimum(i, G);
  i = 1; TGT::Minimum v = TGT::add_minimum(i, G);
  i = 2; TGT::Minimum w = TGT::add_minimum(i, G);
  i = 3; TGT::Transition_state t = TGT::add_transition_state(i, u, v, G).first;
  i = 4; TGT::Transition_state s = TGT::add_transition_state(i, v, w, G).first;

  std::cout << TGT::num_minima(G) << " " << TGT::num_transition_states(G) << std::endl;

  TGT::remove_minimum(v, G);

  std::cout << TGT::num_minima(G) << " " << TGT::num_transition_states(G) << std::endl;


  // std::ifstream in("point.txt");
  // Sample_rep p;
  // SBL::Models::default_sample(p);
  // in >> p;
  // in.close();

  // Sample_rep* q;
  // SBL::Models::default_sample(q);
  // std::vector<double> coords(207, 0.);
  // SBL::Models::make_sample(coords.size(), coords.begin(), coords.end(), q);
 
  // std::cout << SBL::Models::get_sample(p) << std::endl;
  // std::cout << SBL::Models::get_sample(q) << std::endl;


  // SBL::Models::BLN_quencher_with_unconstrained_optimization quencher;
  // std::pair<bool, Sample_rep> res = quencher(p);
  // if(res.first)
  //   std::cout << SBL::Models::get_sample(res.second) << std::endl;
  // else
  //   std::cout << "Quench failed" << std::endl;
  
  // SBL::Models::delete_sample(p);
  // SBL::Models::delete_sample(q);
  // SBL::Models::delete_sample(res.second);
  
  return 0;
}
