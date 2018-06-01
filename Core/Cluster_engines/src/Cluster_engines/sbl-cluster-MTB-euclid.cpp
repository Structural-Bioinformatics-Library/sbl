//! \sbl_add_program_to_Applications{sbl-cluster-MTB-euclid.exe, Computes a clustering of an input set of points in Euclidean space using Morse theory based algorithm, Cluster_engines}

#include "Cluster_engine_workflow.hpp"
#include "Morse_functions.hpp"
#include <SBL/GT/ANN_metric_space_proximity_tree.hpp>
#include <SBL/GT/ANN_meta.hpp>
#include <CGAL/Cartesian_d.h>
#include <SBL/GT/Cluster_engine_Morse_theory_based.hpp>
#include <SBL/Models/Conformation_traits_point_d.hpp>

struct Traits
{  
  typedef CGAL::Cartesian_d<double>  K;
  typedef K::Point_d                 Point;
  typedef K::Squared_distance_d      Distance;
  template <class DistanceFunction>
  struct T_NN_query : public SBL::GT::T_ANN_meta<SBL::GT::T_ANN_metric_space_proximity_tree<DistanceFunction> >
  {
    typedef SBL::GT::T_ANN_meta<SBL::GT::T_ANN_metric_space_proximity_tree<DistanceFunction> > Base;
    T_NN_query(DistanceFunction& dist) : Base(dist) {}
  };
  
  typedef SBL::GT::T_Cluster_engine_Morse_theory_based
  <K::Point_d,
   Distance,
   T_NN_query,
   T_Morse_function_for_NNG_density_from_neighbors>
   //T_Morse_function_for_NNG_density_from_distance_to_neighbors>
   //T_Morse_function_for_NNG_density_from_gaussian>
   //T_Morse_function_for_NNG_density_from_inverse_distance_to_neighbors>
  Cluster_engine;
};

typedef T_Cluster_engine_workflow<Traits>       Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-cluster-MTB-euclid", "This application implements the Morse theory based clustering algorithm for Point_d data and the Euclidean distance.");
  workflow.start(argc, argv);  
  return 0;
}
  
