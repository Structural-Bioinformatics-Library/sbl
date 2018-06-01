//! \sbl_add_program_to_Applications{sbl-cluster-k-means-euclid.exe, Computes a clustering of an input set of points in Euclidean space using k-means algorithm, Cluster_engines}

#include "Cluster_engine_workflow.hpp"
#include <CGAL/Cartesian_d.h>
#include <SBL/GT/Cluster_engine_k_means.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <SBL/Models/Conformation_traits_point_d.hpp>

struct Traits
{  
  typedef CGAL::Cartesian_d<double>             K;
  typedef K::Point_d                            Point;

  typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<Point>     Distance;

  typedef SBL::GT::T_Cluster_engine_k_means<Point, K::Vector_d, Distance>  Cluster_engine;
};

typedef T_Cluster_engine_workflow<Traits>       Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-cluster-k-means-lrmsd", "This application implements k-means for Point_d data and the lRMSD distance.");
  workflow.start(argc, argv);  
  return 0;
}
  
