//! \sbl_add_program_to_Applications{sbl-cluster-k-means-euclid.exe, Computes a clustering of an input set of points in Euclidean space using k-means algorithm, Cluster_engines}

#include "Cluster_engine_workflow.hpp"
#include <CGAL/Cartesian_d.h>
#include <SBL/GT/Cluster_engine_k_means.hpp>
#include <SBL/GT/Cluster_engine_k_means_center_of_mass.hpp>
#include <SBL/CSB/Conformation_traits_point_d.hpp>
#include <SBL/GT/Gaussian_mixture_model.hpp>
#include <eigen3/Eigen/Dense>

struct K_means_traits{
  typedef Eigen::VectorXd                           Point_type;
  typedef Eigen::VectorXd                           Vector_type;
  typedef SBL::GT::Euclidian_distance                 Distance;
  
  typedef SBL::GT::T_Cluster_engine_k_means_com_euclidean<Point_type, Vector_type> Center_of_mass;
};


struct Traits
{  
  typedef Eigen::VectorXd                           Point;
  typedef SBL::GT::Euclidian_distance                 Distance;
  
  typedef SBL::GT::T_Cluster_engine_k_means<K_means_traits>  Cluster_engine;
};

typedef T_Cluster_engine_workflow<Traits>       Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-cluster-k-means-euclid", "This application implements k-means for Point_d data and the Euclidean distance.");
  workflow.start(argc, argv);  
  return 0;
}
  
