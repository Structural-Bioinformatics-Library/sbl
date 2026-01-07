//! \sbl_add_program_to_Applications{sbl-cluster-k-means-euclid.exe, Computes a clustering of an input set of points in Euclidean space using k-means algorithm, Cluster_engines}

#include "Cluster_engine_workflow.hpp"
#include <CGAL/Cartesian_d.h>
#include <SBL/GT/Cluster_engine_k_means.hpp>
#include <SBL/GT/Cluster_engine_k_means_center_of_mass.hpp>
#include <SBL/CSB/Conformation_traits_point_d.hpp>
#include <eigen3/Eigen/Dense>



struct Torus_distance{
  double operator()(Eigen::VectorXd d1, Eigen::VectorXd d2){
    if (d1.size() != d2.size()){
      throw std::runtime_error("Datapoints do not have the same number of dimensions");
    }

    double cosine_dis = 0;
    for (unsigned i = 0; i < d1.size(); i++){
      cosine_dis += pow(((3.0 / 2.0) - cos(d1[i] - d2[i])), 2.0);
    }

    return sqrt(cosine_dis);
  }
}; 

struct K_means_traits{
  typedef Eigen::VectorXd                           Point_type;
  typedef Eigen::VectorXd                           Vector_type;
  typedef Torus_distance                          Cost;
  
  typedef SBL::GT::T_Cluster_engine_k_means_com_Td<Point_type> Center_of_mass;
};


struct Traits
{  
  typedef Eigen::VectorXd                           Point;
  typedef Torus_distance                          Cost;
  
  typedef SBL::GT::T_Cluster_engine_k_means<K_means_traits>  Cluster_engine;
};

typedef T_Cluster_engine_workflow<Traits>       Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-cluster-k-means-torus", "This application implements k-means for VectorXd data and the Torus distance.");
  workflow.start(argc, argv);  
  return 0;
}
  
