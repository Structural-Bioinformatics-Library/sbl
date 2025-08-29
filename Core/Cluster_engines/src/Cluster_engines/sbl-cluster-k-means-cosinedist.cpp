//! \sbl_add_program_to_Applications{sbl-cluster-k-means-cosinedist.exe, Computes a clustering of an input set of points on S_d, Cluster_engines}

#include "Cluster_engine_workflow.hpp"
#include <CGAL/Cartesian_d.h>
#include <SBL/GT/Cluster_engine_k_means.hpp>
#include <SBL/GT/Cluster_engine_k_means_center_of_mass.hpp>
#include <SBL/CSB/Conformation_traits_point_d.hpp>

/*
struct K_means_traits{
  typedef CGAL::Cartesian_d<double>             K;
  typedef K::Point_d                            Point_type;
  typedef K::Vector_d                           Vector_type;
  typedef K::Squared_distance_d                 Cost;
  typedef SBL::GT::T_Cluster_engine_k_means_com_euclidean<Point_type, Vector_type> Center_of_mass;
};
*/

// See "Spherical k_Means++ clustering"
class Cosine_distance_Sd{
  public:
  double operator()(const Eigen::VectorXd& u,  const Eigen::VectorXd v){
    double tmp = 1-u.dot(v);
    if (tmp<0 || tmp>2) std::cerr << "pb-cosine-dist " << tmp << " ";
    if (tmp<0)
      return 0;
    else if (tmp>2)
      return 2;
    else return tmp;
  }
};
class Com_initializer{
public:
  Eigen::VectorXd operator()(unsigned dim){return Eigen::VectorXd::Zero(dim);}
};

// The traits class used to run k-means on the sphere S^k
struct K_means_traits_Sd{
  typedef Eigen::VectorXd Point_type;
  typedef Eigen::VectorXd Vector_type;
  typedef Cosine_distance_Sd Cost;
  // Center of mass and its initializer, which depends on the dimension, see above
  typedef Com_initializer                                           Center_of_mass_initializer;
  // Functor to initialize the com
  typedef SBL::GT::T_Cluster_engine_k_means_com_Sd<Eigen::VectorXd, Center_of_mass_initializer> Center_of_mass;

};

struct Traits
{  
  //typedef CGAL::Cartesian_d<double>             K;
  //typedef K::Point_d                            Point;
  //typedef K::Squared_distance_d                 Cost;
  typedef Eigen::VectorXd Point;
  typedef Cosine_distance_Sd Cost;
  typedef SBL::GT::T_Cluster_engine_k_means<K_means_traits_Sd>  Cluster_engine;
};

typedef T_Cluster_engine_workflow<Traits>       Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-cluster-k-means-cosinedist", "This application implements k-means for unit vectors on S_d, under the cosine distance");
  workflow.start(argc, argv);  
  return 0;
}
  
