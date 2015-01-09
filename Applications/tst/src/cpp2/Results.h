#ifndef _RESULTS_H_
#define _RESULTS_H_

#include <string>
#include <vector>
#include "Instantiations.h"
#include <boost/concept_check.hpp>
#include <CGAL/Plane_3.h>


class Data_summary{
public:
  typedef typename Kernel_d::Point_d Point_d;

  //Point_d first_point;
  //std::string first_point;
  int dim;
  Point_cloud::size_type n;
  std::string spec;
  //dummy
  //std::string covariance;
  Point_d mean;
};

class MutInfo_result{
public:
  std::string file0, file1;
  
  int coord_from;
  int coord_to;
  
  Point_cloud::size_type  size_0, size_1;
  unsigned int rand_seed; // used for the proximity tree
  unsigned int rand_seed2; // used for permutations

  bool proportional_weights;
  double theta0;
  bool use_random_device;
  
  double nonseq_knn_perm_pvalue;
  double nonseq_knn_mutinfo;
  
  
  std::string knn_k_of_n;
  std::string knn_parameters;
  std::string cpu_time;

  int nperm;
  
  MutInfo_result():theta0(-1){};
    
};



class RP_KS{
public:
  unsigned accepted_hypothesis;
  double alpha;
  std::vector<double> pvalues_list;

};


class MDL_result{
public:
  std::string file0, file1;
  Point_cloud::size_type  size_0, size_1;
  unsigned int rand_seed;
  unsigned int rand_seed2;
  double theta0;
  bool use_random_device;
  double p_value;
  std::string cpu_time;
  std::string parameters;
  
};


//old
class RP_KS_result{
public:
  std::string file0, file1;
  int split_size_threshold;
  Point_cloud::size_type  size_0, size_1;
  unsigned int rand_seed;
  unsigned int rand_seed2;
  double constant_c;
  char proj_dir;
  bool proportional_weights;
  double p_value;
  std::vector<double> pvalues_list;
  unsigned accepted_hypothesis;
  std::string cpu_time;
  std::string rpt_cpu_time;
  unsigned iterations;
};




namespace boost {
namespace serialization {

  
template<class Archive>
void serialize(Archive & ar, RP_KS & r, const unsigned int version)
{
    ar & boost::serialization::make_nvp("accepted_hypothesis",r.accepted_hypothesis);
    ar & boost::serialization::make_nvp("alpha",r.alpha);
    ar & boost::serialization::make_nvp("pvalues_list",r.pvalues_list);
}

template<class Archive>
void serialize(Archive & ar, MutInfo_result & r, const unsigned int version)
{
    ar & boost::serialization::make_nvp("file0", r.file0);
    ar & boost::serialization::make_nvp("file1", r.file1);
    ar & boost::serialization::make_nvp("size_0", r.size_0);
    ar & boost::serialization::make_nvp("size_1", r.size_1);
    
    if(r.coord_from<=r.coord_to){
      ar & boost::serialization::make_nvp("coord_from", r.coord_from);
      ar & boost::serialization::make_nvp("coord_to", r.coord_to);
    }
    
    ar & boost::serialization::make_nvp("rand_seed", r.rand_seed);

    //ar & boost::serialization::make_nvp("proportional_weights", r.proportional_weights);
    ar & boost::serialization::make_nvp("knn_k_of_n", r.knn_k_of_n);
    ar & boost::serialization::make_nvp("knn_parameters", r.knn_parameters);
  
    ar & boost::serialization::make_nvp("theta0", r.theta0);
    ar & boost::serialization::make_nvp("use_random_device", r.use_random_device);
  
    ar & boost::serialization::make_nvp("nonseq_knn_perm_pvalue", r.nonseq_knn_perm_pvalue);  
    ar & boost::serialization::make_nvp("nonseq_knn_mutinfo", r.nonseq_knn_mutinfo);  

    
    ar & boost::serialization::make_nvp("nperm", r.nperm);
    ar & boost::serialization::make_nvp("rand_seed2_perm", r.rand_seed2);

    ar & boost::serialization::make_nvp("cpu_time", r.cpu_time);

}



template<class Archive>
void serialize(Archive & ar, MDL_result & r, const unsigned int version)
{
    ar & boost::serialization::make_nvp("file0", r.file0);
    ar & boost::serialization::make_nvp("file1", r.file1);
    ar & boost::serialization::make_nvp("size_0", r.size_0);
    ar & boost::serialization::make_nvp("size_1", r.size_1);
    ar & boost::serialization::make_nvp("rand_seed", r.rand_seed);
    
    ar & boost::serialization::make_nvp("theta0", r.theta0);
    
    ar & boost::serialization::make_nvp("use_random_device", r.use_random_device);

    ar & boost::serialization::make_nvp("rand_seed2_perm", r.rand_seed2);

    //ar & boost::serialization::make_nvp("p_value", r.p_value);

    ar & boost::serialization::make_nvp("cpu_time", r.cpu_time);

    ar & boost::serialization::make_nvp("parameters", r.parameters);

}



template<class Archive>
void serialize(Archive & ar, RP_KS_result & r, const unsigned int version)
{
    ar & boost::serialization::make_nvp("file0", r.file0);
    ar & boost::serialization::make_nvp("file1", r.file1);
    ar & boost::serialization::make_nvp("split_size_threshold", r.split_size_threshold);
    ar & boost::serialization::make_nvp("size_0", r.size_0);
    ar & boost::serialization::make_nvp("size_1", r.size_1);
    ar & boost::serialization::make_nvp("rand_seed", r.rand_seed);
    ar & boost::serialization::make_nvp("constant_c", r.constant_c);
    std::string s=std::string(1,r.proj_dir);
    ar & boost::serialization::make_nvp("proj_dir", s);
    ar & boost::serialization::make_nvp("proportional_weights", r.proportional_weights);
    ar & boost::serialization::make_nvp("iterations", r.iterations);
    ar & boost::serialization::make_nvp("p_value", r.p_value);
    ar & boost::serialization::make_nvp("pvalue_list", r.pvalues_list);
    ar & boost::serialization::make_nvp("accepted_hypothesis",r.accepted_hypothesis);
    ar & boost::serialization::make_nvp("cpu_time", r.cpu_time);
    ar & boost::serialization::make_nvp("rpt_cpu_time", r.rpt_cpu_time);
}


template<class Archive>
void serialize(Archive & ar, Data_summary & d, const unsigned int version)
{
  //  ar & boost::serialization::make_nvp("first_point",d.first_point);
  ar & boost::serialization::make_nvp("d",d.dim);
  ar & boost::serialization::make_nvp("n",d.n);
  ar & boost::serialization::make_nvp("spec",d.spec);
  //  ar & boost::serialization::make_nvp("cov",d.covariance);
  ar & boost::serialization::make_nvp("mean",d.mean);
}

}}



#endif
