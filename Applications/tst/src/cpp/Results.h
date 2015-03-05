#ifndef _RESULTS_H_
#define _RESULTS_H_

#include <string>
#include <vector>
#include "Instantiations.h"
#include <boost/concept_check.hpp>
#include <CGAL/Plane_3.h>
#include <boost/serialization/utility.hpp>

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

class RP_MDL_perm_result{
public:
  std::string file0, file1;
  int split_size_threshold;
//  double delta;
//  double constant_c;
  Point_cloud::size_type  size_0, size_1;
  unsigned int rand_seed;
  unsigned int rand_seed2;
  int nperm;
  std::string cpu_time;
  int max_iter;
  double perm_pvalue;

  
};


class RP_MDL_GTest_result{
public:
  std::string file0, file1;
  int split_size_threshold;
//  double delta;
//  double constant_c;
  Point_cloud::size_type  size_0, size_1;
  unsigned int rand_seed;
  std::string cpu_time;
  int max_iter;
  std::vector<double> pvalues_list;
  std::vector<std::pair<double,unsigned > > alpha_hyp;
  unsigned accepted_hypothesis0_05;
  bool exact_pvalue;
  
};


class RP_MDL_result{
public:
  std::string file0, file1;
  int split_size_threshold;
  Point_cloud::size_type  size_0, size_1;
  unsigned int rand_seed;
  unsigned int rand_seed2;
  double constant_c;
  char proj_dir;
  bool proportional_weights;
  double unconditional_cost;
  double theta0;
  bool use_random_device;

  //double best_conditional_cost;
  double cts2_pvalue_bound;
  double ctw2_pvalue_bound;
  
  double cts2_os_pvalue_bound;
  double ctw2_os_pvalue_bound;
  unsigned int ctw2_stopping_time;
  unsigned int cts2_stopping_time;
  double ctw2_seqgain;
  double cts2_seqgain;
  double alpha;
  
  double knn_switch_pvalue_bound;
  double knn_bma_pvalue_bound;
  double knn_pvalue_bound;
  double knn_perm_pvalue;
  double cts2_conditional_cost;
  double ctw2_conditional_cost;
  double knn_switch_conditional_cost;
  double knn_bma_conditional_cost;
  double knn_conditional_cost;
    
  Point_cloud::size_type startIndx;
  
  std::string knn_k_of_n;
  std::string knn_parameters;
  //double p_value_bound;
  std::string cpu_time;
  //std::string rpt_cpu_time;
  int nperm;
  double ctw2_perm_pvalue;
  double ctw; // true for CTW, false for twopass pruning
  int max_iter;//for CTW
  //int precision;//in bits, for CTW
  double delta;
  bool removeGlobal;
  bool knownroot;
  
  RP_KS rp_ks;

  RP_MDL_result():theta0(-1),cts2_pvalue_bound(999),ctw2_pvalue_bound(999),knn_switch_pvalue_bound(999),knn_bma_pvalue_bound(999),knn_pvalue_bound(999),
  cts2_conditional_cost(-1),ctw2_conditional_cost(-1),knn_switch_conditional_cost(-1),knn_bma_conditional_cost(-1),knn_conditional_cost(-1){}
  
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
void serialize(Archive & ar, RP_MDL_perm_result & r, const unsigned int version)
{
    ar & boost::serialization::make_nvp("file0", r.file0);
    ar & boost::serialization::make_nvp("file1", r.file1);
    ar & boost::serialization::make_nvp("split_size_threshold", r.split_size_threshold);
    ar & boost::serialization::make_nvp("size_0", r.size_0);
    ar & boost::serialization::make_nvp("size_1", r.size_1);
    ar & boost::serialization::make_nvp("rand_seed", r.rand_seed);
    ar & boost::serialization::make_nvp("cpu_time", r.cpu_time);
    ar & boost::serialization::make_nvp("iterations", r.max_iter);
    ar & boost::serialization::make_nvp("nperm", r.nperm);
    ar & boost::serialization::make_nvp("rand_seed2_perm", r.rand_seed2);
    ar & boost::serialization::make_nvp("perm_pvalue", r.perm_pvalue);  

  
};


template<class Archive>
void serialize(Archive & ar, RP_MDL_GTest_result & r, const unsigned int version)
{
    ar & boost::serialization::make_nvp("file0", r.file0);
    ar & boost::serialization::make_nvp("file1", r.file1);
    ar & boost::serialization::make_nvp("split_size_threshold", r.split_size_threshold);
    ar & boost::serialization::make_nvp("size_0", r.size_0);
    ar & boost::serialization::make_nvp("size_1", r.size_1);
    ar & boost::serialization::make_nvp("rand_seed", r.rand_seed);
    ar & boost::serialization::make_nvp("cpu_time", r.cpu_time);
    ar & boost::serialization::make_nvp("iterations", r.max_iter);
    //ar & boost::serialization::make_nvp("pvalues_list", r.pvalues_list);
    ar & boost::serialization::make_nvp("alpha_hyp", r.alpha_hyp);
    ar & boost::serialization::make_nvp("accepted_hypothesis0_05", r.accepted_hypothesis0_05);
    ar & boost::serialization::make_nvp("exact_pvalue", r.exact_pvalue);

  
};

template<class Archive>
void serialize(Archive & ar, RP_MDL_result & r, const unsigned int version)
{
    ar & boost::serialization::make_nvp("file0", r.file0);
    ar & boost::serialization::make_nvp("file1", r.file1);
    ar & boost::serialization::make_nvp("split_size_threshold", r.split_size_threshold);
    ar & boost::serialization::make_nvp("size_0", r.size_0);
    ar & boost::serialization::make_nvp("size_1", r.size_1);
    ar & boost::serialization::make_nvp("rand_seed", r.rand_seed);
    ar & boost::serialization::make_nvp("constant_c", r.constant_c);
    ar & boost::serialization::make_nvp("delta", r.delta);
    std::string s=std::string(1,r.proj_dir);
    ar & boost::serialization::make_nvp("proj_dir", s);
    ar & boost::serialization::make_nvp("proportional_weights", r.proportional_weights);
    //ar & boost::serialization::make_nvp("best_conditional_cost", r.best_conditional_cost);
    ar & boost::serialization::make_nvp("knn_k_of_n", r.knn_k_of_n);
    ar & boost::serialization::make_nvp("knn_parameters", r.knn_parameters);
  
    ar & boost::serialization::make_nvp("ctw2_conditional_cost", r.ctw2_conditional_cost);
    ar & boost::serialization::make_nvp("cts2_conditional_cost", r.cts2_conditional_cost);
    ar & boost::serialization::make_nvp("knn_switch_conditional_cost", r.knn_switch_conditional_cost);
    ar & boost::serialization::make_nvp("knn_bma_conditional_cost", r.knn_bma_conditional_cost);
    ar & boost::serialization::make_nvp("knn_conditional_cost", r.knn_conditional_cost);

    ar & boost::serialization::make_nvp("startIndx", r.startIndx);
    
    ar & boost::serialization::make_nvp("unconditional_cost", r.unconditional_cost);
    ar & boost::serialization::make_nvp("theta0", r.theta0);
    ar & boost::serialization::make_nvp("use_random_device", r.use_random_device);

    //ar & boost::serialization::make_nvp("p_value_bound", r.p_value_bound);
    ar & boost::serialization::make_nvp("cts2_pvalue_bound", r.cts2_pvalue_bound);
    ar & boost::serialization::make_nvp("ctw2_pvalue_bound", r.ctw2_pvalue_bound);

    ar & boost::serialization::make_nvp("cts2_os_pvalue_bound", r.cts2_os_pvalue_bound);
    ar & boost::serialization::make_nvp("ctw2_os_pvalue_bound", r.ctw2_os_pvalue_bound);
    ar & boost::serialization::make_nvp("cts2_stopping_time", r.cts2_stopping_time);
    ar & boost::serialization::make_nvp("ctw2_stopping_time", r.ctw2_stopping_time);
    ar & boost::serialization::make_nvp("cts2_seqgain", r.cts2_seqgain);
    ar & boost::serialization::make_nvp("ctw2_seqgain", r.ctw2_seqgain);
    ar & boost::serialization::make_nvp("alpha", r.alpha);
    
    
    
    ar & boost::serialization::make_nvp("knn_switch_pvalue_bound", r.knn_switch_pvalue_bound);
    ar & boost::serialization::make_nvp("knn_bma_pvalue_bound", r.knn_bma_pvalue_bound);
    ar & boost::serialization::make_nvp("knn_pvalue_bound", r.knn_pvalue_bound);
    ar & boost::serialization::make_nvp("knn_perm_pvalue", r.knn_perm_pvalue);

    
    ar & boost::serialization::make_nvp("nperm", r.nperm);
    ar & boost::serialization::make_nvp("rand_seed2_perm", r.rand_seed2);

    ar & boost::serialization::make_nvp("ctw2_perm_pvalue", r.ctw2_perm_pvalue);

    //ar & boost::serialization::make_nvp("weighting", r.ctw);
    ar & boost::serialization::make_nvp("iterations", r.max_iter);
    // ar & boost::serialization::make_nvp("precision", r.precision);
    ar & boost::serialization::make_nvp("dont_learn_global", r.knownroot);
    ar & boost::serialization::make_nvp("remove_global", r.removeGlobal);

    
    ar & boost::serialization::make_nvp("rp_ks", r.rp_ks);

    ar & boost::serialization::make_nvp("cpu_time", r.cpu_time);
    //ar & boost::serialization::make_nvp("rpt_cpu_time", r.rpt_cpu_time);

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
