#ifndef _APPLI_MANAGER_BLIND_H_
#define _APPLI_MANAGER_BLIND_H_

#include <boost/program_options.hpp>
#include <cstdlib>
#include <stdio.h>
#include <iostream>

#include <list>
#include <vector>
#include <string>

#include <boost/timer/timer.hpp>
using boost::timer::cpu_timer;
using boost::timer::cpu_times;
using boost::timer::nanosecond_type;

#include <limits>

#include "Instantiations.h"
#include "Results.h" 


class Application_manager_blind{

protected:
  std::string if_name0;// input(training) file name for population 0
  std::string if_name1;// input(training) file name for population 1
  std::string if_namez;// unlabeled input(training) file name for rptree building
  std::string if_nameD;// unlabeled input(training) file name for drift detection
  std::string if_name_mixed;// input(training) file name for mixed populations population 
  Point_cloud::size_type max_z_samples;

  bool knn_app;
  
  std::string cy_name;// classify file name
  //std::string cy_name1;// classify file name for pop 1
  std::string twosample;// twosample test output file name

  std::string xml_path;

  bool removeGlobal; //remove unconditional model
  bool knownroot; // use P0Dist estimation for global proportion
  bool Rdescriptor_files;
  bool xml_output;
  bool vmd_output;
  bool kd_tree;
  bool color_optimized;//to take into account colors for splitting
  bool nearest_neighbors;//true for strategy based on nearest neighbors
  bool shuffle;//shuffle samples before beginning
  char proj_dir;//r for random, e for exact pca, a for approx pca
  bool proportional_weights;//assign weights to each sample depending on the population size

  int nperm;//number of permutations to be done for a permutation test, 0 for no permutation test

  int iter_max;//number of iterations for CTW^2
  int precision_bits;

  bool do_prune;//do two-pass pruning algorithm
  bool do_switch;//compute CTS
  bool sequential;//compute CTS2 or CTW2 sequentially

  bool do_rp_ks;//compute RP_KS
  double rp_ks_alpha;//alpha for p-value combination using benjamini-yekutyeli method for rp_ks
  double alpha;//alpha for p-value threshold when doing optional stop

  double allowed_error_diam;
  double constant_c;
  double delta;
//  double precision;
//  unsigned long long int wedges;
  unsigned int rand_seed;// for RP tree construction
  unsigned int rand_seed2;// for monte carlo

  //coordinate filter: only consider coordinates from coord_from to coord_to (coord_to<coord_from means no filter)
  int coord_from;
  int coord_to;
  int coord_width;
  
  unsigned int maxK; // for k-nearest neighbor search
  int split_size_threshold;
//  Bicolor_point_cloud pc;
  
  //theta0 for sampling from the two pops
  double theta0;
  
  //indicates whether random device should be used
  bool randomize;
  
  //max number of samples (for subsampling)
  Point_cloud::size_type maxnsamples;
  
  //unlabeled population
  Point_cloud pcz;
  //unlabeled population for drift detection
  Point_cloud pcD;

  
  Point_cloud pc;
  Point_cloud pclassify;
  //timer for MDL algorithm (twopass or CTW)
  cpu_timer timerMDL;
  cpu_timer timerKS;
  cpu_timer timerMutInfoPerm;
  cpu_timer timerKNNSWS;
  
  RP_MDL_result res;
  RP_MDL_GTest_result resGtest;
  RP_MDL_perm_result resPerm;

  MutInfo_result mutinfo_res;
  
  bool compute_expectedGain;
  bool makeGraph;
  bool makeProbGraph;
  double power;
 
  bool unifWeighting;
  
  double startAt;
  
  std::string input_tree_fname;// input(training) file name describing a preprocessed tree and samples

  bool twopass;
  
  bool hard_clustering_natural;
  
  int window_size;
  int buffer_size;
  
  int bucket_maximal_size;
  
public:

  Application_manager_blind() {}

  ~Application_manager_blind() {}

 //read command line
  void parse_command_line(int argc, char*argv[]);
  
  //run the application
  void run_application();

  //this is for using the same code for KD and RP tree and whatever other type of tree
//   template <class TreeTraits>
//   void compression_application(string typestr);

  //this is for using the same code for KD and RP tree and whatever other type of tree
  //template <class SplitType, class Pruning_criterion>
  //  void mutinfo_application(std::string typestr);
  
  //template <class SplitType>
  //  void mutinfo_applicationNN(std::string typestr);
  
  //void nonSeqMutInfo_application();
  
  void CTW_regressor_application();

  
  void pruning_application();

  void twopass_application();

  void twopass_application_perm();
  
  //void switching_application();
  //void switching_application2(std::string typestr);

  //unsigned RP_KS_iter(double alpha, unsigned iter_max,std::vector<double> & pvalues, double & combined_pvalue);
  //void RP_KS_application(std::string typestr);

  void drift_detection_application();
  
  void knn_application();
  
/*  template <class TreeTraits>
  void mutinfo_application2(string typestr);*/

  void generate_output(std::string fname_base,bool rp=true);//, std::string typestr);
  void generate_outputGTest(std::string fname_base);
  void generate_mutinfo_output(std::string fname_base);//, std::string typestr);
  void generate_output_expec_gain(std::string fname_base, bool rp, std::string header, bool nonseq, std::string graphFname, bool justVerticesFile);

  
  void generate_outputPermTest(std::string fname_base);

};

#endif
