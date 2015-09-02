
#include <iostream>
#include <fstream>

#include <sys/types.h>
#include <dirent.h>
#include <errno.h>
#include <vector>
#include <string>
#include <iterator>

#include <boost/format.hpp>
#include <boost/regex.hpp>

#include "Application_manager_blind.h"


#include "Results.h"


#include <cassert>
#include <boost/graph/graph_concepts.hpp>
#include <boost/filesystem.hpp>

#include "LogWeightProb.h"

namespace boost_po = boost::program_options;

using namespace std;

#include <boost/archive/text_iarchive.hpp>
#include <boost/archive/text_oarchive.hpp>
#include <boost/serialization/export.hpp>

//BOOST_SERIALIZATION_ASSUME_ABSTRACT(BasePFS)
BOOST_CLASS_EXPORT(ConstantPFS)
BOOST_CLASS_EXPORT(SVMPFS)
BOOST_CLASS_EXPORT(KNNPFS)
BOOST_CLASS_EXPORT(BMAPFS)
BOOST_CLASS_EXPORT(SWITCHPFS)
BOOST_CLASS_EXPORT(SSWITCH)
//BOOST_CLASS_TRACKING(BasePFS, boost::serialization::track_always)

//================================================================================
// command line
//================================================================================
void Application_manager_blind::parse_command_line(int argc, char *argv[])
{
  try{
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("help,h", "Produce this help message")
      //("dirname,d", boost_po::value<std::string>(), "Directory name; must contain *.pdb files.");
      ("Rdescriptor,R", "Input files correspond to R descriptors for shared memory. Default is false")

      ("filename0,f", boost_po::value<std::string>(), "Training file for population 0")
      ("filename1,g", boost_po::value<std::string>(), "Training file for population 1")
      ("filenamez,z", boost_po::value<std::string>(), "Unlabeled training file. Just for RPTree building. mixture should use theta0). This option only works with sequential processing (option: -Q)")

      ("max_z_samples", boost_po::value<Point_cloud::size_type>(), "Max number of unlabeled samples to be used. default is max")

      
      ("dont_randomize","Dont Use the random device. use ML or specified theta0 for theta0")
      ("theta0,t", boost_po::value<double>(), "parameter for the random device sampling with distributiob Bernoulli(theta0), ignored if a mixed population file is provided or if not using the random device. ")
      ("maxnsamples,n", boost_po::value<Point_cloud::size_type>(), "Max number of samples to be used for all the point cloud. default is max")


      ("filename_mixed,F", boost_po::value<std::string>(), "Training file with mixed populations. --classify is mandatory in this case. First line contains dim, number of points, number of populations. Next lines contains coordinates of each point plus one integer in [0..number_of_pops-1] indicating the population which the sample belongs to.")

      ("xml_path,X",boost_po::value<std::string>(),"Path were result xml files should be produced")

      ("classify,y", boost_po::value<std::string>(), "File containing the points to be classified.")
      //("classify1,z", boost_po::value<std::string>(), "File containing the points of pop1 to be classified.")
      //("learn_global,L","Learn proportion with KT (otherwise use P0Dist instead(ML from the input files or given by theta0)) and use it in the mixtures as it is normally done in CTW and CTS. Default: don't learn it")
      //("remove_global,U","The unconditional model is removed from the CTW and CTS mixtures (in CTS, only the no switch unconditional model). Default: not removed")


      //("delta,d", boost_po::value<double>(), "Failure probability for Kpotufe's RPTree construction. 0 means Covar RPTree is used. default is 0")
      //("allowed_error_diam,e", boost_po::value<double>(), "Allowed error for approximate diameter calculation (used in Kpotufe's construction and in Covar Tree with spherical cuts). Use 0 for exact diameter calculation. In both cases, JD Boissonat's algorithm is used. default is 0")

      //("constant_c,c", boost_po::value<double>(), "Covar tree: Constant c for deciding the type of cut at each stage. Use 0 for only random splits. default is 0")
      //("split_size_threshold,s", boost_po::value<unsigned int>(), "Covar tree: Minimum number of points needed in a node in order to continue splitting. default is 2 (maximum splitting)")
      //("proj_dir,p",boost_po::value<char>(),"Covar tree: r for random, e for exact pca, a for approx pca (it is recommended to shuffle to population for this)")
      //("vmd,v","Produce vmd description of the rptree")
      //("xml,x","Produce xml description of the rptree")

      //("kdtree,k","Use standard kd-tree (projection on axis with largest variance) instead of rptree")
      //("twopass,T","Do two-pass pruning algorithm. Default is CTW^2")

      //("switch,W","Compute codelength and p-value given by CTS. Consider whether population should be shuffled or not. default=false")

      //("sequential,Q","Sequential CTW2 or CTS2 depending on -W . default=false")


      //("ks_test,k","Compute Kolmogorov-Smirnov Test using the order given by the RPTrees. p-values are combined using Benjamini-Yekutyeli's method. default=false")
      ("alpha,a", boost_po::value<double>(),"alpha level considered for  stopping. default=0.05")

      //("color_opt,C","Look for best cuts based on colors")
//      ("precision,p",boost_po::value<double>(), "Precision considered for tree pruning based on MDL")

//      ("precision_digits,P",boost_po::value<unsigned int>(), "Number of bits of precision for probability computations (MPFR library). Default is 64")

//      ("wedges,w",boost_po::value<unsigned long long int>(), "Number of wedges used for integer spherical coordinates compression")
      ("rand_seed,r",boost_po::value<unsigned int>(), "Seed for the RP tree random number generator ")
      //("nn,n","Predictive strategy based on k-Nearest Neighbors. Default is semi-predictive strategy based on RP Tree cells")
      //("max_k,K",boost_po::value<unsigned int>(),"max k for k-Nearest Neighbors. Default is 30.")
      ("shuffle,S","Shuffle data before beginning. Default is no shuffling. (randomness depends on rand_seed2)")
      //("prop_weight,w","assigns to each sample of population p a weight total_num_of_samples/samples_in_p (e.g., for weighted median")
      ("nperm,m",boost_po::value<unsigned int>(),"Number of permutations to be done for a permutation test (with CTW^2). Default is 0=no permutation test.")

      ("iter,i",boost_po::value<unsigned int>(),"Number of trees for ANN proximity trees. Default is 20.")

      

      
      ("rand_seed2,q",boost_po::value<unsigned int>(), "Seed for the monte carlo random number generator (permutations) ")
      //("twosample,t", boost_po::value<std::string>(), "Output file containing data for two sample test (GoF test based on training data)")
 
      ("expecgain,E","Compute a posteriori expected gain at each given point.(for MDL versions only)")
 
      ("coord_from",boost_po::value<int>(), "Coordinate filter in [0..dims_in_file-1]: from. Default: 0 .")
//      ("coord_to",boost_po::value<int>(), "Coordinate filter  in [0..dims_in_file-1]: to. Default: -1 for no filter.")
      ("coord_width",boost_po::value<int>(), "Coordinate filter  in [0..dims_in_file]: to. Default: 0 = no filter.")

//      ("startAt,A", boost_po::value<double>(), "Learn until index<n*A and use P0, then start using learned stuff.")
      ("trainEvery,Y", boost_po::value<double>(), "train every. Default:1 (every sample)")
      ("svmCostList,C",boost_po::value< vector<double> >(&svmCostList)->multitoken(), "One SVM_PFS will be build for each cost given. Default: --svmCostList=empty:no svm.")
      //("no-knn","Don't do knn")
      //("svm","Do svm")
      ("lambda,l", boost_po::value<double>(), "lambda for knn. Default:0.9999 ")
      //("const-k-of-n,c", boost_po::value<double>(), (Kofn::toString()+" .constant for kofn. Default:1 ").c_str() )
      //("power-k-of-n,p", boost_po::value<double>(), (Kofn::toString()+" .power P. Default:0.66 ").c_str() )
      ("kofnPowList,p",boost_po::value< vector<double> >(&kofnPowList)->multitoken(), "Kofn power list. Default: 0.66")

      ;
    
    //transfer command line to variable vm
    boost_po::variables_map vm;        
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm); 
    
    //pull back values into static class variables
    if (vm.count("help")) {std::cerr << desc << std::endl; exit(EXIT_FAILURE);}
    
    if (vm.count("Rdescriptor"))  
      Rdescriptor_files=true; 
    else
      Rdescriptor_files=false;
    
//     if (vm.count("nn"))  
//       nearest_neighbors=true; 
//     else
//       nearest_neighbors=false;

    if (vm.count("shuffle"))  
      shuffle=true; 
    else
      shuffle=false;


//     if (vm.count("sequential"))  
//       sequential=true; 
//     else
//       sequential=false;


    /*    if (vm.count("twopass"))  
      do_prune=true; 
    else
      do_prune=false;
    */

//     if (vm.count("remove_global"))  
//       removeGlobal=true; 
//     else
//       removeGlobal=false;
// 
//      if (vm.count("learn_global"))  
//        knownroot=false; 
//      else
//        knownroot=true; 


//     if (vm.count("switch"))  
//       do_switch=true; 
//     else
//       do_switch=false;
// 
//     if (vm.count("ks_test"))  
//       do_rp_ks=true; 
//     else
//       do_rp_ks=false;
// 
    if (vm.count("alpha"))//{
      alpha = vm["alpha"].as<double>(); 
//       if((alpha<0)||(alpha>1)){
// 	cerr<<" Wrong alpha"<<endl;
// 	exit(1);
//       }
//          }
    else 
      alpha = 0.05;



//     if (vm.count("prop_weight"))  
//       proportional_weights=true; 
//     else
//       proportional_weights=false;

    
    

    if (vm.count("classify"))  
      cy_name = vm["classify"].as<std::string>(); 

    //if (vm.count("classify1"))  
    //  cy_name1 = vm["classify1"].as<std::string>(); 
    

//     if (vm.count("constant_c"))  
//       constant_c = vm["constant_c"].as<double>(); 
//     else 
//       constant_c = 0.0;

    if (vm.count("theta0"))  
      theta0 = vm["theta0"].as<double>(); 
    else 
      theta0 = -1.0;

    if (vm.count("dont_randomize"))  
      randomize = false; 
    else 
      randomize = true;
    
    
    
    if (vm.count("maxnsamples"))  
      maxnsamples = vm["maxnsamples"].as<Point_cloud::size_type>(); 
    else 
      maxnsamples =  std::numeric_limits<Point_cloud::size_type>::max();

    
    if (vm.count("max_z_samples"))  
      max_z_samples = vm["max_z_samples"].as<Point_cloud::size_type>(); 
    else 
      max_z_samples =  std::numeric_limits<Point_cloud::size_type>::max();

    
    
//     if (vm.count("allowed_error_diam"))  
//       allowed_error_diam = vm["allowed_error_diam"].as<double>(); 
//     else 
//       allowed_error_diam = 0.0;


    //    if (vm.count("precision_digits"))  
    //     precision_bits = vm["precision_digits"].as<unsigned int>(); 
    // else 
    //  precision_bits = 64;


//     if (vm.count("xml"))  
//       xml_output=true; 
//     else
//       xml_output=false;
// 
//     if (vm.count("vmd"))  
//       vmd_output=true; 
//     else
//       vmd_output=false;

//     if (vm.count("kdtree"))  
//       kd_tree = true; 
//     else
//       kd_tree = false;
    
    if (vm.count("expecgain"))  
      compute_expectedGain = true; 
    else
      compute_expectedGain = false;

    
    
//     if (vm.count("color_opt"))  
//       color_optimized=true; 
//     else
//       color_optimized=false;
// 
// 
//     if (vm.count("proj_dir"))  
//       proj_dir = vm["proj_dir"].as<char>(); 
//     else
//       proj_dir = 'r';
// 
//     if (vm.count("split_size_threshold"))  
//       split_size_threshold = vm["split_size_threshold"].as<unsigned int>(); 
//     else
//       split_size_threshold = 2;

//     if (vm.count("max_k"))  
//       maxK = vm["max_k"].as<unsigned int>(); 
//     else
//       maxK = 30;


    if (vm.count("nperm"))  
      nperm = vm["nperm"].as<unsigned int>(); 
    else
      nperm = 0;


    if (vm.count("iter")){  
      iter_max = vm["iter"].as<unsigned int>();
      if(iter_max<1){
	cerr<<"At least one tree must be built"<<endl;
	exit(1);
      }
	
    }else
      iter_max = 20;


//     if (vm.count("delta")){
//       
//       delta = vm["delta"].as<double>(); 
//       if((delta<0)||(delta>1)){
// 	cerr<<" Wrong delta"<<endl;
// 	exit(1);
//       }
//     }else 
//       delta = 0;

//     if (vm.count("precision"))  
//       precision = vm["precision"].as<double>(); 
//     else
//       precision = 1e-4;

    
//     if (vm.count("wedges"))  
//       wedges = vm["wedges"].as<unsigned long long int>(); 
//     else
//       wedges = 16;

    
    if (vm.count("rand_seed"))  
      rand_seed = vm["rand_seed"].as<unsigned int>(); 
    else
      rand_seed = std::time(0);

    cout<<"Using rand_seed ="<<rand_seed<<endl;

    if (vm.count("rand_seed2"))  
      rand_seed2 = vm["rand_seed2"].as<unsigned int>(); 
    else
      rand_seed2 = rand_seed+123456;

    cout<<"Using rand_seed2 ="<<rand_seed2<<endl;

    
    if (vm.count("coord_from"))  
      coord_from = vm["coord_from"].as<int>();
    else
      coord_from = 0;

//     if (vm.count("coord_to")){  
//       coord_to = vm["coord_to"].as<int>();
//       cout<<"Coordinate filter, to "<<coord_to<<endl;
//     }else
//       coord_to = -1;

    if (vm.count("coord_width"))  
      coord_width = vm["coord_width"].as<int>();
    else
      coord_width = 0;
    

//     if (vm.count("startAt"))  
//       startAt = vm["startAt"].as<double>(); 
//     else 
//       startAt =  0.0;

    if (vm.count("trainEvery"))  
      trainEvery = vm["trainEvery"].as<double>(); 
    else 
      trainEvery =  1;


    if (!vm.count("svmCostList")) {
//       svmCostList.push_back(1);
//       svmCostList.push_back(10);
//       svmCostList.push_back(10000);
        no_svm = true;
    }else
      no_svm = false;

    if (!vm.count("kofnPowList")) {
      //kofnPowList.push_back(0.1);
      //kofnPowList.push_back(0.2);
      kofnPowList.push_back(0.3);
      //kofnPowList.push_back(0.4);
      kofnPowList.push_back(0.5);
      //kofnPowList.push_back(0.6);
      kofnPowList.push_back(0.7);
      //kofnPowList.push_back(0.8);
      kofnPowList.push_back(0.9);
    }
    
    if(vm.count("no-knn"))
      no_knn = true;
    else
      no_knn = false;
    
//     if(vm.count("svm"))
//       no_svm = false;
//     else
//       no_svm = true;

    if (vm.count("lambda"))  
      lambda = vm["lambda"].as<double>(); 
    else 
      lambda =  0.9999;

    if (vm.count("const-k-of-n"))  
      const_k_of_n = vm["const-k-of-n"].as<double>(); 
    else 
      const_k_of_n =  1.0;
    
//     if (vm.count("power-k-of-n"))  
//       power_k_of_n = vm["power-k-of-n"].as<double>(); 
//     else 
//       power_k_of_n =  0.66;
    
    
/*    if (vm.count("twosample")){  
      twosample = vm["twosample"].as<std::string>(); 
      if(!vm.count("classify")){
	std::cerr << "Wrong options; run with --help" << std::endl;
	exit(EXIT_FAILURE);
      }
    }*/
    
    /*
    else if (vm.count("dirname")) { 
      assign_string(this->dir_name, vm["dirname"].as<std::string>()); 
      //CGAL_precondition(AppliManager_score::if_name0[vm["filename"].as<std::string>().length()]=='\0');
    } 
    */

    if (vm.count("xml_path"))  	
      xml_path = vm["xml_path"].as<std::string>(); 


    if (vm.count("filename_mixed")){
      if (!vm.count("classify")){
	cerr<<"file to be classified is mandatory with mixed file"<<endl;
	exit(1);
      }
      if_name_mixed = vm["filename_mixed"].as<std::string>(); 
    }
    
    if (vm.count("filename1"))  
      if_name1 = vm["filename1"].as<std::string>(); 

    
    if (vm.count("filename0"))  
      if_name0 = vm["filename0"].as<std::string>(); 

    if (vm.count("filenamez"))  
      if_namez = vm["filenamez"].as<std::string>(); 


    
    if(! (vm.count("filename0") || vm.count("filename_mixed") || vm.count("filenamez") )) {
      std::cerr << "No input filename; run with --help" << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  catch(std::exception& e) {
    std::cerr << "Error: " << e.what() << "\n";
    std::exit(1);
  }
  
  coord_from = std::max(coord_from,0);
  coord_width = std::max(coord_width,0);
  coord_to = coord_from + coord_width - 1;
  
  if(coord_from<=coord_to){
    cout<<"Coordinate filter, from "<<coord_from<<endl;
    cout<<"Coordinate filter, to "<<coord_to<<endl;
  }
  
  if(!shuffle && !randomize){
    cout<<"###############################################################################"<<endl;
    cout<<"############### WARNING : SWITCHING WITHOUT SHUFFLING OR RANDOMIZING ##########"<<endl;
    cout<<"###############################################################################"<<endl;
  }
  
  if(randomize &&  !if_name_mixed.empty()){
    cout<<"###############################################################################"<<endl;
    cout<<"################## WARNING : RANDOMIZING MIXED FILE  ##########################"<<endl;
    cout<<"###############################################################################"<<endl;
  }
  
}

//================================================================================
// application
//================================================================================

#include "xml_serialization.h"
//#include <CGAL/Kernel/interface_macros.h>
//#include "CGAL/Cartesian.h"

#include "Dim_d_tools.h" 


// ATTENTION: this will use the last gains
void Application_manager_blind::generate_output_expec_gain(string fname_base,double pval) {
    
    std::string fname0,fname1;
    if(!if_name_mixed.empty()){
      fname0 = boost::filesystem::path(if_name_mixed).filename().string();
    }else{
      fname0 = boost::filesystem::path(if_name0).filename().string();
      fname1 = boost::filesystem::path(if_name1).filename().string();
    }
  
  
    string fnames= fname0 + "_" + fname0 + "_";
//   if(nonseq)
//     prefix="output_MUTINFO_";
//   else 
//     prefix="output_MDL_";
  
    std::string ofilename1 =(boost::filesystem::path(xml_path) /
                             boost::filesystem::path(  fname_base + "_" + fnames +".expec_gains.csv" )).string();

                             
    //feedback: expected gain in each location stored in 6th element of point tuple
    std::ofstream ofs(ofilename1.c_str());

    
    ofs<<"pvalue="<<pval<<", theta0="<<res.theta0<<endl;

    //DO THIS FOR EACH SYMBOL: SHOWING ALL a posteriori probs GAINS :
    // ATTENTION: this will use the last gains recorded in 6th record of tuples
    for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++) {
        ofs <<it->get<0>()<< " " << it->get<3>()<<" "<<it->get<6>()[0]<<" "<<it->get<8>()<<endl;
    }

}



//get some info in res and add the rest
void Application_manager_blind::generate_output(boost::archive::xml_oarchive & xml){//, string typestr){
    
    boost::filesystem::path file0 = (!if_name_mixed.empty()? if_name_mixed:if_name0);
    boost::filesystem::path file1 = if_name1; 
    
    if(file0.is_relative())
      res.file0 = boost::filesystem::canonical(boost::filesystem::current_path() / 
                           file0).string();
    else
      res.file0 = file0.string();
                           
    if(file1.is_relative())
      res.file1 = boost::filesystem::canonical(boost::filesystem::current_path() / 
                           file1).string();
    else
      res.file1 = file1.string();
                               
    
    res.size_0 =  pc.getCounts()[0];
    res.size_1 =  pc.getCounts()[1];
    
    res.cpu_time = timerSWS.format(2, "%t");

    
//     res.proportional_weights = proportional_weights;
    
    res.rand_seed = rand_seed;
    res.rand_seed2 = rand_seed2;
    //resolution in linux for user/system times is 10000000ns=0.01s
    res.cpu_time=timerSWS.format(2, "%t");
    
    res.use_random_device = randomize;
    res.theta0 = pc.get_P0Dist()[0].getWeightProb();

    
    xml << boost::serialization::make_nvp("MDL_RESULT",res);
    //xml << boost::serialization::make_nvp("KNNLOO_RESULT",res);

    
    
    for(unsigned p=0;p<pc.get_number_of_pops();p++){
      Data_summary ds;
      Point_cloud::pop_filtered_point_d_iterator beg=pc.get_begin_pop_filtered_point_d(p);
      Point_cloud::pop_filtered_point_d_iterator end=pc.get_end_pop_filtered_point_d(p);
      
      //this doesn't make any sense here since population are sorted according to RP tree //ds.first_point=*beg;
      ds.dim=pc.get_dim();
      ds.n=pc.getCounts()[p];
      ds.spec=pc.getSpec(p);
      //dummy
      //covariance;
      T_barycenter_d<Kernel_d, Point_cloud::pop_filtered_point_d_iterator> barycentr;
      ds.mean=barycentr(beg,end);
      
      stringstream ss;//create a stringstream
      ss << "data"<<p;
      
      xml << boost::serialization::make_nvp(ss.str().c_str(),ds);
      
      //xml2 << boost::serialization::make_nvp(ss.str().c_str(),ds);
      
    }
  



 
  
}


#if 0

#include <RInside.h>                    // for the embedded R via RInside


void Application_manager_blind::leave_one_out_application(boost::archive::xml_oarchive & xml) {
  
      timerSWS.start();

      Kofn::setPower(power_k_of_n);
      //Kofn::setConst(const_k_of_n);
      
      Kofn k_of_n;
//      int nTrees=iter_max;
//      ANN_proximity_tree::set_bucket_maximal_size(k_of_n(pc.get_size())+1);

      std::stringstream ss;

#if 0
      //EXACT KNN?
      int nTrees=1;
      ANN_proximity_tree::set_bucket_maximal_size(pc.get_size()+1);
      ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
      KNN knn(nTrees);
      cout<<"random seed for knn proximity trees: "<<rand_seed2<<endl;
      ss<<"ANN_proximity_tree: nTrees=" << nTrees << " bucket_maximal_size=" << ANN_proximity_tree::get_bucket_maximal_size();

#else
      KNN knn;
      ss<<"FLANN Linear (exact)";
#endif
      

      LKNN lknn(knn);
      ss<<" K_of_n="<<Kofn::toString();
      
      lknn.knnParams = ss.str();
      ///train knn structure with all points
      lknn.insert(pc.get_begin_sym_type(),pc.get_end_sym_type(), pc.get_begin_point_d(), pc.get_end_point_d() );
      
      typedef double FT;

      Sym_type npops=pc.get_number_of_pops();
      
      std::vector< std::vector<FT> > pops_scores(npops);
      
      int k=k_of_n(pc.get_size()-1);

      
      sym_type_iterator sym_it=pc.get_begin_sym_type();
      point_d_iterator ctxt_it=pc.get_begin_point_d();
      for(;ctxt_it!= pc.get_end_point_d();sym_it++,ctxt_it++){
        //std::cout <<   *sym_it;
        pops_scores[*sym_it].push_back(lknn.predict1_without_querysample<FT>(*ctxt_it,*sym_it,k,npops));
      }

#ifndef NDEBUG
      std::cout << "scores for pop0 "<<std::endl;
      for(std::vector<FT>::iterator it=pops_scores[0].begin();it!=pops_scores[0].end();it++)
        std::cout << *it <<"," ;

      std::cout << "\nscores for pop1 "<<std::endl;
      for(std::vector<FT>::iterator it=pops_scores[1].begin();it!=pops_scores[1].end();it++)
        std::cout << *it <<",";

      std::cout<<std::endl;
#endif      
      
#if 1      
      //MW with pop_scores
      // Create the R instance that will be used throughout the application
      RInside R;          // create an embedded R instance
      
      Rcpp::NumericVector v_scores0(pops_scores[0].begin(),pops_scores[0].end());
      Rcpp::NumericVector v_scores1(pops_scores[1].begin(),pops_scores[1].end());


      R["v_scores0"]=v_scores0;
      R["v_scores1"]=v_scores1;
  

  std::string str0;
  
  bool KS=false;
  if(KS)
    //Kolmogorov-Smirnov test, two-sided, exact p-value for sample sizes smaller than 100, otherwise it uses the asymptotic formula, it can give p-value=0
    str0="ks.test(v_scores0,v_scores1,\"two-sided\")[2]$p.value";
  else
    str0="library(coin)\n";
    str0+="df <- data.frame(s=c(v_scores0,v_scores1),label=c(rep(\"X\", length(v_scores0)),rep(\"Y\", length(v_scores1)))) \n";
    str0+="wt <- wilcox_test(s~label,data=df,distribution=\"exact\") \n";
    str0+="pvalue(wt) \n";
    
    std::cout<<str0;
  
    //str0="wilcox.test(v_scores0,v_scores1)$p.value";
    //"cat('Showing v_indx0\n'); print(v_indx0); "
    //"cat('Showing v_indx1\n'); print(v_indx1); "


    //"cvmts.pval(cvmts.test(v_indx0,v_indx1),length(v_indx0),length(v_indx1))[1]";  
    //std::string str1= "library(\"CvM2SL2Test\")";
    //R.parseEval(str1);

  res.parameters = lknn.toString()+(KS?" KS":" MW-coin");
  res.p_value = Rcpp::as< double >(R.parseEval(str0));

  std::cout<<"p-value: "<<res.p_value<<std::endl;

#endif
  
  timerSWS.stop();
  
  generate_output(xml);

  std::cout.flush();

}
 
#endif



#if 1
void Application_manager_blind::switching_application(boost::archive::xml_oarchive & xml) {
        
    //typedef std::pair<const Point_d*,Sym_type> Pair;

    timerSWS.start();

    Sym_type alphaCard = pc.get_number_of_pops();

    
    typedef vector<BasePFS* > PFSPtrVec;
    typedef vector<PFSResult> ExpResVec;
    
    PFSResult e; //used for inserting in all_experts

    
    ExpResVec all_experts; //vector of pointers (PFS is abstract), but experts are cloned anyway when inserted in the mixture if cloned_experts = true (default value)
    PFSPtrVec experts_for_mixture; //new will be called for inserting 

    //// REFERENCE PFS (P0) ///////////////////
    cout<<"Creating Constant PFS"<<endl;
    ConstantPFS * const_pfs =new ConstantPFS(pc.get_P0Dist(),alphaCard);
    //experts_for_mixture.push_back(const_pfs);
    e.pfs = const_pfs;
    all_experts.push_back(e);
    //// END REFERENCE PFS (P0) ///////////////////

    
    ///////  KNN STUFF /////////////
    //if(!no_knn){

    for(vector<double>::iterator it=kofnPowList.begin();it!=kofnPowList.end();it++){
      //Kofn::setPower(power_k_of_n);
      //Kofn::setConst(const_k_of_n);
      
      Kofn k_of_n(*it);
#ifdef PROXTREES
      int nTrees=iter_max;
      ANN_proximity_tree::set_bucket_maximal_size(k_of_n(pc.get_size())+1);
      ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
      KNN knn(nTrees);
#else
      KNN knn;
#endif
      
      LKNN lknn(knn);
      std::stringstream ss;
#ifdef PROXTREES
      cout<<"random seed for knn_pfs proximity trees: "<<rand_seed2<<endl;
      ss<<"ANN_proximity_tree: nTrees=" << nTrees << " bucket_maximal_size=" << ANN_proximity_tree::get_bucket_maximal_size();
#endif

      lknn.knnParams = ss.str();
      cout<<"Creating KNN PFS with k(n)="<<k_of_n.toString()<<" "<<ss.str()<<endl;
      cout<<"lambda="<<lambda<<endl;
      ConstantPFS p0PFS(pc.get_P0Dist(),alphaCard);
      KNNPFS * knn_pfs1=new KNNPFS(lknn,alphaCard,lambda,p0PFS,k_of_n,false);
      experts_for_mixture.push_back(knn_pfs1);
      e.pfs = knn_pfs1;
      all_experts.push_back(e);
    }      

      
//       KPowofn::setPower(2.0/3.0);
//       KPowofn k_pow_of_n;
//       ANN_proximity_tree::set_bucket_maximal_size(k_pow_of_n(pc.get_size())+1);
//       ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
//       LKNN lknnpow(knn);
//       std::stringstream ss2;
//       cout<<"random seed for knn_pfs proximity trees: "<<rand_seed2<<endl;
//       ss2<<"ANN_proximity_tree: nTrees=" << nTrees << " bucket_maximal_size=" << ANN_proximity_tree::get_bucket_maximal_size();
// 
//       lknnpow.knnParams = ss2.str();
//       cout<<"Creating KNN PFS with k(n)="<<k_pow_of_n.toString()<<" "<<ss2.str()<<endl;
//       
//       
//       experts_for_mixture.push_back(new KNNPOWPFS(lknn,alphaCard));
//       e.pfs = experts_for_mixture.back();
//       all_experts.push_back(e);
      

      ////SIMPLE SWITCH 

//       if(0){
//         cout<<"SIMPLE SWITCH"<<endl;
//         //USE CACHE: knn_pfs trained it 
//         KNNPFS knn_pfs(lknn,alphaCard,lambda,p0PFS,false);
//      
// #ifdef PROXTREES
//         cout<<"random seed for knn_pfs proximity trees: "<<rand_seed2<<endl;
//         ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
// #endif
//         
//         WP total_prob_knn = knn_pfs.predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
//           
//         double CL=-log2(total_prob_knn);
//         cout<<"CL: "<<CL<<endl;
// //         double pvalue= BasePFS::no_hypercompression_pvalue(p0_prob,total_prob_knn);
// //         cout<<"pvalue: "<<pvalue<<endl;     
// 
//         //LKNN::use_cache = true;
//  
//        
//         Point_cloud::sym_type_iterator sym_it=pc.get_begin_sym_type();
//         Point_cloud::point_d_iterator ctxt_it=pc.get_begin_point_d();
//         long s=1;
//         WP total_prob_ssw(0);
//         //note that this necessarily switches
//         for(;sym_it!=pc.get_end_sym_type();sym_it++,ctxt_it++){
//           WP total_prob_one_ssw(1);
//           knn_pfs.reset_n(); //but n has to be reset, for a proper calculation of k
//           total_prob_one_ssw *= const_pfs->predict_and_process(pc.get_begin_sym_type(),sym_it+1,pc.get_begin_point_d(), ctxt_it+1 );
//           total_prob_one_ssw *= knn_pfs.predict_and_process_skip(s,pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d());
//           
//           std::cout<< -log2(total_prob_one_ssw) << std::endl;
//           //WP pi_s = 1./(s*(s+1));
//           WP pi_s = 1./pc.get_size();
//           std::cout<< "pi(s)="<<pi_s<<std::endl;
//           total_prob_one_ssw *= pi_s;
//           total_prob_ssw+=total_prob_one_ssw;
//           //std::cout.flush();
//           s++;
// 
//         }
//         std::cout<<"CL SIMPLE SWITCH: "<< -log2(total_prob_ssw) << std::endl;
//         
//         //LKNN::use_cache = false;
// 
//       }
// 
      
      
      
    //}
    ///////  END KNN STUFF ////////////



   
   

    /////// SVM STUFF /////////////////
    //if(!no_svm){
      //size_type train_every;
      //train_every = trainEvery;
      //if(trainEvery>0)
      //  train_every = pc.get_size() * trainEvery;
      //else
      //  train_every = 10;
      
      for(vector<double>::iterator it=svmCostList.begin();it!=svmCostList.end();it++){
        cout<<"Creating SVM PFS with C="<<*it<<endl;
        SVMPFS * svm_pfs = new SVMPFS( alphaCard, false, trainEvery, *it,
                                        pc.get_begin_point_d(),pc.get_end_point_d()  );
        experts_for_mixture.push_back(svm_pfs);
        e.pfs = svm_pfs;
        all_experts.push_back(e);

      }
    //}    
    /////// END SVM STUFF /////////////////
    
    //// MIXTURES
    //if(1){
      cout<<"Creating BMA PFS"<<endl;
      cout<<"Mixing "<<experts_for_mixture.size()<<" experts"<<endl;
      BMAPFS bma_pfs(experts_for_mixture.begin(),experts_for_mixture.end(), alphaCard);
      e.pfs = &bma_pfs;
      all_experts.push_back(e);
    //}
    
//     cout<<"Creating SWITCH PFS"<<endl;
//     SWITCHPFS sws_pfs(experts_for_mixture.begin(),experts_for_mixture.end(), alphaCard);
//     SwitchSlow< Sym_type, Point_d, WP > sws_pfs(experts_for_mixture.begin(),experts_for_mixture.end(), alphaCard);

    ////if we use a randomized knn, it can happen that gain(bma)<gain(knn_pfs)-1
    ////since the experts are cloned, the random sequence will be different for the "same" expert
    
//     e.pfs = &sws_pfs;
//     all_experts.push_back(e);

    //WP p0_prob = experts_for_mixture[0]->predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
    
    //size_type  startIndx= startAt*pc.get_size();
    //if(startIndx==0){
      

    //for switching it is necessary to clone...so this doesn't work
//     BasePFS::predict_all_and_process_base(all_experts.begin(),all_experts.end(),
//                                           experts_for_mixture.begin(),experts_for_mixture.end(),
//                                           pc.get_begin_sym_type(),pc.get_end_sym_type(),
//                                           pc.get_begin_point_d(), pc.get_end_point_d() );
    
    
// /////////// SIMPLE SWITCH P0+KNN
//         KNNPFS knn_pfs(lknn,alphaCard,lambda,p0PFS,false);
// #ifdef PROXTREES
//         cout<<"random seed for knn_pfs proximity trees: "<<rand_seed2<<endl;
//         ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
// #endif
// //         //train it to fill the cache
// //         cout<<"Filling the cache for SimpleSwitch"<<endl;
// //         knn_pfs.predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
// //         
// //         knn_pfs.set_cache(true);
// 
//         SSWITCH ss_pfsU(const_pfs,&knn_pfs,true);
//         e.pfs = &ss_pfsU;
//         all_experts.push_back(e);
// 
//         SSWITCH ss_pfsS(const_pfs,&knn_pfs,false);
//         e.pfs = &ss_pfsS;
//         all_experts.push_back(e);

/////////// EFFICIENT SWITCH DEFAULT stdCore
      
    cout<<"Creating stdCore SSWITCHDEF PFS"<<endl;
    PFSPtrVec experts_non_final, experts_final;//experts are cloned when inserted in the mixture
    experts_non_final.push_back(const_pfs);
    experts_final.push_back(&bma_pfs);
    StdCore<WP> *stdCore=new StdCore<WP>;
    SWITCHPFS sws_pfs_std(experts_non_final.begin(),experts_non_final.end(),
                       experts_final.begin(),experts_final.end(), alphaCard, stdCore);
    e.pfs = &sws_pfs_std;
    all_experts.push_back(e);

/////////// EFFICIENT SWITCH DEFAULT unifCore
      
    cout<<"Creating unifCore SSWITCHDEF PFS"<<endl;
    //PFSPtrVec experts_non_final, experts_final;//experts are cloned when inserted in the mixture
    //experts_non_final.push_back(const_pfs);
    //experts_final.push_back(&bma_pfs);
    //parameter is the horizon
    UnifCore<WP> *unifCore=new UnifCore<WP>(pc.get_end_sym_type()-pc.get_begin_sym_type());
    SWITCHPFS sws_pfs_unif(experts_non_final.begin(),experts_non_final.end(),
                       experts_final.begin(),experts_final.end(), alphaCard, unifCore);
    e.pfs = &sws_pfs_unif;
    all_experts.push_back(e);

      
      
/////////// SIMPLE SWITCH P0+BMA

      
      SSWITCH ss_bmaU(const_pfs,&bma_pfs,true);
      e.pfs = &ss_bmaU;
      all_experts.push_back(e);
        
      SSWITCH ss_bmaS(const_pfs,&bma_pfs,false);
      e.pfs = &ss_bmaS;
      all_experts.push_back(e);
    
    
      for(ExpResVec::iterator it=all_experts.begin();it!=all_experts.end();it++){
        cout<<"Predicting and processing for "<<it->pfs->toString()<<endl;
#ifdef PROXTREES       
        cout<<"random seed for knn_pfs proximity trees: "<<rand_seed2<<endl;
        ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
#endif

        /*if(SSWITCH* sspfs = dynamic_cast<SSWITCH*>(it->pfs)){
          it->total_prob = sspfs->predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );      
        }else
        */
        
        it->alpha = alpha;
        it->total_prob = it->pfs->predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d(),
                                                      it->stoppingTime, it->alpha, all_experts.begin()->pfs );
        
        
        WP p0_prob = all_experts.begin()->total_prob;
          
        it->cum_gain=log2(it->total_prob)-log2(p0_prob);
        cout<<"cum_gain: "<<it->cum_gain<<endl;
        it->pvalue= BasePFS::no_hypercompression_pvalue(p0_prob,it->total_prob);
        cout<<"pvalue: "<<it->pvalue<<endl;     
        if(SVMPFS* svmpfs = dynamic_cast<SVMPFS*>(it->pfs)){
          cout<<"deleting samples from svm_pfs..."<<endl;
          svmpfs->deleteSamples();
        }
      }
      

     
      
   
      
      
      
//     }else{
//    
//       cout<<"STARTING AT "<<startIndx<<endl;
// 
//       svm_prob100 = svm_pfs100.process_then_predict_and_process(startIndx,pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d(),const_pfs  );
//       double cum_gain_svm100=log2(svm_prob100)-log2(p0_prob);
//       cout<<"cum_gain_svm100: "<<cum_gain_svm100<<endl;
// 
// 
//       cout<<"random seed for sws_pfs proximity trees: "<<rand_seed2<<endl;
//       ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
//       sws_prob = sws_pfs.process_then_predict_and_process(startIndx,pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d(),const_pfs );
//       double cum_gain_knn=log2(knn_prob)-log2(p0_prob);
//       cout<<"cum_gain_knn: "<<cum_gain_knn<<endl;
// 
//       
//       cout<<"random seed for bma_pfs proximity trees: "<<rand_seed2<<endl;
//       ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
//       bma_prob = bma_pfs.process_then_predict_and_process(startIndx,pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d(),const_pfs );
//       double cum_gain_sws=log2(sws_prob)-log2(p0_prob);
//       cout<<"cum_gain_sws: "<<cum_gain_sws<<endl;
//       
//       cout<<"random seed for knn_pfs proximity trees: "<<rand_seed2<<endl;
//       ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
//       knn_prob = knn_pfs.process_then_predict_and_process(startIndx,pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d(),const_pfs );
//       double cum_gain_bma=log2(bma_prob)-log2(p0_prob);
//       cout<<"cum_gain_bma: "<<cum_gain_bma<<endl;
//       
//     }


    //USE CACHE: knn_pfs trained it 
/*    LKNN::use_cache = true;
    
    double knn_perm_pvalue=999;
    if(nperm>0){
      //permutation test
      //cout<<"SEED: "<<rand_seed2<<endl;
      boost::random::mt19937 gen(rand_seed2);

      pc.save_ids_state();
      int extreme_count=0;
      cout<<"ref : "<<-log2(knn_prob)<<endl;
      for(int i=0;i<nperm;i++){
        pc.shuffle_population_ids(gen);
         
        WP knn_prob_perm; 
        if(LKNN::use_cache){
          //use knn_pfs, which has the updated cached structure
          knn_pfs.reset_n(); //but n has to be reset, for a proper calculation of k
          knn_prob_perm = knn_pfs.predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
        }else{//otherwise I need a fresh expert for each permutation (with the same seed for knn)
          cout<<"random seed for knn_pfs_perm proximity trees: "<<rand_seed2<<endl;
          ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
          KNN_PFS<LKNN, Sym_type, Point_d, WP, Kofn> knn_pfs_perm(lknn,alphaCard);//lknn is an empty structure
          knn_prob_perm = knn_pfs_perm.predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
        }
        cout<<"perm: "<<-log2(knn_prob_perm)<<endl;
        if(knn_prob_perm>=knn_prob)
          extreme_count++;
      }
      //+1 suggested here: http://www.ncbi.nlm.nih.gov/pmc/articles/PMC379178/
      //www.stat.cmu.edu/~cshalizi/402/lectures/08-bootstrap/lecture-08.pdf
      //www.ncbi.nlm.nih.gov/pubmed/21044043
      //The valid but conservative p-value pu has been recommended by a number of authors
      //including Davison and Hinkley (1997), Manly (1997) and Ernst (2004).
      knn_perm_pvalue= ((double)extreme_count+1)/((double)nperm+1);
      cout//<<"\textreme_count:"<<extreme_count
        //<<scientific
        <<"KNN permpval: "<<knn_perm_pvalue<<endl;
      
      pc.restore_ids_state();
    }      
*/

    //BOOST_SERIALIZATION_ASSUME_ABSTRACT(BasePFS);

    //xml.template register_type< BasePFS >();
//     xml.template register_type< ConstantPFS >();
//     xml.template register_type< KNNPFS >();
//     xml.template register_type< SVMPFS >();
//     xml.template register_type< BMAPFS >();
//     xml.template register_type< SWITCHPFS >();

  
//     for(PFSPtrVec::iterator it=all_experts.begin();it!=all_experts.end();it++){
//       cout<<"xml for expert"<<endl;
//       xml <<  boost::serialization::make_nvp("expert",*it);
//     }

    xml <<  boost::serialization::make_nvp("experts",all_experts);
    
    
    

//    res.unconditional_cost = -log2(p0_prob);
//     res.knn_switch_conditional_cost = -log2(sws_prob);
//     res.knn_switch_pvalue_bound = no_hypercompression_pvalue(p0_prob,sws_prob);
//     res.max_iter=iter_max;//NUMBER OF TREES USED FOR PROXIMITY TREES
    //res.startIndx=startIndx;
    
//     res.knn_bma_conditional_cost = -log2(bma_prob);
//     res.knn_bma_pvalue_bound = no_hypercompression_pvalue(p0_prob,bma_prob);
// 
// 
//     res.knn_conditional_cost = -log2(knn_prob);
//     res.knn_pvalue_bound = no_hypercompression_pvalue(p0_prob,knn_prob);
// 
//     res.knn_perm_pvalue = knn_perm_pvalue;
  


    timerSWS.stop();
    

//     std::string fname0,fname1;
//     if(!if_name_mixed.empty()){
//       fname0 = boost::filesystem::path(if_name_mixed).filename().string();
//     }else{
//       fname0 = boost::filesystem::path(if_name0).filename().string();
//       fname1 = boost::filesystem::path(if_name1).filename().string();
//     }

    
    generate_output(xml);
    

    
    //vector<WP::FT_Type> out_expec_gain(pc.get_size());

    if(compute_expectedGain){
//       if(LKNN::use_cache){
//         cerr<<"compute_expectedGain not compatible with LKNN::use_cache==true"<<endl;
//         exit(1);
//       }
      for(ExpResVec::iterator it=all_experts.begin();it!=all_experts.end();it++){
      
        it->pfs->compute_expectedGain(*const_pfs,
                                      pc.get_begin_point_d(), pc.get_end_point_d(),
                                      pc.get_begin_gain(), pc.get_end_gain(),
                                      pc.get_begin_pcond(),pc.get_end_pcond());
    
        generate_output_expec_gain(it->pfs->toSString(),it->pvalue );

      }
    }
    
    for(PFSPtrVec::iterator it=experts_for_mixture.begin();it!=experts_for_mixture.end();it++)
       delete(*it);

    //now experts should be deleted

    
}


#endif








void Application_manager_blind::run_application()
{


 
    // Create the R instance that will be used throughout the application
    //  RInside R(argv,argc);          // create an embedded R instance
    //RInside R;          // create an embedded R instance

    
    //load two separate point clouds when file is not mixed
    Point_cloud* pc0=NULL;
    Point_cloud* pc1=NULL;
    if(randomize &&  if_name_mixed.empty()) {
      pc0=new Point_cloud();
      pc1=new Point_cloud();
    }
    
//    if(!Rdescriptor_files) {

        if(!if_name_mixed.empty()) {
            if(cy_name.empty()) {
                cerr<<"file with points to be classified missing"<<endl;
                exit(1);
            }

            // load samples of population 0
            pc.load_multiple_pops_point_cloud(if_name_mixed);

        } else {
            if(randomize){
              if(!if_name0.empty())
                  // load samples of population 0
                  pc0->load_point_cloud(if_name0,std::numeric_limits<Point_cloud::size_type>::max(),coord_from, coord_to);

              if(!if_name1.empty())
                  // load samples of population 1
                  pc1->load_point_cloud(if_name1,std::numeric_limits<Point_cloud::size_type>::max(),coord_from, coord_to);
            }else{
              if(!if_name0.empty())
                  // load samples of population 0
                  pc.load_point_cloud(if_name0,std::numeric_limits<Point_cloud::size_type>::max(),coord_from, coord_to);

              if(!if_name1.empty())
                  // load samples of population 1
                  pc.load_point_cloud(if_name1,std::numeric_limits<Point_cloud::size_type>::max(),coord_from, coord_to);
              
            }
        }
        if(!cy_name.empty())
            // load points be classified
            pclassify.load_point_cloud(cy_name);

        if(!if_namez.empty()){
          pcz.load_point_cloud(if_namez,max_z_samples);
          pcz.assign_equal_weights(); // this is needed since we are using the weighted median version for splitting
        }
        
        //if(!cy_name1.empty())
        //  // load samples of population 0 to be classified
        //  pclassify.load_point_cloud(cy_name1);


 /*   } else {

        if(!if_name_mixed.empty()) {
            if(cy_name.empty()) {
                cerr<<"file with points to be classified missing"<<endl;
                exit(1);
            }

            // load samples of population 0
            pc.load_multiple_pops_point_cloud_from_R(if_name_mixed);

        } else {
            if(randomize){
              if(!if_name0.empty())
                  // load samples of population 0
                  pc0->load_point_cloud_from_R(if_name0);

              if(!if_name1.empty())
                  // load samples of population 1
                  pc1->load_point_cloud_from_R(if_name1);
            }else{
              if(!if_name0.empty())
                  // load samples of population 0
                  pc.load_point_cloud_from_R(if_name0);

              if(!if_name1.empty())
                  // load samples of population 1
                  pc.load_point_cloud_from_R(if_name1);
              
            }
        }
        if(!cy_name.empty())
            // load points to be classified
            pclassify.load_point_cloud_from_R(cy_name);

            //if(!cy_name1.empty())
            //  // load samples of population 0 to be classified
            //  pclassify.load_point_cloud_from_R(cy_name1);
        
        //if(!if_namez.empty())
        //  pcz.load_point_cloud_from_R(if_namez,max_z_samples);
        

    }
    */

    boost::random::mt19937 gen(rand_seed2+9999);

#if 1
    //random device
    if(randomize &&  if_name_mixed.empty()) {
        vector<Point_cloud::WP> * P0Dist=NULL;
        //theta0 for two pops
        if(theta0>=0) {
            P0Dist = new vector<Point_cloud::WP>(2);
            (*P0Dist)[0]=Point_cloud::WP(theta0);
            (*P0Dist)[1]=Point_cloud::WP(1-theta0);
        }

        vector<Point_cloud*> pcs(2);
        pcs[0]=pc0;
        pcs[1]=pc1;

        pc.sampleFromPops(gen,pcs,P0Dist,maxnsamples);
        if(P0Dist)
            delete P0Dist;
          
    }else{
      if(theta0>=0){
        pc.set_P0Dist_from_theta0(theta0);
      }else
        pc.set_P0Dist_as_ML();
    }
    
#endif
    //cout << "knownroot:"<<knownroot<<endl;

    if(pc0!=NULL)
      delete pc0;
    if(pc1!=NULL)
      delete pc1;

    //assing ids: for graph persistence (each point=node identified by this id)
    pc.assign_id_to_points();

//     if(proportional_weights)
//         pc.assign_proportional_weights();
//     else
        pc.assign_equal_weights();



    //THIS IS THE ORDER USED FOR CTS or seq CTW (unless many shuffles are required)
    if(shuffle) { //||(proj_dir=='a')){
        cout<<"shuffling point cloud..." <<endl;
        //pc.default_full_shuffle();
        //pc.full_shuffle(RPTree::getRNG());
        pc.full_shuffle(gen);
    }

    
    std::string fname0,fname1;
    if(!if_name_mixed.empty()){
      fname0 = boost::filesystem::path(if_name_mixed).filename().string();
    }else{
      fname0 = boost::filesystem::path(if_name0).filename().string();
      fname1 = boost::filesystem::path(if_name1).filename().string();
    }

    std::string extension=".xml";
    stringstream ss2;//create a stringstream for the base name
    ss2<< fname0+"_"+fname1+ "_SEQ_SWITCH" ;
    //ss2<< fname0+"_"+fname1+ "_KNN" ;
    string fname_base = ss2.str();
    
    std::ofstream ofs2((boost::filesystem::path(xml_path) /  
            boost::filesystem::path( string("res_")+fname_base/*+typestr*/+extension)).string().c_str());
    boost::archive::xml_oarchive xml(ofs2);

    

    if(1){
      //cout<<"shuffling point cloud (required for switching)..." <<endl;
      //pc.full_shuffle(gen);
      
      switching_application(xml);
      
      //leave_one_out_application(xml);
    }
      



}


