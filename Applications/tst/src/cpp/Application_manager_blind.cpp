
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

#include "VMD_engine.h"

#include "Results.h"

#include "CTW2.h"

#include <cassert>
#include <boost/filesystem.hpp>

#include "LogWeightProb.h"

namespace boost_po = boost::program_options;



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

      ("filenameD,D", boost_po::value<std::string>(), "Unlabeled training file containing a sequence for drift detection. If empty, uses filenamez instead")

      ("max_z_samples", boost_po::value<Point_cloud::size_type>(), "Max number of unlabeled samples to be used. default is max")

      
      ("randomize,Z","Use the random device. otherwise use ML for theta0")
      ("theta0,t", boost_po::value<double>(), "parameter for the random device sampling with distributiob Bernoulli(theta0), ignored if a mixed population file is provided or if not using the random device. ")
      ("maxnsamples,n", boost_po::value<Point_cloud::size_type>(), "Max number of samples to be used for all the point cloud (works with random device only). default is max")


      ("filename_mixed,F", boost_po::value<std::string>(), "Training file with mixed populations. --classify is mandatory in this case. First line contains dim, number of points, number of populations. Next lines contains coordinates of each point plus one integer in [0..number_of_pops-1] indicating the population which the sample belongs to.")

      ("xml_path,X",boost_po::value<std::string>(),"Path were result xml files should be produced")

      ("classify,y", boost_po::value<std::string>(), "File containing the points to be classified.")
      //("classify1,z", boost_po::value<std::string>(), "File containing the points of pop1 to be classified.")
      ("learn_global,L","Learn proportion with KT (don't use P0Dist instead(ML from the input files or given by theta0)) (learn it and use it in the mixtures as it is normally done in CTW and CTS.) Default: don't learn it")
      ("remove_global,U","The unconditional model is removed from the CTW and CTS mixtures (in CTS, only the no switch unconditional model). Default: not removed")


      ("delta,d", boost_po::value<double>(), "Failure probability for Kpotufe's RPTree construction. 0 means Covar RPTree is used. default is 0")
      ("allowed_error_diam,e", boost_po::value<double>(), "Allowed error for approximate diameter calculation (used in Kpotufe's construction and in Covar Tree with spherical cuts). Use 0 for exact diameter calculation. In both cases, JD Boissonat's algorithm is used. default is 0")

      ("constant_c,c", boost_po::value<double>(), "Covar tree: Constant c for deciding the type of cut at each stage. Use 0 for only random splits. default is 0")
      ("split_size_threshold,s", boost_po::value<unsigned int>(), "Covar tree: Minimum number of points needed in a node in order to continue splitting. default is 2 (maximum splitting)")
      ("proj_dir,p",boost_po::value<char>(),"Covar tree: r for random, e for exact pca, a for approx pca (it is recommended to shuffle to population for this)")
      ("vmd,v","Produce vmd description of the rptree")
      ("xml,x","Produce xml description of the rptree")

      //("kdtree,k","Use standard kd-tree (projection on axis with largest variance) instead of rptree")
      //("twopass,T","Do two-pass pruning algorithm. Default is CTW^2")

      ("switch,W","Compute codelength and p-value given by CTS. Consider whether population should be shuffled or not. default=false")

      ("sequential,Q","Sequential CTW2 or CTS2 depending on -W . default=false")


      ("ks_test,k","Compute Kolmogorov-Smirnov Test using the order given by the RPTrees. p-values are combined using Benjamini-Yekutyeli's method. default=false")
      ("alpha,a", boost_po::value<double>(),"alpha level considered for  p-value combination using Benjamini-Yekutyeli's method or optional stop. default=0.05")

      //("color_opt,C","Look for best cuts based on colors")
//      ("precision,p",boost_po::value<double>(), "Precision considered for tree pruning based on MDL")

//      ("precision_digits,P",boost_po::value<unsigned int>(), "Number of bits of precision for probability computations (MPFR library). Default is 64")

//      ("wedges,w",boost_po::value<unsigned long long int>(), "Number of wedges used for integer spherical coordinates compression")
      ("rand_seed,r",boost_po::value<unsigned int>(), "Seed for the RP tree random number generator ")
      //("nn,n","Predictive strategy based on k-Nearest Neighbors. Default is semi-predictive strategy based on RP Tree cells")
      //("max_k,K",boost_po::value<unsigned int>(),"max k for k-Nearest Neighbors. Default is 30.")
      ("shuffle,S","Shuffle data before beginning. randomness depends on rand_seed2. Default is no shuffling")
      //("prop_weight,w","assigns to each sample of population p a weight total_num_of_samples/samples_in_p (e.g., for weighted median")
      ("nperm,m",boost_po::value<unsigned int>(),"Number of permutations to be done for a permutation test (with CTW^2). Default is 0=no permutation test.")

      ("iter,i",boost_po::value<unsigned int>(),"Number of iterations for CTW^2, CTS^2 and RP_KS^2. Default is 20.")

      

      
      ("rand_seed2,q",boost_po::value<unsigned int>(), "Seed for the monte carlo random number generator (permutations) ")
      //("twosample,t", boost_po::value<std::string>(), "Output file containing data for two sample test (GoF test based on training data)")
 
      ("expecgain,E","Compute a posteriori expected gain at each given point.(for MDL versions only)")
 
      ("coord_from",boost_po::value<int>(), "Coordinate filter in [0..dims_in_file-1]: from. Default: 0 .")
//      ("coord_to",boost_po::value<int>(), "Coordinate filter  in [0..dims_in_file-1]: to. Default: -1 for no filter.")
      ("coord_width",boost_po::value<int>(), "Coordinate filter  in [0..dims_in_file]: to. Default: 0 = no filter.")

      ("startAt,A", boost_po::value<double>(), "Learn until index<n*A and use P0, then start using learned stuff.")
      
      ("makeProbGraph,P","Make weighted graph using probs")

//      ("makeGraph,G","Make weighted graph using product of expected gains divided by power of distance")

//      ("power,w", boost_po::value<double>(), "power for makeGraph. default: 0.5")

      
      ("notUnifWeighting,u","Don't use uniform tree weighting for makeProbGraph")

      ("input_tree_fname,T", boost_po::value<std::string>(), "Input file describing a full binary tree to be pruned. Other input files are ignored if specified")

      //("twopass", "twopass algorithm performed on each tree.")

      ("naturalHardClustering,N","Use natural weights for hard clustering (with -T option). Otherwise use uniform weights for creation,accretion,merge shapes.")

      ("window_size,w", boost_po::value<int>()->implicit_value(0), "window size. Value >0 : enables concept drift detection based on sequence given in filenamez. default: 0. no sliding window.")
      ("buffer_size,b", boost_po::value<int>()->implicit_value(0), "buffer size. default: 0. no buffer")
      
      ("knn_app,K", "knn application")
      ("bucket_maximal_size,M", boost_po::value<int>()->implicit_value(200), "bucket_maximal_size for proximity trees. default 200")
      
      ;
    
    //transfer command line to variable vm
    boost_po::variables_map vm;        
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm); 
    
    //pull back values into static class variables
    if (vm.count("help")) {std::cerr << desc << std::endl; exit(EXIT_FAILURE);}
    
    if(vm.count("knn_app"))
      knn_app=true;
    else
      knn_app=false;
    
    if (vm.count("Rdescriptor"))  
      Rdescriptor_files=true; 
    else
      Rdescriptor_files=false;
    
    if (vm.count("nn"))  
      nearest_neighbors=true; 
    else
      nearest_neighbors=false;

    if (vm.count("shuffle"))  
      shuffle=true; 
    else
      shuffle=false;


    if (vm.count("sequential"))  
      sequential=true; 
    else
      sequential=false;


    /*    if (vm.count("twopass"))  
      do_prune=true; 
    else
      do_prune=false;
    */

    if (vm.count("remove_global"))  
      removeGlobal=true; 
    else
      removeGlobal=false;

     if (vm.count("learn_global"))  
       knownroot=false; 
     else
       knownroot=true; 


    if (vm.count("switch"))  
      do_switch=true; 
    else
      do_switch=false;

    if (vm.count("ks_test"))  
      do_rp_ks=true; 
    else
      do_rp_ks=false;

    if (vm.count("alpha")){
      alpha = vm["alpha"].as<double>();
      rp_ks_alpha = vm["alpha"].as<double>(); 
      if((rp_ks_alpha<0)||(rp_ks_alpha>1)){
	cerr<<" Wrong alpha"<<endl;
	exit(1);
      }
    }else{
      rp_ks_alpha = 0.05;
      alpha = 0.05;
    }


    if (vm.count("prop_weight"))  
      proportional_weights=true; 
    else
      proportional_weights=false;

    
    

    if (vm.count("classify"))  
      cy_name = vm["classify"].as<std::string>(); 

    //if (vm.count("classify1"))  
    //  cy_name1 = vm["classify1"].as<std::string>(); 
    

    if (vm.count("constant_c"))  
      constant_c = vm["constant_c"].as<double>(); 
    else 
      constant_c = 0.0;

    if (vm.count("theta0"))  
      theta0 = vm["theta0"].as<double>(); 
    else 
      theta0 = -1.0;

    if (vm.count("randomize"))  
      randomize = true; 
    else 
      randomize = false;
    
    
    
    if (vm.count("maxnsamples"))  
      maxnsamples = vm["maxnsamples"].as<Point_cloud::size_type>(); 
    else 
      maxnsamples =  std::numeric_limits<Point_cloud::size_type>::max();

    
    if (vm.count("max_z_samples"))  
      max_z_samples = vm["max_z_samples"].as<Point_cloud::size_type>(); 
    else 
      max_z_samples =  std::numeric_limits<Point_cloud::size_type>::max();

    
    
    if (vm.count("allowed_error_diam"))  
      allowed_error_diam = vm["allowed_error_diam"].as<double>(); 
    else 
      allowed_error_diam = 0.0;


    //    if (vm.count("precision_digits"))  
    //     precision_bits = vm["precision_digits"].as<unsigned int>(); 
    // else 
    //  precision_bits = 64;


    if (vm.count("xml"))  
      xml_output=true; 
    else
      xml_output=false;

    if (vm.count("vmd"))  
      vmd_output=true; 
    else
      vmd_output=false;

    if (vm.count("kdtree"))  
      kd_tree = true; 
    else
      kd_tree = false;
    
    if (vm.count("expecgain"))  
      compute_expectedGain = true; 
    else
      compute_expectedGain = false;

    
    if (vm.count("makeGraph"))  
      makeGraph=true; 
    else
      makeGraph=false;

    
    if (vm.count("power"))  
      power = vm["power"].as<double>(); 
    else 
      power =  0.5;

    
    if (vm.count("makeProbGraph"))  
      makeProbGraph=true; 
    else
      makeProbGraph=false;

    if (vm.count("notUnifWeighting"))  
      unifWeighting=false; 
    else
      unifWeighting=true;

    
    
    
    if (vm.count("color_opt"))  
      color_optimized=true; 
    else
      color_optimized=false;


    if (vm.count("proj_dir"))  
      proj_dir = vm["proj_dir"].as<char>(); 
    else
      proj_dir = 'r';

    if (vm.count("split_size_threshold"))  
      split_size_threshold = vm["split_size_threshold"].as<unsigned int>(); 
    else
      split_size_threshold = 2;

    if (vm.count("max_k"))  
      maxK = vm["max_k"].as<unsigned int>(); 
    else
      maxK = 30;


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


    if (vm.count("delta")){
      
      delta = vm["delta"].as<double>(); 
      if((delta<0)||(delta>1)){
	cerr<<" Wrong delta"<<endl;
	exit(1);
      }
    }else 
      delta = 0;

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
    

    if (vm.count("startAt"))  
      startAt = vm["startAt"].as<double>(); 
    else 
      startAt =  0.0;


    twopass=vm.count("twopass"); 
    
    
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

    if (vm.count("filenamez")){  
      if_namez = vm["filenamez"].as<std::string>(); 
    }
    
    if (vm.count("filenameD")){  
      if_nameD = vm["filenameD"].as<std::string>(); 
    }

    
    if (vm.count("input_tree_fname"))  
      input_tree_fname = vm["input_tree_fname"].as<std::string>(); 
    

    if (vm.count("naturalHardClustering"))  
      hard_clustering_natural=true;
    else
      hard_clustering_natural=false;
    
    if(vm.count("window_size") && (!vm.count("filenameD"))){
      std::cerr << "Can't specify window_size without filenameD." << std::endl;
      exit(EXIT_FAILURE);
    }
      
    if(vm.count("window_size"))
      window_size = vm["window_size"].as<int>();

      
    if(vm.count("buffer_size"))
      buffer_size = vm["buffer_size"].as<int>();

    if(vm.count("bucket_maximal_size"))
      bucket_maximal_size = vm["bucket_maximal_size"].as<int>();
    
    
    if(vm.count("filenamez") && nperm>0){
      std::cerr << "Can't specify filenamez with permutations. Not implemented." << std::endl;
      exit(EXIT_FAILURE);
    }
    
    if(! (vm.count("filename0") || vm.count("filename_mixed") || vm.count("filenameD") || vm.count("input_tree_fname") )) {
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
  
  if(do_switch && !shuffle && !randomize){
    cout<<"###############################################################################"<<endl;
    cout<<"############### WARNING : SWITCHING WITHOUT SHUFFLING OR RANDOMIZING ##########"<<endl;
    cout<<"###############################################################################"<<endl;
  }
  
}

//================================================================================
// application
//================================================================================

#include "xml_serialization.h"
#include <CGAL/Kernel/interface_macros.h>

#include "CGAL/Cartesian.h"
#include "Prob_model.h"




#include "Pruning_criteria.h"

#include <RInside.h>                    // for the embedded R via RInside

//#include "RP_PFS.h"
//#include "PFS.h"


// ATTENTION: this will use the last gains
void Application_manager_blind::generate_output_expec_gain(string fname_base, bool rp, string header,bool nonseq, string graphFname, bool justVerticesFile) {
    //    std::string ofilename1 =(boost::filesystem::path(xml_path) /
//                           boost::filesystem::path( ss.str()+".a_posteriori_probs.csv" )).string();
    
  string prefix;
//   if(nonseq)
//     prefix="output_MUTINFO_";
//   else 
//     prefix="output_MDL_";
  

  std::string ofilename2 =(boost::filesystem::path(xml_path) /
                             boost::filesystem::path(  prefix + fname_base+".vertices" )).string();
                             
                             
    //feedback: expected gain in each location stored in 6th element of point tuple
    std::ofstream ofs2(ofilename2.c_str());



    //DO THIS FOR EACH SYMBOL: SHOWING ALL a posteriori probs GAINS :
    // ATTENTION: this will use the last gains recorded in 6th record of tuples
    for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++) {
        ofs2<<it->get<7>()<< " " << it->get<3>()<<" "<<it->get<6>()[0]<<endl; 
    }

    ofs2.close();
    
    if(!justVerticesFile){
    std::string ofilename1 =(boost::filesystem::path(xml_path) /
                             boost::filesystem::path(  prefix + fname_base+".expec_gains.csv" )).string();
    std::ofstream ofs(ofilename1.c_str());

    
    //this is for the first line in the expected gain file
    if(nonseq){
      ofs<<header<<mutinfo_res.nonseq_knn_perm_pvalue;
    }
    else if(rp) {
        if(do_switch)
            ofs<<"cts2_pvalue="<<res.cts2_pvalue_bound;
        else
            ofs<<"ctw2_pvalue_bound="<<res.ctw2_pvalue_bound
        <<", " <<"ctw2_perm_pvalue="<<res.ctw2_perm_pvalue<<", nperm="<<nperm ;
    } else {
        ofs<<header<<res.knn_switch_pvalue_bound;
    }

    ofs<<", theta0="<<res.theta0<<endl;
      
      
    //DO THIS FOR EACH SYMBOL: SHOWING ALL a posteriori probs GAINS :
    // ATTENTION: this will use the last gains recorded in 6th record of tuples
    for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++) {
        ofs <<it->get<0>()<< " " << it->get<3>()<<" "<<it->get<6>()[0]<<" "<<it->get<8>()<<endl;
    }
    ofs.close();
    }
    
    if(!graphFname.empty()){
      std::ofstream ofs3(graphFname.c_str());
      
      typename Point_cloud::K::Squared_distance_d sq_dist;
      for(typename Point_cloud::iterator p=pc.get_begin(); p!=pc.get_end(); p++)
        for(typename Point_cloud::iterator p2=p+1; p2!=pc.get_end(); p2++){
          ofs3 << p->get<7>() << " " << p2->get<7>() << " "
                << p->get<6>()[0] * p2->get<6>()[0] / std::pow(CGAL::sqrt(sq_dist(p->get<0>(),p2->get<0>())),power) << endl;
        }
        ofs3.close();
    }  

}


//get some info in resGtest and add the rest
void Application_manager_blind::generate_outputGTest(string fname_base){//, string typestr){
    
    boost::filesystem::path file0 = (!if_name_mixed.empty()? if_name_mixed:if_name0);
    boost::filesystem::path file1 = if_name1; 
    
    if(file0.is_relative())
      resGtest.file0 = boost::filesystem::canonical(boost::filesystem::current_path() / 
                           file0).string();
    else
      resGtest.file0 = file0.string();
                           
    if(file1.is_relative())
      resGtest.file1 = boost::filesystem::canonical(boost::filesystem::current_path() / 
                           file1).string();
    else
      resGtest.file1 = file1.string();
                               
    
    resGtest.size_0 =  pc.getCounts()[0];
    resGtest.size_1 =  pc.getCounts()[1];
    
//     resGtest.constant_c = constant_c;
//     resGtest.proj_dir = proj_dir;
//     resGtest.proportional_weights = proportional_weights;
    
    resGtest.rand_seed = rand_seed;
//     resGtest.rand_seed2 = rand_seed2;
    //resolution in linux for user/system times is 10000000ns=0.01s
    resGtest.cpu_time=timerMDL.format(2, "%t");
    
    //XML result
  
    std::string extension=".xml";
    
    std::ofstream ofs2((boost::filesystem::path(xml_path) /  boost::filesystem::path( string("res_MDL_GTEST")+fname_base/*+typestr*/+extension)).string().c_str());
    boost::archive::xml_oarchive xml(ofs2);
    xml << boost::serialization::make_nvp("MDL_GTEST_RESULT",resGtest);
  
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

//get some info in resPerm and add the rest
void Application_manager_blind::generate_outputPermTest(string fname_base){//, string typestr){
    
    boost::filesystem::path file0 = (!if_name_mixed.empty()? if_name_mixed:if_name0);
    boost::filesystem::path file1 = if_name1; 
    
    if(file0.is_relative())
      resPerm.file0 = boost::filesystem::canonical(boost::filesystem::current_path() / 
                           file0).string();
    else
      resPerm.file0 = file0.string();
                           
    if(file1.is_relative())
      resPerm.file1 = boost::filesystem::canonical(boost::filesystem::current_path() / 
                           file1).string();
    else
      resPerm.file1 = file1.string();
                               
    
    resPerm.size_0 =  pc.getCounts()[0];
    resPerm.size_1 =  pc.getCounts()[1];
    
//     resGtest.constant_c = constant_c;
//     resGtest.proj_dir = proj_dir;
//     resGtest.proportional_weights = proportional_weights;
    
    resPerm.max_iter = iter_max;
    resPerm.split_size_threshold = split_size_threshold;
    resPerm.rand_seed = rand_seed;
    resPerm.rand_seed2 = rand_seed2;
    resPerm.nperm = nperm;

    //resolution in linux for user/system times is 10000000ns=0.01s
    resPerm.cpu_time=timerMDL.format(2, "%t");
    
    //XML result
  
    std::string extension=".xml";
    
    std::ofstream ofs2((boost::filesystem::path(xml_path) /  boost::filesystem::path( string("res_MDL_PERMTEST")+fname_base/*+typestr*/+extension)).string().c_str());
    boost::archive::xml_oarchive xml(ofs2);
    xml << boost::serialization::make_nvp("MDL_PERMTEST_RESULT",resPerm);
  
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

//get some info in res and add the rest
void Application_manager_blind::generate_output(string fname_base, bool rp){//, string typestr){
    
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
    
    res.constant_c = constant_c;
    res.proj_dir = proj_dir;
    res.proportional_weights = proportional_weights;
    
    res.rand_seed = rand_seed;
    res.rand_seed2 = rand_seed2;
    //resolution in linux for user/system times is 10000000ns=0.01s
    res.cpu_time=timerMDL.format(2, "%t");
    
    //XML result
  
    std::string extension=".xml";
    
    std::ofstream ofs2((boost::filesystem::path(xml_path) /  boost::filesystem::path( string("res_MDL_")+fname_base/*+typestr*/+extension)).string().c_str());
    boost::archive::xml_oarchive xml(ofs2);
    xml << boost::serialization::make_nvp("MDL_RESULT",res);
  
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


void Application_manager_blind::generate_mutinfo_output(string fname_base){//, string typestr){
    
    boost::filesystem::path file0 = (!if_name_mixed.empty()? if_name_mixed:if_name0);
    boost::filesystem::path file1 = if_name1; 
    
    if(file0.is_relative())
      mutinfo_res.file0 = boost::filesystem::canonical(boost::filesystem::current_path() / 
                           file0).string();
    else
      mutinfo_res.file0 = file0.string();
                           
    if(file1.is_relative())
      mutinfo_res.file1 = boost::filesystem::canonical(boost::filesystem::current_path() / 
                           file1).string();
    else
      mutinfo_res.file1 = file1.string();
                               
    
    mutinfo_res.size_0 =  pc.getCounts()[0];
    mutinfo_res.size_1 =  pc.getCounts()[1];

    mutinfo_res.proportional_weights = proportional_weights;
    mutinfo_res.rand_seed = rand_seed;
    mutinfo_res.rand_seed2 = rand_seed2;
    //resolution in linux for user/system times is 10000000ns=0.01s
    //mutinfo_res.cpu_time=timerMDL.format(2, "%t");
    
    //XML result
  
    std::string extension=".xml";
    
    std::ofstream ofs2((boost::filesystem::path(xml_path) /  boost::filesystem::path( string("res_MUTINFO_")+fname_base/*+typestr*/+extension)).string().c_str());
    boost::archive::xml_oarchive xml(ofs2);
    xml << boost::serialization::make_nvp("MUTINFO_PERM_RESULT",mutinfo_res);
  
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
void Application_manager_blind::twopass_application_perm(){
#define RP
#ifdef RP
  //FIRST SPLIT AT UNIFORM POINT
  typedef T_RPMAX_splitter_functor<Point_cloud_slice> SplitType;
#else
  std::cout<<"USING KD TREES"<<std::endl;
  //be careful : KD can yield different results on the same data, if ties are present (and things are scrambled by a previous tree)
  typedef T_KD_splitter_functor<Point_cloud_slice> SplitType;
#endif  
  
  typedef T_Pruning_seqcodelength_functor<Point_cloud_slice,SplitType> Pruning_criterion;

  typedef RPTree_traits_level0<SplitType, Pruning_criterion > TreeTraits;
  typedef T_RPTree<TreeTraits> RPTree;
  
    //****************simple VERSION
#ifdef RP
  //CGAL::Random rng(rand_seed);
  //for(int i=0;i<10;i++)
  //  cout<<"i: "<<i<<" - "<<rng.uniform_real<double>()<<endl;
  //CGAL::Random_points_on_sphere_d<typename Point_cloud::Point_d> random_unit_vec_gen(pc.get_dim(),1,rng);
  //for(int i=0;i<10;i++)
  //  cout<<"i: "<<i<<" - "<<*random_unit_vec_gen++<<endl;


  SplitType::init_random_vec_gen(pc.get_dim(),rand_seed); 
  if(delta>0){
    RPTree::init_random_and_dim(pc.get_dim(), rand_seed);

    cout<<"Allowed error for diameter estimation:"<<allowed_error_diam<<endl;
    RPTree::set_allowed_error_diam(allowed_error_diam);
   }

#endif


  std::string fname0,fname1;
  if(!if_name_mixed.empty()){
    fname0 = boost::filesystem::path(if_name_mixed).filename().string();
  }else{
    fname0 = boost::filesystem::path(if_name0).filename().string();
    fname1 = boost::filesystem::path(if_name1).filename().string();
  }

  stringstream ss;//create a stringstream for the base name
  ss<< fname0+"_"+fname1+ "_J" 
    << iter_max ;//<< "_delta"<< delta ;

  std::string persistencefilename   = (makeProbGraph? (boost::filesystem::path(xml_path) / 
                             boost::filesystem::path( ss.str()+".persistence.csv" )).string() : "");

 std::string pvalfilename   = (boost::filesystem::path(xml_path) / 
                             boost::filesystem::path( ss.str()+".pvalues" )).string() ;

  
  T_CTW2<RPTree> ctw2;
  
  ctw2.train_and_prune_perm(resPerm,pc,split_size_threshold,iter_max,nperm, rand_seed2,delta,persistencefilename);

  std::string ofilename1 =(boost::filesystem::path(xml_path) /
                             boost::filesystem::path(  ss.str()+".avg_gains.csv" )).string();

          
   std::ofstream ofs(ofilename1.c_str());                         
                             
    std::string ofilename2 =(boost::filesystem::path(xml_path) /
                             boost::filesystem::path(  ss.str()+".vertices" )).string();

    std::ofstream ofs2(ofilename2.c_str());

    for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++) {
        ofs <<it->get<0>()<< " " << it->get<3>()<<" "<<it->get<6>()[0]<<" "<<-1<<endl;
        ofs2<<it->get<7>()<< " " << it->get<3>()<<" "<<it->get<6>()[0]<<endl; 
    }

    generate_outputPermTest(ss.str());
  
}


void Application_manager_blind::twopass_application(){
#define RP
#ifdef RP
  //FIRST SPLIT AT UNIFORM POINT
  typedef T_RPMAX_splitter_functor<Point_cloud_slice> SplitType;
#else
  std::cout<<"USING KD TREES"<<std::endl;
  //be careful : KD can yield different results on the same data, if ties are present (and things are scrambled by a previous tree)
  typedef T_KD_splitter_functor<Point_cloud_slice> SplitType;
#endif  
  
  typedef T_Pruning_seqcodelength_functor<Point_cloud_slice,SplitType> Pruning_criterion;

  typedef RPTree_traits_level0<SplitType, Pruning_criterion > TreeTraits;
  typedef T_RPTree<TreeTraits> RPTree;
  
    //****************simple VERSION
#ifdef RP
  //CGAL::Random rng(rand_seed);
  //for(int i=0;i<10;i++)
  //  cout<<"i: "<<i<<" - "<<rng.uniform_real<double>()<<endl;
  //CGAL::Random_points_on_sphere_d<typename Point_cloud::Point_d> random_unit_vec_gen(pc.get_dim(),1,rng);
  //for(int i=0;i<10;i++)
  //  cout<<"i: "<<i<<" - "<<*random_unit_vec_gen++<<endl;


  SplitType::init_random_vec_gen(pc.get_dim(),rand_seed); 
  if(delta>0){
    RPTree::init_random_and_dim(pc.get_dim(), rand_seed);

    cout<<"Allowed error for diameter estimation:"<<allowed_error_diam<<endl;
    RPTree::set_allowed_error_diam(allowed_error_diam);
   }

#endif


  std::string fname0,fname1;
  if(!if_name_mixed.empty()){
    fname0 = boost::filesystem::path(if_name_mixed).filename().string();
  }else{
    fname0 = boost::filesystem::path(if_name0).filename().string();
    fname1 = boost::filesystem::path(if_name1).filename().string();
  }

  stringstream ss;//create a stringstream for the base name
  ss<< fname0+"_"+fname1+ "_J" 
    << iter_max ;//<< "_delta"<< delta ;

  std::string persistencefilename   = (makeProbGraph? (boost::filesystem::path(xml_path) / 
                             boost::filesystem::path( ss.str()+".persistence.csv" )).string() : "");

 std::string pvalfilename   = (boost::filesystem::path(xml_path) / 
                             boost::filesystem::path( ss.str()+".pvalues" )).string() ;

  
  T_CTW2<RPTree> ctw2;
  
  //ctw2.train_and_prune_nohyper(res,pc,split_size_threshold,iter_max,delta,compute_expectedGain,persistencefilename,pvalfilename);
  ctw2.train_and_prune(resGtest,pc,split_size_threshold,iter_max,delta,persistencefilename,pvalfilename);

  std::string ofilename1 =(boost::filesystem::path(xml_path) /
                             boost::filesystem::path(  ss.str()+".avg_gains.csv" )).string();

          
   std::ofstream ofs(ofilename1.c_str());                         
                             
    std::string ofilename2 =(boost::filesystem::path(xml_path) /
                             boost::filesystem::path(  ss.str()+".vertices" )).string();

    std::ofstream ofs2(ofilename2.c_str());

    for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++) {
        ofs <<it->get<0>()<< " " << it->get<3>()<<" "<<it->get<6>()[0]<<" "<<-1<<endl;
        ofs2<<it->get<7>()<< " " << it->get<3>()<<" "<<it->get<6>()[0]<<endl; 
    }

    //generate_output(ss.str());
    generate_outputGTest(ss.str());
  
}
#endif



void Application_manager_blind::CTW_regressor_application(){
  //This is needed just to define Cut_geometry

//#define FIRSTUNIF
#define RP
  
#ifdef FIRSTUNIF
    //FIRST SPLIT AT UNIFORM POINT
  cout<<"using T_RPMAX_splitter_functor"<<endl;
  typedef T_RPMAX_splitter_functor<Point_cloud_slice> SplitType;
  
#elif defined(RP)

  typedef T_RP_splitter_functor<Point_cloud_slice> SplitType;
#else
  std::cout<<"USING KD TREES"<<std::endl;
  //be careful : KD can yield different results on the same data, if ties are present (and things are scrambled by a previous tree)
  typedef T_KD_splitter_functor<Point_cloud_slice> SplitType;
#endif  
  
  typedef T_Pruning_seqcodelength_functor<Point_cloud_slice,SplitType> Pruning_criterion;

  typedef RPTree_traits_level0<SplitType, Pruning_criterion > TreeTraits;
  typedef T_RPTree<TreeTraits> RPTree;
  //typedef typename Pruning_criterion::Representative Representative;
  //typedef Point_cloud::size_type size_type;
  //typedef vector<size_type> CountVec; 
  //typedef Point_cloud::FT FT;
  typedef typename RPTree::WP WP;

#ifdef FIRSTUNIF
  SplitType::init_random_vec_gen(pc.get_dim(),rand_seed);
#elif defined(RP)
  //****************simple VERSION
  CGAL::Random rng(rand_seed);
  //for(int i=0;i<10;i++)
  //  cout<<"i: "<<i<<" - "<<rng.uniform_real<double>()<<endl;
  //CGAL::Random_points_on_sphere_d<typename Point_cloud::Point_d> random_unit_vec_gen(pc.get_dim(),1,rng);
  //for(int i=0;i<10;i++)
  //  cout<<"i: "<<i<<" - "<<*random_unit_vec_gen++<<endl;


  SplitType::init_random_vec_gen(pc.get_dim(),rng); //rng is passed by ref
  SplitType::set_constant_c(constant_c);
  SplitType::set_proj_dir(proj_dir);
#endif
  //****************KPOTUFE VERSION
  RPTree::init_random_and_dim(pc.get_dim(), rand_seed);

  cout<<"Allowed error for diameter estimation:"<<allowed_error_diam<<endl;
  RPTree::set_allowed_error_diam(allowed_error_diam);

  //in case mpreal is used (see Instantiations.h)
  // Setup default precision for all subsequent computations
  //mpreal::set_default_prec(precision_bits);
  
  cout<<"delta(if >0 :kpotufe's tree): "<<delta<<endl;


  T_CTW2<RPTree> ctw2;
  //vector<WP> shufflesProbs;
  //  bool do_switch=true; //do context tree switching in addition to CTW, CTW is used for permutation but CTS is returned by the functor
  //double perm_pvalue=-1;
  //double ctw2_pvalue=-1;
  //double cts2_pvalue=-1;
  //double ctw2_cost=-1;
  //double cts2_cost=-1;
  //double uncond_cost=-1;
  //unsigned rp_ks_accepted_hypothesis=999;
  T_CTW2<RPTree>::ordered_list rp_ks_pvalues_list;
  //T_CTW2<RPTree>::PosteriorType posterior_model;

  
  std::string fname0,fname1;
  if(!if_name_mixed.empty()){
    fname0 = boost::filesystem::path(if_name_mixed).filename().string();
  }else{
    fname0 = boost::filesystem::path(if_name0).filename().string();
    fname1 = boost::filesystem::path(if_name1).filename().string();
  }

  stringstream ss;//create a stringstream for the base name
  ss<< fname0+"_"+fname1+ "_J" 
    << iter_max << "_delta"<< delta << (removeGlobal?"_remG":"") << (knownroot?"_knownR":"");
  
  string typestr=".RPT";
  
  

    std::string persistencefilename   = (makeProbGraph? (boost::filesystem::path(xml_path) / 
                             boost::filesystem::path( ss.str()+".persistence.csv" )).string() : "");
     
    
    std::string graphfilename = (makeGraph? (boost::filesystem::path(xml_path) / 
                             boost::filesystem::path( ss.str()+".graph.csv" )).string() : "");

  
  if(!sequential){
  //if(true){
    
    
    //let's start the timer, point cloud loading doesn't count
    timerMDL.start();
    
    //KLUDGE: pcz should not be used for this, but it is a simple way to bypass  random multiplexer for permutations
//     if(nperm>0){
//       //pcz.set_P0Dist_as_ML();
//       ctw2.train_and_stattest(res,pc,nperm, rand_seed2, 
//                                   do_switch, do_rp_ks,rp_ks_alpha,removeGlobal, knownroot, 
//                             compute_expectedGain, persistencefilename,unifWeighting,delta);
//     }else
      ctw2.train_and_stattest(res,pc,iter_max, split_size_threshold,nperm, rand_seed2,do_switch, 
                              do_rp_ks,rp_ks_alpha,removeGlobal, knownroot, compute_expectedGain, 
                              persistencefilename,unifWeighting,delta);
 
      timerMDL.stop();
    
    

    
    if(compute_expectedGain)
      generate_output_expec_gain(ss.str(),true, "", false, graphfilename,false);

    //generate_output(ss.str());//,typestr);
  }

  
  if(sequential){
    
    //build trees from unlabeled data
    ctw2.buildTrees(res,pcz,iter_max,delta,split_size_threshold);

    
    std::string ofilename1 =(boost::filesystem::path(xml_path) / 
			     boost::filesystem::path( ss.str()+".seq_gains" )).string();

    std::string ofilename2 =(boost::filesystem::path(xml_path) /  
			     boost::filesystem::path( ss.str()+".seq_probs" )).string();
    
    //let's start the timer, point cloud loading doesn't count
    timerMDL.start();
                         
    ctw2.seqCT_2(false,pc,removeGlobal, knownroot, 
		 0, rand_seed2, alpha, res, ofilename1 + "_CTW2.csv" , ofilename2 + "_CTW2.csv");

    if(do_switch)
      ctw2.seqCT_2(true,pc,removeGlobal, knownroot, 
                  0, rand_seed2, alpha, res, ofilename1 + "_CTS2.csv" , ofilename2 + "_CTS2.csv");

    timerMDL.stop();
    
    
  }  
  
  
  
  //ss << (do_switch?"_CTS2":"_CTW2") ;
  

  generate_output(ss.str());//,typestr);

  
  if(!sequential && do_switch && (pclassify.get_size()>0)){
      std::string extension=".txt";
      
      std::string cyname = boost::filesystem::path(cy_name).filename().string();
      
      std::string name((boost::filesystem::path(xml_path) /  boost::filesystem::path( "res_CTS2_classify_"+cyname+"_trained_with_"+fname0+"_"+fname1+typestr+extension)).string());
      cout<<name<<endl;
      std::ofstream ofsclass(name.c_str());

      cout<<"USING CTS2_MIXTURE for classification"<<endl;
      ctw2.classify_CTS2(pclassify, ofsclass);
      //cout<<"USING CTS2_MAP for classification"<<endl;
      //ctw2.classify_CTS2_MAP(pclassify, ofsclass);
      //cout<<"classif_error_CTS2: "<<classif_error<<endl;
  }
  

  

  //this is for generating an xml representation of the tree
  if(xml_output){
      WP MAPTreeWeight;
    //int index;
    //T_CTW2<RPTree>::TreeWeight_type & MAPtw= ctw2.getCTS_MAP_Tree(index);
    int index=0;
    T_CTW2<RPTree>::TreeWeight_type & tw= ctw2.get_Tree(index);
        

    // create and open a character archive for output
    std::string extension=".xml";
    
    stringstream amb_dim;//create a stringstream
    amb_dim << pc.get_dim() ;//add number to the stream
    
    std::ofstream ofs((boost::filesystem::path(xml_path) /  boost::filesystem::path( "RPTREE_"+fname0+"_"+fname1+typestr+"_D"+amb_dim.str() +"_"+extension)).string().c_str());
    
    //std::ofstream ofs((fname0+fname1+typestr+extension).c_str());
    boost::archive::xml_oarchive xml(ofs);
    //    double posterior_weight_CTS=MAPtw.posterior_weight[CTS].getWeightProb();
    //    xml << boost::serialization::make_nvp("TREE_posterior_CTS",posterior_weight_CTS);
    //    xml << boost::serialization::make_nvp("TREE_index",index);
    //    xml << boost::serialization::make_nvp("TREE",MAPtw.tree);

    double posterior_weight_CTW=tw.posterior_weight[CTW].getWeightProb();
    xml << boost::serialization::make_nvp("TREE_posterior_CTW",posterior_weight_CTW);
    xml << boost::serialization::make_nvp("TREE_index",index);
    xml << boost::serialization::make_nvp("TREE",tw.tree);
    
  }

}



template <class Kernel, class Pair>
struct Distance
{
public:
  typedef typename Kernel::FT     FT;
  typedef Pair Point;
  typedef FT         ElementType;
  typedef FT         ResultType;
private:
  static typename Kernel::Squared_distance_d s_dist; //it's a functor, then I need an instance object
public:
  inline FT operator()(const Pair& p, const Pair& q)const{return s_dist(*p.first, *q.first);}
//   template <class U, class V>
//   inline ResultType accum_dist(const U& a, const V& b, std::size_t)const
//   {
//     return (a-b)*(a-b);
//   }
//   template <class Iterator1, class Iterator2>
//   inline ResultType operator()(Iterator1 a, Iterator2 b, std::size_t size, ResultType worst_dist = -1)const
//   {
//     ResultType res = 0;
//     for(unsigned i = 0; i < size; i++, a++, b++)
//       res += this->accum_dist(*a, *b, size);
//     return res;
//   }
};

template <class Kernel, class Pair>
typename Kernel::Squared_distance_d  Distance<Kernel, Pair>::s_dist;

template <class Pair>
struct Is_lower_point
{
  bool operator()(const Pair& p, const Pair& q)
  {
    for(unsigned i = 0; i < p.first->dimension(); i++)
      if((*p.first)[i] < (*q.first)[i])
        return true;
      else if((*p.first)[i] > (*q.first)[i])
        return false;
    return false;
  }
};

#if 0
#include "SBL/CADS/ANN_FLANN_wrapper.hpp"

template <class Pair>
struct Get_point
{
  flann::Matrix<double> operator()(const Pair& p)const
  {
    flann::Matrix<double> M(new double[p.first->dimension()], 1, p.first->dimension());
    for(unsigned i = 0; i < p.first->dimension(); i++)
      M[0][i] = (*p.first)[i];
    return M;
  }
  template <class InputIterator>
  flann::Matrix<double> operator()(InputIterator begin, InputIterator end)const
  {
    unsigned n = std::distance(begin, end);
    flann::Matrix<double> M(new double[n*begin->first->dimension()], n, begin->first->dimension());

    unsigned i = 0;
    for(InputIterator it = begin; it != end; it++, i++)
      for(unsigned j = 0; j < it->first->dimension(); j++)
        M[i][j] = (*it->first)[j];
    return M;
  }
};

#endif

template <class Point_d, class Sym_Type>
struct T_Pair{
  const Point_d* first;
  const Sym_Type* second;
  typedef const Point_d first_type_noptr;
  typedef const Point_d* first_type_ptr;
  typedef const Sym_Type second_type_noptr;
  T_Pair(const Point_d* f,const Sym_Type* s):first(f),second(s){}
  T_Pair():first(NULL),second(NULL){}
};


#include "KNN_PFS.h"
#include "LabeledKNN.h" 
#include "SBL/CADS/ANN_metric_space_proximity_tree.hpp"
#include "SBL/CADS/ANN_meta.hpp"

//#include "R_PFS.h"


using namespace SBL;

template <class SizeType>
class K_power_of_N{
  static double power;
public:
  static void setPower(double _power){power=_power;}
  
  SizeType operator()(SizeType n){
    return std::max(floor(pow(n,power)),1.0);
  }
  
  static std::string toString(){
    std::ostringstream s;
    s << power;
    return std::string("max_floor_n^")+s.str()+"_1";
  }
  
};

template <class SizeType>
double K_power_of_N<SizeType>::power;   

template <class SizeType>
class K_C_power_of_log_of_N{
  static double power;
  static double c;
public:
  static void setPower(double _power){power=_power;}
  
  static void setConst(double _const){c=_const;}

  SizeType operator()(SizeType n){
    SizeType ret = ceil(pow(log(n),power));
    if(ret==0)
      return 1;
    else
      return ret;
  }
  
  static std::string toString(){
    std::ostringstream s;
    s << c << "_ceil_log_n^" << power;
    return s.str();
  }
  
};

template <class SizeType>
double K_C_power_of_log_of_N<SizeType>::power;   

template <class SizeType>
double K_C_power_of_log_of_N<SizeType>::c;   

double no_hypercompression_pvalue(Point_cloud::WP p0_prob,Point_cloud::WP cond_prob ){
  return std::min((p0_prob/cond_prob).getWeightProb(),1.0);
}

void Application_manager_blind::knn_application() {
    cout<<"Starting KNN application"<<endl;
  
    typedef Point_cloud::WP WP;
    typedef Point_cloud::Point_d Point_d;
    typedef Point_cloud::CountVec CountVec;
    typedef Point_cloud::Sym_Type Sym_type;
    typedef Point_cloud::P0Dist_T P0Dist_T;
    typedef Point_cloud::size_type size_type;
    typedef T_Pair<Point_d,Sym_type> Pair;
    
    typedef K_power_of_N<size_type> Kofn; 
    Kofn::setPower(1.0/3.0);
    Kofn k_of_n;

    res.knn_k_of_n = Kofn::toString();
    cout<<k_of_n.toString()<<endl;
    
    typedef CADS::T_ANN_metric_space_proximity_tree<Distance<Kernel_d, Pair> >    ANN_proximity_tree;
    //typedef CADS::T_ANN_FLANN_wrapper<Distance<Kernel_d, Pair>, Get_point<Pair> >       KNN;
    typedef CADS::T_ANN_meta<ANN_proximity_tree, Is_lower_point<Pair> > KNN;
    int nTrees=iter_max;
    //ANN_proximity_tree::set_bucket_maximal_size(k_of_n(pc.get_size())+1);
    //int nTrees=100;
    ANN_proximity_tree::set_bucket_maximal_size(bucket_maximal_size);
    stringstream ss2;
    ss2<<"ANN_proximity_tree nTrees=" << nTrees << " bucket_maximal_size=" << ANN_proximity_tree::get_bucket_maximal_size();
    res.knn_parameters =  ss2.str();
    
    cout<<"random seed for proximity trees: "<<rand_seed2<<endl;
    ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);

    cout<<"ANN parameters (proximity trees): "<<res.knn_parameters<<endl;

    KNN knn(nTrees);
    
    typedef LabeledKNN<CountVec, KNN> LKNN;
    
    LKNN lknn(knn);

    
    Sym_type alphaCard = pc.get_number_of_pops();
    
    Constant_PFS<Sym_type, Point_d, WP, P0Dist_T,Point_cloud::sym_type_iterator, Point_cloud::point_d_iterator > const_pfs(pc.get_P0Dist(),alphaCard);

    //lambda=WP(1.0) <=> just ML estimation
    KNN_PFS<LKNN, Sym_type, Point_d, WP, Kofn,Point_cloud::sym_type_iterator, Point_cloud::point_d_iterator,Point_cloud::P0Dist_T> 
      knn_pfs(lknn,alphaCard,WP(1.0),const_pfs,k_of_n);
    
    
    
    knn_pfs.processAll(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
    
    if(pc.get_number_of_pops()!=2){
      cerr<<"number of pops must be 2"<<endl;
      exit(1);
    }
      
    boost::progress_display show_progress(pc.get_end() - pc.get_begin());

    for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++){
      WP knn_prob = knn_pfs.predict(it->template get<1>(),it->template get<0>());
      WP p0_prob = const_pfs.predict(it->template get<1>(),it->template get<0>());
      //expect_gain: jensen-shannon estimation
      double expec_gain=0;
      if(knn_prob.getWeightProb()>0)
        expec_gain+= knn_prob.getWeightProb() * (log2(knn_prob.getWeightProb()) -log2(p0_prob.getWeightProb()));
      if(1-knn_prob.getWeightProb()>0)
        expec_gain+= (1-knn_prob.getWeightProb()) * (log2(1-knn_prob.getWeightProb()) - log2(1-p0_prob.getWeightProb()));
      it->template get<6>().resize(1,expec_gain);
      double pcond0 = (it->template get<1>()==0?knn_prob.getWeightProb():1-knn_prob.getWeightProb()) ; //prob given by knn to symbol 0
      it->template get<8>()=pcond0;
      ++show_progress;
    }
 
    res.max_iter=iter_max;//NUMBER OF TREES USED FOR PROXIMITY TREES
    
    std::string fname0,fname1;
    if(!if_name_mixed.empty()){
      fname0 = boost::filesystem::path(if_name_mixed).filename().string();
    }else{
      fname0 = boost::filesystem::path(if_name0).filename().string();
      fname1 = boost::filesystem::path(if_name1).filename().string();
    }
    
    stringstream file_base;
    file_base  << fname0+"_"+fname1 + "_";
 
    generate_output(file_base.str(), false);
    generate_output_expec_gain(file_base.str() +  "KNN_NONSEQ",false, "", true,"",true);
 
}

#if 0
void Application_manager_blind::switching_application() {
    typedef Point_cloud::WP WP;
    typedef Point_cloud::Point_d Point_d;
    typedef Point_cloud::CountVec CountVec;
    typedef Point_cloud::Sym_Type Sym_type;
    typedef Point_cloud::P0Dist_T P0Dist_T;
    typedef Point_cloud::size_type size_type;
        
    //typedef std::pair<const Point_d*,Sym_type> Pair;
    typedef T_Pair<Point_d,Sym_type> Pair;

    timerKNNSWS.start();


    //typedef K_power_of_N<size_type> Kofn; 
    //Kofn::setPower(2.0/3.0);
    typedef K_C_power_of_log_of_N<size_type> Kofn; 
    Kofn::setPower(2.0);
    Kofn::setConst(4);
    Kofn k_of_n;
    
    res.knn_k_of_n = Kofn::toString();

    cout<<k_of_n.toString()<<endl;
    //exit(0);

    
    typedef CADS::T_ANN_metric_space_proximity_tree<Distance<Kernel_d, Pair> >    ANN_proximity_tree;
    //typedef CADS::T_ANN_FLANN_wrapper<Distance<Kernel_d, Pair>, Get_point<Pair> >       KNN;
    typedef CADS::T_ANN_meta<ANN_proximity_tree, Is_lower_point<Pair> > KNN;
    int nTrees=iter_max;
    ANN_proximity_tree::set_bucket_maximal_size(k_of_n(pc.get_size())+1);
    //int nTrees=100;
    //ANN_proximity_tree::set_bucket_maximal_size(200);
    stringstream ss2;
    ss2<<"ANN_proximity_tree nTrees=" << nTrees << " bucket_maximal_size=" << ANN_proximity_tree::get_bucket_maximal_size();
    res.knn_parameters =  ss2.str();
    
    cout<<"ANN parameters (proximity trees): "<<res.knn_parameters<<endl;

    KNN knn(nTrees);
    //KNN knn;
    
    typedef LabeledKNN<CountVec, KNN> LKNN;
    


    LKNN lknn(knn);

    
    
    Sym_type alphaCard = pc.get_number_of_pops();
    
    KNN_PFS<LKNN, Sym_type, Point_d, WP, Kofn> knn_pfs(lknn,alphaCard);

//    R_PFS< Sym_type, Point_d, WP> lda_pfs(alphaCard,"lda",pc.get_dim(), pc.get_size());
    
    Constant_PFS<Sym_type, Point_d, WP, P0Dist_T> const_pfs(pc.get_P0Dist(),alphaCard);

    
    vector<PFS<Sym_type, Point_d, WP>* > all_experts; //vector of pointers, but experts are cloned anyway when inserted
    vector<PFS<Sym_type, Point_d, WP>* > experts_for_mixture;

    all_experts.push_back(&knn_pfs);
    all_experts.push_back(&const_pfs);
    experts_for_mixture.push_back(&knn_pfs);
    experts_for_mixture.push_back(&const_pfs);
  
    BMA < Sym_type, Point_d, WP> bma_pfs(experts_for_mixture.begin(),experts_for_mixture.end(), alphaCard);
    SwitchDefault< Sym_type, Point_d, WP > sws_pfs(experts_for_mixture.begin(),experts_for_mixture.end(), alphaCard);

    ////if we use a randomized knn, it can happen that gain(bma)<gain(knn_pfs)-1
    ////since the experts are cloned, the random sequence will be different for the "same" expert
    
    
    all_experts.push_back(&bma_pfs);
    all_experts.push_back(&sws_pfs);

    WP sws_prob,bma_prob,knn_prob,lda_prob;
    size_type  startIndx= startAt*pc.get_size();
    if(startIndx==0){
      
//      lda_prob = lda_pfs.predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
       
      
      cout<<"random seed for sws_pfs proximity trees: "<<rand_seed2<<endl;
      ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
      sws_prob = sws_pfs.predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );

      
      cout<<"random seed for bma_pfs proximity trees: "<<rand_seed2<<endl;
      ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
      bma_prob = bma_pfs.predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
      
      cout<<"random seed for knn_pfs proximity trees: "<<rand_seed2<<endl;
      ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
      knn_prob = knn_pfs.predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
    }else{
      
      cout<<"STARTING AT "<<startIndx<<endl;
      cout<<"random seed for sws_pfs proximity trees: "<<rand_seed2<<endl;
      ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
      sws_prob = sws_pfs.process_then_predict_and_process(startIndx,pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d(),const_pfs );

      
      cout<<"random seed for bma_pfs proximity trees: "<<rand_seed2<<endl;
      ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
      bma_prob = bma_pfs.process_then_predict_and_process(startIndx,pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d(),const_pfs );
      
      cout<<"random seed for knn_pfs proximity trees: "<<rand_seed2<<endl;
      ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
      knn_prob = knn_pfs.process_then_predict_and_process(startIndx,pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d(),const_pfs );
      
    }

    WP p0_prob = const_pfs.predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );

    //USE CACHE: knn_pfs trained it 
    LKNN::use_cache = true;
    
    double knn_perm_pvalue=999;
/*    if(nperm>0){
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

    res.unconditional_cost = -log2(p0_prob);
    res.knn_switch_conditional_cost = -log2(sws_prob);
    res.knn_switch_pvalue_bound = no_hypercompression_pvalue(p0_prob,sws_prob);
 
    res.max_iter=iter_max;//NUMBER OF TREES USED FOR PROXIMITY TREES

    res.startIndx=startIndx;
    
    res.knn_bma_conditional_cost = -log2(bma_prob);
    res.knn_bma_pvalue_bound = no_hypercompression_pvalue(p0_prob,bma_prob);


    res.knn_conditional_cost = -log2(knn_prob);
    res.knn_pvalue_bound = no_hypercompression_pvalue(p0_prob,knn_prob);

    res.knn_perm_pvalue = knn_perm_pvalue;
  

    double cum_gain_sws=log2(sws_prob)-log2(p0_prob);
    double cum_gain_bma=log2(bma_prob)-log2(p0_prob);
    double cum_gain_knn=log2(knn_prob)-log2(p0_prob);

   
    cout<<"cum_gain_knn: "<<cum_gain_knn<<endl;
    cout<<"cum_gain_bma: "<<cum_gain_bma<<endl;
    cout<<"cum_gain_sws: "<<cum_gain_sws<<endl;
    

    std::string fname0,fname1;
    if(!if_name_mixed.empty()){
      fname0 = boost::filesystem::path(if_name_mixed).filename().string();
    }else{
      fname0 = boost::filesystem::path(if_name0).filename().string();
      fname1 = boost::filesystem::path(if_name1).filename().string();
    }

    
    stringstream ss;//create a stringstream for the base name
    ss<< fname0+"_"+fname1+ "_SEQ_SWITCH_KNN_proximityTree" ;
 
    timerKNNSWS.stop();
    
    res.cpu_time = timerKNNSWS.format(2, "%t");

    
    generate_output(ss.str(), false);
    

    
    //vector<WP::FT_Type> out_expec_gain(pc.get_size());

    
//////////////////////// THIS IS NOT COMPATIBLE WITH CACHED STRUCTURE SINCE here we are querying each point twice (once per symbol)
// 
//     if(compute_expectedGain){
//       sws_pfs.compute_expectedGain(const_pfs,pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(),
//                                  pc.get_end_point_d(), pc.get_begin_gain(), pc.get_end_gain());
//     
//       generate_output_expec_gain(fname0+"_"+fname1+ "_KNN_SW",false, "switch(theta0+knn)_pvalue=");
// 
//       bma_pfs.compute_expectedGain(const_pfs,pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(),
//                                  pc.get_end_point_d(), pc.get_begin_gain(), pc.get_end_gain());
//     
//       generate_output_expec_gain(fname0+"_"+fname1+ "_KNN_BMA",false, "bma(theta0+knn)_pvalue=");
// 
// 
//       knn_pfs.compute_expectedGain(const_pfs,pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(),
//                                   pc.get_end_point_d(), pc.get_begin_gain(), pc.get_end_gain());
//       
//       generate_output_expec_gain(fname0+"_"+fname1+ "_KNN",false, "knn_pvalue=");
//     }
////////////////////////
    
}


void Application_manager_blind::nonSeqMutInfo_application() {
    typedef Point_cloud::WP WP;
    typedef Point_cloud::FT FT;

    typedef Point_cloud::Point_d Point_d;
    typedef Point_cloud::CountVec CountVec;
    typedef Point_cloud::Sym_Type Sym_type;
    typedef Point_cloud::P0Dist_T P0Dist_T;
    typedef Point_cloud::size_type size_type;
        
    //typedef std::pair<const Point_d*,Sym_type> Pair;
    typedef T_Pair<Point_d,Sym_type> Pair;
    
    typedef CADS::T_ANN_metric_space_proximity_tree<Distance<Kernel_d, Pair> >    ANN_proximity_tree;
    //typedef CADS::T_ANN_FLANN_wrapper<Distance<Kernel_d, Pair>, Get_point<Pair> >       KNN;
    typedef CADS::T_ANN_meta<ANN_proximity_tree, Is_lower_point<Pair> > KNN;
//    int nTrees=20;
//    ANN_proximity_tree::set_bucket_maximal_size(20);
    
    timerMutInfoPerm.start();
    
    //typedef K_power_of_N<size_type> Kofn; 
    //Kofn::setPower(2.0/3.0);
    typedef K_C_power_of_log_of_N<size_type> Kofn; 
    Kofn::setPower(2.0);
    Kofn::setConst(1.0);
    Kofn k_of_n;
    
    mutinfo_res.knn_k_of_n = Kofn::toString();

    cout<<k_of_n.toString()<<endl;
    //exit(0);

    
    int nTrees=iter_max;
//    ANN_proximity_tree::set_bucket_maximal_size(20);
    ANN_proximity_tree::set_bucket_maximal_size(k_of_n(pc.get_size())+1);
    stringstream ss2;
    ss2<<"ANN_proximity_tree nTrees=" << nTrees << " bucket_maximal_size=" << ANN_proximity_tree::get_bucket_maximal_size();
    mutinfo_res.knn_parameters =  ss2.str();

    cout<<"random seed for knn_pfs proximity trees: "<<rand_seed<<endl;
    ANN_proximity_tree::Splitter::set_random_seed(rand_seed);
    

    KNN knn(nTrees);
    //KNN knn;
    
    typedef LabeledKNN<CountVec, KNN> LKNN;
    
    LKNN lknn(knn);

//     typedef K_power_of_N<size_type> Kofn; 
//     Kofn::setPower(2.0/3.0);
//     mutinfo_res.knn_k_of_n = Kofn::toString();

    //Kofn k_of_n;   
    //cout<<k_of_n.toString()<<" "<<k_of_n(100)<<endl;
    //exit(0);
    
    
    Sym_type alphaCard = pc.get_number_of_pops();
    
    //dont use kt estimator, just plain ML
    bool kt=false;
    KNN_PFS<LKNN, Sym_type, Point_d, WP, Kofn > knn_pfs(lknn,alphaCard,kt);
    Constant_PFS<Sym_type, Point_d, WP, P0Dist_T> const_pfs(pc.get_P0Dist(),alphaCard);



    
    //TRAIN BOTH ESTIMATORS
    //process all points
    cout<<"training..."<<endl;
    knn_pfs.processAll(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
    const_pfs.processAll(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
    cout<<"done training."<<endl;
    
    

    //COMPUTE ESTIMATED MUTINFO HERE
    //##### predict is called inside and values are cached
    FT knn_mutinfo = knn_pfs.compute_expectedGain(const_pfs,pc.get_begin_point_d(),
                                 pc.get_end_point_d(), pc.get_begin_gain(),pc.get_end_gain(),
                                                  pc.get_begin_pcond(), pc.get_end_pcond(), true);
    
    
    //USE CACHE: knn_pfs trained it 
    LKNN::use_cache = true;
    
    double knn_perm_pvalue=999;

    if(nperm>0){
      //permutation test
      //cout<<"SEED: "<<rand_seed2<<endl;
      boost::random::mt19937 gen(rand_seed2);

      pc.save_ids_state();
      int extreme_count=0;
      cout<<"ref : "<<knn_mutinfo <<endl;
      for(int i=0;i<nperm;i++){
        pc.shuffle_population_ids(gen);
         
        FT knn_mutinfo_perm; 
        if(LKNN::use_cache){
          //use knn_pfs, which has the updated cached structure //we don't have to reset n

          //COMPUTE ESTIMATED MUTINFO HERE
          //##### 
          // NO GAIN OUTPUT HERE indicated by pc.get_end_gain(),pc.get_end_gain()
          knn_mutinfo_perm = knn_pfs.compute_expectedGain(const_pfs,pc.get_begin_point_d(),
                                 pc.get_end_point_d(), pc.get_end_gain(),pc.get_end_gain(),
                                                               pc.get_end_pcond(),pc.get_end_pcond());

        }else{//otherwise I need a fresh expert for each permutation (with the same seed for knn)
          cout<<"random seed for knn_pfs_perm proximity trees: "<<rand_seed<<endl;
          ANN_proximity_tree::Splitter::set_random_seed(rand_seed);
          KNN_PFS<LKNN, Sym_type, Point_d, WP, Kofn> knn_pfs_perm(lknn,alphaCard,kt);//lknn is an empty structure
          //TRAIN IT
          knn_pfs_perm.processAll(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );

          // NO GAIN OUTPUT HERE indicated by pc.get_end_gain(),pc.get_end_gain()
          knn_mutinfo_perm = knn_pfs_perm.compute_expectedGain(const_pfs,pc.get_begin_point_d(),
                                 pc.get_end_point_d(), pc.get_end_gain(),pc.get_end_gain(),
                                                               pc.get_end_pcond(),pc.get_end_pcond());

        }
  
        
        cout<<"mutinfo perm: "<<knn_mutinfo_perm<<endl;
        if(knn_mutinfo_perm>=knn_mutinfo)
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
    
    timerMutInfoPerm.stop();

    
    mutinfo_res.nonseq_knn_perm_pvalue = knn_perm_pvalue;
    mutinfo_res.nonseq_knn_mutinfo = knn_mutinfo;
    mutinfo_res.cpu_time = timerMutInfoPerm.format(2, "%t");
    mutinfo_res.nperm = nperm;
    
    std::string fname0,fname1;
    if(!if_name_mixed.empty()){
      fname0 = boost::filesystem::path(if_name_mixed).filename().string();
    }else{
      fname0 = boost::filesystem::path(if_name0).filename().string();
      fname1 = boost::filesystem::path(if_name1).filename().string();
    }
   
    stringstream file_base;
    file_base  << fname0+"_"+fname1 + "_";
    if(coord_from<=coord_to){
      file_base << "coord_from_" << coord_from << "_coord_to_" << coord_to << "_";
    }
    mutinfo_res.coord_from = coord_from;
    mutinfo_res.coord_to = coord_to;
    
    stringstream ss;//create a stringstream for the base name
    ss<< "_nperm" <<nperm;//
    generate_mutinfo_output(file_base.str() + ss.str() );
    generate_output_expec_gain(file_base.str() +  "KNN_NONSEQ",false, "nonseqKNN_perm_pvalue=", true,"");

    
    
}
#endif


void Application_manager_blind::pruning_application(){
  //no splitter will be used since tree comes as input
  //but i need to pass some type anyway
  typedef T_RP_splitter_functor<Point_cloud_slice> SplitType;
  
  typedef T_Pruning_seqcodelength_functor<Point_cloud_slice,SplitType> Pruning_criterion;

  typedef RPTree_traits_level0<SplitType, Pruning_criterion > TreeTraits;
  typedef T_RPTree<TreeTraits> RPTree;
  typedef Point_cloud::FT FT;
  typedef Point_cloud::WP WP;

  RPTree t;
  
  pc.set_npops(2);
  
  t.buildFromTreeFile(input_tree_fname,pc);
  
  pc.set_P0Dist_as_ML();

  std::ofstream ofs((boost::filesystem::path(xml_path) /  boost::filesystem::path( "BEFORE_"+input_tree_fname+".xml")).string().c_str());
    
  boost::archive::xml_oarchive xml(ofs);

  xml << boost::serialization::make_nvp("TREE",t);

  FT uncond_cost=uncondCodelength<typename Point_cloud::CountVec,double, WP>(pc.getCounts(),pc.get_P0Dist());

 FT pruned_cost;
 if(hard_clustering_natural)
  pruned_cost = t.prune();
 else
  pruned_cost= t.DTPrune();

  
  //   cout<<"size"<<pc.get_size()<<endl;
//   cout<<"uncond_cost: "<<uncond_cost<<endl;
//   cout<<"pruned cost: "<<pruned_cost<<endl;
  cout<<"compression ratio: "<<pruned_cost/uncond_cost<<endl;
  
  std::ofstream ofs2((boost::filesystem::path(xml_path) /  boost::filesystem::path( "PRUNED_"+input_tree_fname+".xml")).string().c_str());
    
  boost::archive::xml_oarchive xml2(ofs2);

  xml2 << boost::serialization::make_nvp("TREE",t);
  
  
  std::string ofname = input_tree_fname + "_connected_components.txt";
  
  t.saveClusters(ofname);
  
}


void Application_manager_blind::drift_detection_application() {
    //call special random gadget : should produce the labeled population pc
    if((theta0<=0) || (theta0>=1)) {
        std::cerr<<"Bad theta0"<<endl;
        exit(1);
    }

    if(if_nameD.empty()) {
        std::cerr<<"filenameD required"<<endl;
        exit(1);
    }

//     if(if_nameD.empty()) {
//         std::cerr<<"filenameD required"<<endl;
//         exit(1);
//     }

    
    vector<Point_cloud::WP> P0Dist(2);
    P0Dist[0]=Point_cloud::WP(theta0);
    P0Dist[1]=Point_cloud::WP(1-theta0);

    boost::random::mt19937 gen(rand_seed2+9999);


    pcD.load_point_cloud(if_nameD);
    //pcD.assign_equal_weights();//required for RPTREE construction : not anymore

    
//     for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++) {
//         cout <<it->get<0>()<< " " << it->get<3>()<<endl;
//     }

    
    
#define FIRSTUNIF
#ifdef FIRSTUNIF
    cout<<"using T_RPMAX_splitter_functor"<<endl;
    typedef T_RPMAX_splitter_functor<Point_cloud_slice> SplitType;

#elif defined(RP)

    typedef T_RP_splitter_functor<Point_cloud_slice> SplitType;
#else
    std::cout<<"USING KD TREES"<<std::endl;
    //be careful : KD can yield different results on the same data, if ties are present (and things are scrambled by a previous tree)
    typedef T_KD_splitter_functor<Point_cloud_slice> SplitType;
#endif

    typedef T_Pruning_seqcodelength_functor<Point_cloud_slice,SplitType> Pruning_criterion;

    typedef RPTree_traits_level0<SplitType, Pruning_criterion > TreeTraits;
    typedef T_RPTree<TreeTraits> RPTree;
    //typedef typename Pruning_criterion::Representative Representative;
    //typedef Point_cloud::size_type size_type;
    //typedef vector<size_type> CountVec;
    //typedef Point_cloud::FT FT;
    //typedef typename RPTree::WP WP;

#ifdef FIRSTUNIF
    SplitType::init_random_vec_gen(pcD.get_dim(),rand_seed);
#elif defined(RP)
    //****************simple VERSION
    CGAL::Random rng(rand_seed);
    //for(int i=0;i<10;i++)
    //  cout<<"i: "<<i<<" - "<<rng.uniform_real<double>()<<endl;
    //CGAL::Random_points_on_sphere_d<typename Point_cloud::Point_d> random_unit_vec_gen(pc.get_dim(),1,rng);
    //for(int i=0;i<10;i++)
    //  cout<<"i: "<<i<<" - "<<*random_unit_vec_gen++<<endl;


    SplitType::init_random_vec_gen(pc.get_dim(),rng); //rng is passed by ref
    SplitType::set_constant_c(constant_c);
    SplitType::set_proj_dir(proj_dir);
#endif
    //****************KPOTUFE VERSION
    RPTree::init_random_and_dim(pc.get_dim(), rand_seed);

    cout<<"Allowed error for diameter estimation:"<<allowed_error_diam<<endl;
    RPTree::set_allowed_error_diam(allowed_error_diam);

    //in case mpreal is used (see Instantiations.h)
    // Setup default precision for all subsequent computations
    //mpreal::set_default_prec(precision_bits);

    cout<<"delta(if >0 :kpotufe's tree): "<<delta<<endl;





   
    stringstream ss;//create a stringstream for the base name
    ss<< boost::filesystem::path(if_nameD).filename().string() +
          boost::filesystem::path(if_namez).filename().string()+
          "_w" << window_size << "_b" << buffer_size << "_th" << theta0 <<
          "_maxZ" << max_z_samples <<"_J" << iter_max << "_delta"<< delta << "_alpha" << alpha ;


    std::string ofilename1 =(boost::filesystem::path(xml_path) /
                             boost::filesystem::path( ss.str()+".seq_logpvalue_CTW2.csv" )).string();

    std::ofstream ofs(ofilename1.c_str());                            

    T_CTW2<RPTree> ctw2;

    
    
    
    if(window_size>0)
    {
      ofs<<alpha<<std::endl;
      ofs<<"a1"<<"\t"<<"b1"<<"\t"<<"a2"<<"\t"<<"b2"<<"\t"<<"log_pvalue"<<std::endl;
//       std::vector<Point_cloud::size_type> shiftForIntervals;
//       shiftForIntervals.push_back(0);
//       shiftForIntervals.push_back(window_size+buffer_size);
      Point_cloud::size_type shift=0;

      while(true){
        pc.sampleFromSerie(gen,&pcD,P0Dist,maxnsamples,window_size,buffer_size,shift);

        if(pc.get_size()<1)
          break;

        std::cout<<"BUILDING TREES using up to max_z_samples (could be less if not enough)"<<std::endl;
        //build trees 
        
        ///TODO: make a copy from first segment of pc to pcz to pass to buildTrees
        //pcz.copyFrom(pc,max_z_samples);
        pcz.copyFrom(pcD,max_z_samples,shift);
        
        
        ctw2.buildTrees(res,pcz,iter_max,delta,split_size_threshold);
  
        shift = ctw2.driftTest(pc, ofs,window_size,buffer_size,P0Dist,alpha,shift);
        
        //std::pair<Point_cloud::iterator,Point_cloud::size_type> it_toConsume = ctw2.driftTest(pc, ofs,window_size,buffer_size,P0Dist,alpha,shiftForIntervals);
        //std::vector<Point_cloud::size_type> shiftForIntervalsAux = pc.resizeConsume(it_toConsume.first,it_toConsume.second);
        //shiftForIntervals[0]+=shiftForIntervalsAux[0];//shift by the number of consumed symbols
        //shiftForIntervals[1]+=shiftForIntervalsAux[1];//shift by the number of consumed symbols
      }
    }
    
    else{
      std::cout<<"BUILDING TREES BASED ON filenamez up to max_z_samples"<<std::endl;
      //build trees from unlabeled data
      ctw2.buildTrees(res,pcz,iter_max,delta,split_size_threshold);
 
      ctw2.driftSwitchTest(pc, ofs, buffer_size,P0Dist, alpha );
    }


}
  
void Application_manager_blind::run_application()
{
//    if(!input_tree_fname.empty())
//        pruning_application();
    if(!if_nameD.empty() && buffer_size>0){
    
      drift_detection_application();

     
    }else {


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

        if(!Rdescriptor_files) {

            if(!if_name_mixed.empty()) {
                if(cy_name.empty()) {
                    cerr<<"file with points to be classified missing"<<endl;
                    exit(1);
                }

                // load samples of population 0
                pc.load_multiple_pops_point_cloud(if_name_mixed);

            } else {
                if(randomize) {
                    if(!if_name0.empty())
                        // load samples of population 0
                        pc0->load_point_cloud(if_name0,std::numeric_limits<Point_cloud::size_type>::max(),coord_from, coord_to);

                    if(!if_name1.empty())
                        // load samples of population 1
                        pc1->load_point_cloud(if_name1,std::numeric_limits<Point_cloud::size_type>::max(),coord_from, coord_to);
                } else {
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

            if(!if_namez.empty()) {
                pcz.load_point_cloud(if_namez,max_z_samples);
                pcz.assign_equal_weights(); // this is needed since we are using the weighted median version for splitting
            }else{
                if(sequential){
                  cout<<"pooled population for rptrees"<<endl;
                  pcz.load_point_cloud(if_name0);
                  pcz.load_point_cloud(if_name1);
                  pcz.assign_equal_weights(); // this is needed since we are using the weighted median version for splitting
                }
            }

            //if(!cy_name1.empty())
            //  // load samples of population 0 to be classified
            //  pclassify.load_point_cloud(cy_name1);


        } else {

            if(!if_name_mixed.empty()) {
                if(cy_name.empty()) {
                    cerr<<"file with points to be classified missing"<<endl;
                    exit(1);
                }

                // load samples of population 0
                pc.load_multiple_pops_point_cloud_from_R(if_name_mixed);

            } else {
                if(randomize) {
                    if(!if_name0.empty())
                        // load samples of population 0
                        pc0->load_point_cloud_from_R(if_name0);

                    if(!if_name1.empty())
                        // load samples of population 1
                        pc1->load_point_cloud_from_R(if_name1);
                } else {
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

        boost::random::mt19937 gen(rand_seed2+9999);


        //random device
        if(randomize &&  if_name_mixed.empty()) {
            mutinfo_res.use_random_device = true;
            res.use_random_device = true;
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

        } else {
            mutinfo_res.use_random_device = false;
            res.use_random_device = false;
            pc.set_P0Dist_as_ML();
        }
        cout<<"after setting P0Dist as ML"<<endl;
        cout.flush();
        res.theta0 = pc.get_P0Dist()[0].getWeightProb();
        mutinfo_res.theta0 = pc.get_P0Dist()[0].getWeightProb();

        cout << "knownroot:"<<knownroot<<endl;

        if(pc0!=NULL)
            delete pc0;
        if(pc1!=NULL)
            delete pc1;

        //assing ids: for graph persistence (each point=node identified by this id)
        pc.assign_id_to_points();

        if(proportional_weights)
            pc.assign_proportional_weights();
        else
            pc.assign_equal_weights();


        //cout<<"split_size_threshold="<< split_size_threshold <<endl;

        //testLogWeight();
        //exit(0);


        //THIS IS THE ORDER USED FOR CTS or seq CTW (unless many shuffles are required)
        if(shuffle) { //||(proj_dir=='a')){
            cout<<"shuffling point cloud..." <<endl;
            //pc.default_full_shuffle();
            //pc.full_shuffle(RPTree::getRNG());
            pc.full_shuffle(gen);
        }


//         if(0)
//             nonSeqMutInfo_application();

//         if(0) {
//             cout<<"shuffling point cloud (required for switching)..." <<endl;
//             pc.full_shuffle(gen);
//             switching_application();
//         }

//         if(twopass)
//             twopass_application();
//         else

        if(knn_app)
          knn_application();
        else
          CTW_regressor_application();

        //switching_application2(oss.str());
        //RP_KS_application(oss.str());

    }

}


