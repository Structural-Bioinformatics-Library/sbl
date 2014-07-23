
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
#include <boost/filesystem.hpp>

#include "LogWeightProb.h"

namespace boost_po = boost::program_options;

using namespace std;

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

      
      ("randomize,Z","Use the random device. otherwise use ML for theta0")
      ("theta0,t", boost_po::value<double>(), "parameter for the random device sampling with distributiob Bernoulli(theta0), ignored if a mixed population file is provided or if not using the random device. ")
      ("maxnsamples,n", boost_po::value<Point_cloud::size_type>(), "Max number of samples to be used for all the point cloud. default is max")


      ("filename_mixed,F", boost_po::value<std::string>(), "Training file with mixed populations. --classify is mandatory in this case. First line contains dim, number of points, number of populations. Next lines contains coordinates of each point plus one integer in [0..number_of_pops-1] indicating the population which the sample belongs to.")

      ("xml_path,X",boost_po::value<std::string>(),"Path were result xml files should be produced")

      ("classify,y", boost_po::value<std::string>(), "File containing the points to be classified.")
      //("classify1,z", boost_po::value<std::string>(), "File containing the points of pop1 to be classified.")
      ("learn_global,L","Learn proportion with KT (otherwise use P0Dist instead(ML from the input files or given by theta0)) and use it in the mixtures as it is normally done in CTW and CTS. Default: don't learn it")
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
      ("alpha,a", boost_po::value<double>(),"alpha level considered for  p-value combination using Benjamini-Yekutyeli's method. default=0.05")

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
      ("trainEvery,Y", boost_po::value<double>(), "train every. Default:0.1")
      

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
      rp_ks_alpha = vm["alpha"].as<double>(); 
      if((rp_ks_alpha<0)||(rp_ks_alpha>1)){
	cerr<<" Wrong alpha"<<endl;
	exit(1);
      }
    }else 
      rp_ks_alpha = 0.05;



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

    if (vm.count("trainEvery"))  
      trainEvery = vm["trainEvery"].as<double>(); 
    else 
      trainEvery =  0.1;


    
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
  
  if(do_switch && !shuffle){
    cout<<"###############################################################################"<<endl;
    cout<<"############### WARNING : SWITCHING WITHOUT SHUFFLING  ########################"<<endl;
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


#include "SVM_PFS.h"

void Application_manager_blind::switching_application() {
    typedef Point_cloud::WP WP;
    typedef Point_cloud::Point_d Point_d;
    typedef Point_cloud::CountVec CountVec;
    typedef Point_cloud::Sym_Type Sym_type;
    typedef Point_cloud::P0Dist_T P0Dist_T;
    typedef Point_cloud::size_type size_type;
    typedef Point_cloud::point_d_iterator point_d_iterator;
        
    //typedef std::pair<const Point_d*,Sym_type> Pair;
    typedef T_Pair<Point_d,Sym_type> Pair;

    timerKNNSWS.start();


    //typedef K_power_of_N<size_type> Kofn; 
    //Kofn::setPower(2.0/3.0);
    typedef K_C_power_of_log_of_N<size_type> Kofn; 
    Kofn::setPower(2.0);
    Kofn::setConst(1);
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

    size_type train_every = pc.get_size() * trainEvery;
    
    SVM_PFS< Sym_type, Point_d, WP> svm_pfs1( alphaCard, true, pc.get_dim(),train_every, 1,
                                       pc.get_begin_point_d(),pc.get_end_point_d()  );

    SVM_PFS< Sym_type, Point_d, WP> svm_pfs100( alphaCard, true, pc.get_dim(),train_every, 100,
                                       pc.get_begin_point_d(),pc.get_end_point_d()  );


    SVM_PFS< Sym_type, Point_d, WP> svm_pfs10000( alphaCard, true, pc.get_dim(),train_every, 10000,
                                       pc.get_begin_point_d(),pc.get_end_point_d()  );

    
    Constant_PFS<Sym_type, Point_d, WP, P0Dist_T> const_pfs(pc.get_P0Dist(),alphaCard);

    
    vector<PFS<Sym_type, Point_d, WP>* > all_experts; //vector of pointers, but experts are cloned anyway when inserted
    vector<PFS<Sym_type, Point_d, WP>* > experts_for_mixture;

    all_experts.push_back(&knn_pfs);
    all_experts.push_back(&svm_pfs1);
    all_experts.push_back(&svm_pfs100);
    all_experts.push_back(&svm_pfs10000);
    all_experts.push_back(&const_pfs);
    experts_for_mixture.push_back(&knn_pfs);
    experts_for_mixture.push_back(&svm_pfs1);
    experts_for_mixture.push_back(&svm_pfs100);
    experts_for_mixture.push_back(&svm_pfs10000);
    experts_for_mixture.push_back(&const_pfs);
  
    BMA < Sym_type, Point_d, WP> bma_pfs(experts_for_mixture.begin(),experts_for_mixture.end(), alphaCard);
    SwitchDefault< Sym_type, Point_d, WP > sws_pfs(experts_for_mixture.begin(),experts_for_mixture.end(), alphaCard);
    //SwitchSlow< Sym_type, Point_d, WP > sws_pfs(experts_for_mixture.begin(),experts_for_mixture.end(), alphaCard);

    ////if we use a randomized knn, it can happen that gain(bma)<gain(knn_pfs)-1
    ////since the experts are cloned, the random sequence will be different for the "same" expert
    
    
    all_experts.push_back(&bma_pfs);
    all_experts.push_back(&sws_pfs);

    WP p0_prob = const_pfs.predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
    
    WP sws_prob,bma_prob,knn_prob,svm_prob1,svm_prob100,svm_prob10000;
    size_type  startIndx= startAt*pc.get_size();
    if(startIndx==0){
      
      svm_prob1 = svm_pfs1.predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
      double cum_gain_svm1=log2(svm_prob1)-log2(p0_prob);
      cout<<"cum_gain_svm1: "<<cum_gain_svm1<<endl;

      svm_prob100 = svm_pfs100.predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
      double cum_gain_svm100=log2(svm_prob100)-log2(p0_prob);
      cout<<"cum_gain_svm100: "<<cum_gain_svm100<<endl;

      svm_prob10000 = svm_pfs10000.predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
      double cum_gain_svm10000=log2(svm_prob10000)-log2(p0_prob);
      cout<<"cum_gain_svm10000: "<<cum_gain_svm10000<<endl;
      
      cout<<"random seed for knn_pfs proximity trees: "<<rand_seed2<<endl;
      ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
      knn_prob = knn_pfs.predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
      double cum_gain_knn=log2(knn_prob)-log2(p0_prob);
      cout<<"cum_gain_knn: "<<cum_gain_knn<<endl;

      
      cout<<"random seed for sws_pfs proximity trees: "<<rand_seed2<<endl;
      ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
      sws_prob = sws_pfs.predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
      double cum_gain_sws=log2(sws_prob)-log2(p0_prob);
      cout<<"cum_gain_sws: "<<cum_gain_sws<<endl;
    
      
      cout<<"random seed for bma_pfs proximity trees: "<<rand_seed2<<endl;
      ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
      bma_prob = bma_pfs.predict_and_process(pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d() );
      double cum_gain_bma=log2(bma_prob)-log2(p0_prob);
      cout<<"cum_gain_bma: "<<cum_gain_bma<<endl;
      
    }else{
      
      cout<<"STARTING AT "<<startIndx<<endl;

      svm_prob100 = svm_pfs100.process_then_predict_and_process(startIndx,pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d(),const_pfs  );
      double cum_gain_svm100=log2(svm_prob100)-log2(p0_prob);
      cout<<"cum_gain_svm100: "<<cum_gain_svm100<<endl;


      cout<<"random seed for sws_pfs proximity trees: "<<rand_seed2<<endl;
      ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
      sws_prob = sws_pfs.process_then_predict_and_process(startIndx,pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d(),const_pfs );
      double cum_gain_knn=log2(knn_prob)-log2(p0_prob);
      cout<<"cum_gain_knn: "<<cum_gain_knn<<endl;

      
      cout<<"random seed for bma_pfs proximity trees: "<<rand_seed2<<endl;
      ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
      bma_prob = bma_pfs.process_then_predict_and_process(startIndx,pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d(),const_pfs );
      double cum_gain_sws=log2(sws_prob)-log2(p0_prob);
      cout<<"cum_gain_sws: "<<cum_gain_sws<<endl;
      
      cout<<"random seed for knn_pfs proximity trees: "<<rand_seed2<<endl;
      ANN_proximity_tree::Splitter::set_random_seed(rand_seed2);
      knn_prob = knn_pfs.process_then_predict_and_process(startIndx,pc.get_begin_sym_type(),pc.get_end_sym_type(),pc.get_begin_point_d(), pc.get_end_point_d(),const_pfs );
      double cum_gain_bma=log2(bma_prob)-log2(p0_prob);
      cout<<"cum_gain_bma: "<<cum_gain_bma<<endl;
      
    }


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
          
    }else{
      mutinfo_res.use_random_device = false;
      res.use_random_device = false;
      pc.set_P0Dist_as_ML();
    }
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



    //THIS IS THE ORDER USED FOR CTS or seq CTW (unless many shuffles are required)
    if(shuffle) { //||(proj_dir=='a')){
        cout<<"shuffling point cloud..." <<endl;
        //pc.default_full_shuffle();
        //pc.full_shuffle(RPTree::getRNG());
        pc.full_shuffle(gen);
    }



    if(1){
      cout<<"shuffling point cloud (required for switching)..." <<endl;
      pc.full_shuffle(gen);
      switching_application();
    }
      



}


