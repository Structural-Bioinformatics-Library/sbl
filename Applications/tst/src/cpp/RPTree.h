#ifndef _RPTREE_H_
#define _RPTREE_H_

#include <stdio.h>
#include <iostream>
#include <set>
#include <list>
#include <vector>
#include <map>
#include <fstream>
#include <string>
#include <cstdlib>
#include <algorithm>
#include <boost/format.hpp>
#include <boost/regex.hpp>
#include <cctype>
#include <sstream>
#include <cstring>

#include "Splitters.h"
#include "Complete_weighted_graph.h"
#include "Complete_weighted_graph.h"


//#include <boost/math/bindings/mpreal.hpp>
//#include <boost/math/special_functions/gamma.hpp>

/*****************************************************************************//**

The Tree node: contains a point cloud slice, and pointers
to the two sub-trees

**********************************************************************************/

//these constants index some arrays
enum mixture_type { CTW,CTS };
//#define CTW 0
//#define CTS 1

/// PARAMETERS THAT DETERMINE HOW THE PROBABILITY OF EACH POINT IN EACH CONTEXT IS ESTIMATED
enum regression_type { HISTO,KNN };

template < class NodeTraits, class Representative> class T_RPTree_node
{

public:
  //struct mixture_type { enum EnumType {CTW,CTS}; }; //CTW=0,CTS=1 //cant be easily exported http://stackoverflow.com/questions/5315716/typedefing-an-enum-does-not-make-the-enum-values-visible
  typedef T_RPTree_node<NodeTraits,Representative> RPTree_node;
  typedef typename NodeTraits::Point_cloud_type       Point_cloud;
  typedef typename NodeTraits::Point_cloud_slice_type Point_cloud_slice;
  typedef typename NodeTraits::Cut_geometry_type Cut_geometry;
//  typedef typename NodeTraits::Representative_type Representative;
  typedef typename Point_cloud_slice::CountVec CountVec;

  typedef typename Point_cloud::K Kernel;
  typedef typename Point_cloud::Point_d Point_d;
  typedef typename Point_cloud::size_type size_type;
  
  typedef typename Kernel::FT FT;
  typedef typename NodeTraits::WP WP;

  typedef vector<WP> Dist_type;

  //structure to store seen points with population id + place to store temporarily distance to query point
  typedef boost::tuple<Point_d,unsigned,FT> PointPop; 
  typedef std::vector<PointPop> SeenPointsType;
  
  // public  members for them to be used by RPTree. better: use friends
public:
  //protected:
  // the tree DS
  RPTree_node *left, *right;
  Point_cloud_slice* slice;
  Cut_geometry* cut_geom;

  //this is for logical pruning. if true, recursion shouldn't go into children
  bool pruned;

  
  //this is used only for sequential and non-histogram strategies
/// let's try without pointers now  //be careful: the pointers are invalidated by future random tree constructions (since they affect the global vector containing the pointcloud)
/// let's try without pointers now  //we use pointers to reduce memory consumption obviously
  SeenPointsType seenPoints; 
  
  Representative rep; 
  FT cost;//in bits
  FT leaf_cost;//in bits
//  FT avg_repdist_with_stderr;
  
  /// list of partitions to which the node belongs, eventually empty since the tree grows by blocks (see Kpotufe-Dasgupta)
  std::set<int> belongs_to_partition;
  int level; //level=node's depth in tree

  //this is to implement a uniform weighting in CTW
  //normal case (natural weighting) =0.5
  //this is the prior
  WP no_split_prob;

  //leaf posterior, sequentially updated 
  //corresponding to the probability of the current node being leaf
  WP leaf_posterior_CTW;

  //cumulated CTW/CTS probability so far (mixing at this node)
  WP prob[2]; //indexed by constants CTW/CTS


  //SWITCHING STUFF: it's independent from the points used to build the tree
  //1)counters
  CountVec cell_counts;

  //the following weights/probs should be stored in log representation
 
  //2)prob assigned by KT(or whatever estimator is used) to subsequence seen so far falling in this context/node: not really needed for computing CTS
  WP prob_KT;
  
  //3)prob assigned by CTS to subsequence seen so far falling in this context/node
  //WP prob_CTS; moved to prob array indexed by CTS
  //4)weights
  WP k,s;

  //CTS_prime: mixture with P0, i need this:
  //WP prob_P0;

  //learned distribution in this context (only for histogram estimator, not used for estimators as knn) 
  Dist_type leaf_dist;
  
  
  //////drift version
  CountVec dr_counts;
  
  
public:
  
  T_RPTree_node() : 
    left(NULL), right(NULL), slice(NULL),cut_geom(NULL),pruned(false), no_split_prob(0.5),dr_counts(2){}

  
  T_RPTree_node(Point_cloud_slice* aslice) : 
    left(NULL), right(NULL), slice(aslice),cut_geom(NULL),pruned(false),rep(*aslice), no_split_prob(0.5),dr_counts(2)
    //classical CTW weights, otherwise use the algorithm for uniform weighting 
   
    //SWITCHING STUFF, assuming binary alphabet for counts
    //cellCounts(2),prob_CTS(1.0) //initialized by the algorithm
    //,prob_KT(1.0)
    {
      
//      vector<FT> v;
//      v.reserve(slice->size());
//      
//      for(typename Point_cloud_slice::point_d_iterator it=slice->get_begin_point_d();it!=slice->get_end_point_d();it++)
//	v.push_back(rep.distance(*it));
      
//       T_variance_estimator<Kernel, typename vector<FT>::iterator > var_est;
//       T_mean_estimator<Kernel, typename vector<FT>::iterator > mean_est;
//       avg_repdist_with_stderr= mean_est(v.begin(),v.end()) + sqrt(var_est(v.begin(),v.end())/v.size());


    }
  
  Point_cloud& get_whole_pc() {return slice->get_whole_pc();}
  Point_cloud_slice& get_slice() {return *slice;}
  void set_slice(Point_cloud_slice* aslice) {slice=aslice; rep.set_slice_ptr(aslice);}

  
  void push_back_seenPoints(Point_d & p,unsigned sym){
    seenPoints.push_back(PointPop(p,sym));
  }
  
  //this function returns the estimated probability of the given symbol in the context represented by this node
  //the estimator depends on the regression type 
  WP leafDist(unsigned sym,regression_type regType, Point_d & ctxt){
    switch ( regType ){
    case HISTO:
      return leaf_dist[sym];
    case KNN:{
       unsigned int alphabet_size= get_whole_pc().get_number_of_pops();
       typedef typename Point_cloud_slice::CountVec CountVec;
       CountVec counts;
       counts.resize(alphabet_size);
      
      //compute distances to new point ctxt
      for(typename SeenPointsType::iterator i=seenPoints.begin();i!=seenPoints.end();i++)
        i->get<2>()=CGAL::squared_distance(i->get<0>(),ctxt);
       
      std::sort(seenPoints.begin(),seenPoints.end(),lessTuple<PointPop,2>);
      
      size_type k=pow(seenPoints.size(),0.666);
      
      
      for(size_type i=0;i<k;i++)
        counts[seenPoints[i].get<1>()]++;

      
      ////// sanity check: OK
      //       for(typename SeenPointsType::iterator i=seenPoints.begin();i!=seenPoints.end();i++)
      //         counts[i->get<1>()]++;
      ////// end sanity check

      
      return seqKTEstimator<WP>(counts, sym);

    }
    break;
    default:
        return -1;
    }
  }
  
  
  
  WP KTProb(){


    typedef typename Point_cloud_slice::CountVec CountVec;
    CountVec cellCounts;
    slice->getPopIdCounts(cellCounts);

    //    mpfr::mpreal leaf_codelength=KTEstimator<CountVec,mpfr::mpreal>(cellCounts, cellCounts.size());
    //mpreal is too slow and i think there's no benefit for kt codelength
    FT leaf_codelength=KTEstimator<CountVec,FT>(cellCounts, cellCounts.size());


    //round so as to get a lower bound for probability
    //mpreal::set_default_rnd(MPFR_RNDD);
    //return pow(WP(2),-leaf_codelength);
    return lwp_exp2(-leaf_codelength);

  }
  
  WP dr_KTProb(){
    
    FT leaf_codelength=KTEstimator<CountVec,FT>(dr_counts, dr_counts.size());
    return lwp_exp2(-leaf_codelength);
  }
  

  WP internal_posterior_CTS(){
    if((left==NULL) && (right==NULL) )
      return 0;
    else
      return s / prob[CTS]; 
  }


  WP leaf_posterior_CTS(){
    if((left==NULL) && (right==NULL) )
      return WP(1);
    else
      return k / prob[CTS];
  }


//   WP globalProb(){
// 
//     typedef typename Point_cloud_slice::CountVec CountVec;
//     CountVec counts;
//     slice->getPopIdCounts(counts);
// 
//     CountVec global_counts=slice->get_whole_pc().getCounts();
//     typename Point_cloud_slice::size_type n =slice->get_whole_pc().get_size();
// 
//     WP acc=1;
//     typename CountVec::iterator itglobal=global_counts.begin();
//     for(typename CountVec::iterator it=counts.begin();it!=counts.end();it++,itglobal++)
//       acc*=pow(WP(*itglobal)/n, (double)(*it) ) ;
// 
//     return acc;
// 
//   }

//   WP MLProb(){
// 
//     typedef typename Point_cloud_slice::CountVec CountVec;
//     CountVec counts;
//     slice->getPopIdCounts(counts);
// 
//     //for(typename CountVec::iterator it=counts.begin();it!=counts.end();it++)
//     //  cout<<*it<<" ";
//     //cout<<endl; 
// 
//     //round so as to get a lower bound for probability
//     //mpreal::set_default_rnd(MPFR_RNDU);
// 
//     FT uncond_cost=MLCodelength<CountVec,FT>(counts);
// 
// 
//     //round so as to get a lower bound for probability
//     //mpreal::set_default_rnd(MPFR_RNDD);
// 
//     
//     //return pow(WP(2),-uncond_cost);
//     return lwp_exp2(-uncond_cost);
// 
//  
//   }

  //Probability of the points in the slice given by P0Dist
  WP uncondProb(){

    typedef typename Point_cloud_slice::CountVec CountVec;
    CountVec counts;
    slice->getPopIdCounts(counts);

    //for(typename CountVec::iterator it=counts.begin();it!=counts.end();it++)
    //  cout<<*it<<" ";
    //cout<<endl; 

    //round so as to get a lower bound for probability
    //mpreal::set_default_rnd(MPFR_RNDU);

    //FT uncond_cost=MLCodelength<CountVec,FT>(counts);
    FT uncond_cost=uncondCodelength<CountVec,FT,WP>(counts,slice->get_whole_pc().get_P0Dist());

    //round so as to get a lower bound for probability
    //mpreal::set_default_rnd(MPFR_RNDD);

    
    //return pow(WP(2),-uncond_cost);
    return lwp_exp2(-uncond_cost);

 
  }

    WP dr_uncondProb(typename Point_cloud::P0Dist_T p0Dist){
         FT uncond_cost=uncondCodelength<CountVec,FT,WP>(dr_counts,p0Dist);
        return lwp_exp2(-uncond_cost);
    }
  

  //THIS SHOULD BE USED ONLY FOR KPOTUFE'S ORIGINAL CALCULATION
  FT MLcodelengthKPO(){

    typedef typename Point_cloud_slice::CountVec CountVec;
    typedef typename CountVec::iterator iterator;
    CountVec cellCounts;
    slice->getPopIdCounts(cellCounts);

    return slice->size()*T_emp_entropy<Kernel,iterator>()(cellCounts.begin(),cellCounts.end());

  }


};


#include <boost/random/normal_distribution.hpp>
#include <boost/random/uniform_real.hpp> 
#include <boost/random/variate_generator.hpp>



/*****************************************************************************//**

The tree class is parameterized by a traits class containing 3 pieces 
of information:

1. the information stored within  a node. as discussed, we may have several levels.

2. functors to split the point cloud into two subsets

3. functors to compute the statistics of interest.

**********************************************************************************/


//i===============================================================================
template <class TreeTraits> class T_RPTree
{
public:
  
  typedef T_RPTree<TreeTraits> RPTree;
//  typedef T_RPTree_node<typename TreeTraits::Node_traits> Tree_node;
  typedef typename TreeTraits::Pruning_criterion_type Pruning_criterion;
  typedef typename Pruning_criterion::Representative Representative;
  
  
  typedef T_RPTree_node<typename TreeTraits::Node_traits,Representative> Tree_node;

  //typedef typename Tree_node::mixture_type mixture_type;
  
  typedef typename Tree_node::WP WP;

  typedef typename Tree_node::Dist_type Dist_type;


  typedef typename TreeTraits::Point_cloud_type       Point_cloud;
  typedef typename TreeTraits::Point_cloud_slice_type Point_cloud_slice;
  typedef typename TreeTraits::Splitter_functor_type          Splitter_functor;  
  typedef typename TreeTraits::Splitter_functor_type::Cut_geom          Cut_geometry;  
  typedef typename Point_cloud::Point_d       Point_d;
  typedef typename Point_cloud::Sym_Type       Sym_type;
  typedef typename Point_cloud::P0Dist_T       P0Dist_T;

  typedef typename Point_cloud::K Kernel;
  typedef typename Kernel::FT FT;
  typedef typename Kernel::Vector_d       Vector_d;
  typedef typename Kernel::Hyperplane_d		Hyperplane_d;

  typedef typename Point_cloud_slice::iterator PC_slice_iter;
  typedef typename Point_cloud_slice::point_d_iterator	point_d_iterator;

  typedef typename Point_cloud::size_type       size_type;

//  typedef typename Tree_node::Representative Representative;

//  typedef typename TreeTraits::Stop_criterion_functor_type          Stop_functor;  

  typedef std::list<Tree_node*> Nodeptr_list;
  typedef typename  Nodeptr_list::iterator Nodeptr_list_iter;

  
  typedef typename Point_cloud::tuple 			tuple;
  
  // for now, let's just use pointers as node(cell) ids
  typedef size_t CellIndex;
  typedef unsigned PartIndex;
  

  static unsigned bsize;//bucket size: size below which we do not split nodes

  
  
protected:
  Tree_node* root;
  
  ///number of Kpotufe partitions
  PartIndex numberOfPartitions;

  typedef boost::random::mt19937 RNGType;

  //random number generator shared among boost variate_generators
  static RNGType rng;

  static unsigned int dim;
  //JITTER
  static boost::variate_generator<RNGType &,boost::uniform_real<FT> >* bound_unif;
  
  //static boost::normal_distribution<FT>* norm_dist; 
  static boost::variate_generator<RNGType &,boost::normal_distribution<FT> > * bound_normal;
  //static CGAL::Random_points_on_sphere_d<Point_d>* random_unit_vec_gen; 

  //allowed error in diameter estimation, JDB's algorithm. default=0.0 means exact algorithm
  static double allowed_error_diam;

  regression_type regType;
  bool knownroot; //use P0Dist in root level : only makes sense for HISTO
  bool removeGlobal; //skip root node: only makes sense for HISTO

  P0Dist_T p0Dist;
  
  
public:

  

  Tree_node * get_root(){return root;}
  T_RPTree() {root=NULL;}
  ~T_RPTree() {if(root) _recursive_deallocate(root); }
  
  PartIndex getNumberOfPartitions(){
    return numberOfPartitions;
  }

  //free the slices and the subtrees
  void _recursive_deallocate(Tree_node* & node);
  //void recursive_deallocate();

  void _recursive_split(Tree_node* node);
  void recursive_split(Point_cloud& pc);

  ///See Kpotufe-Dasgupta's paper. Many splits are performed from each cell 
  void adaptiveRPtree(Point_cloud& pc, FT delta);

  static void set_allowed_error_diam (double error);

  //random number generator and dimension are static 
  static void init_random_and_dim(unsigned int dim, unsigned int seed);

  static void  getRNGState(std::stringstream & ss);
  static void  restoreRNGState(std::stringstream & ss);
  static Vector_d random_dir();

  static RNGType & getRNG(){return rng;}

  FT avg_diam(Nodeptr_list & node_list);

  //basic RPtree returns deepth of the subtree that is built
  int basicRPtree(Tree_node* node, FT target_diam);
  void coreRPtree(Tree_node* node, FT target_diam, FT delta);
  void recursive_add_leaves_to_partition(Tree_node* node_ptr,Nodeptr_list & node_list_i);
  int max_level(Nodeptr_list & node_list_i);
  void get_next(Tree_node* node_ptr, Nodeptr_list & node_list_i, int i);
  void get_next_part(Nodeptr_list & node_list_i_minus_1, Nodeptr_list & node_list_i, int i);
  void print_info(Nodeptr_list & node_list_i_minus_1, int im1);
  void summary(FT delta);
  int check_auto_stop(FT delta,FT sq_avgdiam_0,Nodeptr_list & node_list_i_minus_1,Nodeptr_list & node_list_i );
  FT auto_crit_codelength(FT delta, bool ML);


  ///returns an index corresponding to the cell to which the query point belongs in the given partition (specified by an index too)
  CellIndex classifyKpo(PartIndex pi, Point_d query);
  CellIndex recursive_classifyKpo(Tree_node* node,PartIndex pi, Point_d query);
  
  ///This function receives a query point and returns by a ref parameter the list of corresponding representatives at each level of the tree starting from the root (.front).
  //////It returns the distance to the deepest representative (same as representative_list.back().distance(query) )
  template <class seqRepContainer>
  void classify(Point_d query, seqRepContainer & representative_list);
  
  template <class seqRepContainer>
  void recursive_classify(Tree_node * node,Point_d query, seqRepContainer& representative_list);

  //compute codelength according to context tree weighting. Tree should be balanced, but i am not sure if it is mandatory
  //FT CTW_codelength();

  //this function is based on the data used to build the RPTREE
  //FT recursive_CTW_codelength(Tree_node* node, int level);


  ///knownroot : to be set with init function. knownroot == true : first level is skipped. doesn't make sense to learn global proportion if it's known. ==false : normal CTW
  //this function is based on the data used to compute the prob of the whole seq based on CTW
  //sets a posteriori probs in each node
  WP CTW_prob();//bool removeGlobal, bool knownroot);//bool only_kpo=false,int min_level=0);

  //this function is based on the data used to compute the prob of the subseq falling in this node, based on CTW
  //sets a posteriori probs in each node
  WP recursive_CTW_prob(Tree_node* node, int level ,WP P0Prob);//, bool knownroot, bool globalProb );//WP MLProb, bool only_kpo, int min_level);

  //this function updates the graph structure with the a posteriori probs as weights,
  //treeIndx indicates to which tree correspond the probabilities (managed by CTW2)
  //a better design would be to provide some kind of view of cwg that just allows to update the part corresponding to appropriate tree
  template <class NodeIdType, class ProbType>
  void compute_CTW_apost_CondProbs(Complete_weighted_graph< NodeIdType, ProbType> & cwg,unsigned int treeIndx );
  
  template <class NodeIdType, class ProbType>
  void recursive_compute_CTW_apost_CondProbs(Tree_node* node, WP probOfGettingHere, Complete_weighted_graph<NodeIdType, ProbType> & cwg, unsigned int treeIndx );


  template <class NodeIdType, class ProbType>
  void compute_votes(Complete_weighted_graph< NodeIdType, ProbType> & cwg);
  
  template <class NodeIdType, class ProbType>
  void recursive_compute_votes(Tree_node* node, Complete_weighted_graph<NodeIdType, ProbType> & cwg);

  
  //this function updates the graph structure with the a posteriori probs as weights,
  //each edge gets the sum of the posterior probabilities of the cells in which the nodes are contained
  //weighted by the total expected gain of the two points in the tree (rationale: the tree was able to find some difference there)
  template <class NodeIdType, class ProbType>
  void compute_CTW_apost_CondProbs_weighted_by_expecGain(Complete_weighted_graph< NodeIdType, ProbType> & cwg);
  
  template <class NodeIdType, class ProbType>
  void recursive_compute_CTW_apost_CondProbs_weighted_by_expecGain(Tree_node* node, WP probOfGettingHere, Complete_weighted_graph<NodeIdType, ProbType> & cwg );
  
  
  void computeGainContribution();

  void recursive_computeGainContribution(Tree_node* node);

  
  
  //compute expected gain for each point using this tree
  //saved in global Point_cloud structure (tuple get<6>), will be overwritten if this function is called by another tree instance
  //it's an estimation of KL divergence : D(P(L|Z)||P(L)) = sum_l P(l|Z) log (P(l|Z) / P(l) ) 
  void computeExpectedGainPerPoint(bool do_switch);

  
  //WP recursive_CTW_parasites_weight(Tree_node* node, int level);

  //mpfr::mpreal CTW_prob_mpfr_known_root_unif();
  //mpfr::mpreal CTW_prob_mpfr_known_root();
  
  //dont't use A0, only use A1,A2,... skip nodes not belonging to any partition
  //mpfr::mpreal CTW_prob_mpfr_no_root_only_kpo();

  //mpfr::mpreal CTW_prob_mpfr_only_kpo();

  //mpfr::mpreal CTW_prob_mpfr_deeper_levels(int min_level);

  
  //don't use KT on root node since it corresponds to the null hypothesis
  /// just skips root node
  //this function is based on the data set used to build the rptree 
  //WP CTW_prob_no_root();


  //initializes no_split_prob so as to get a uniform probability over the whole set of trees
  //see paper "Maximum a Posteriori probability models" Willems et al.
  void CTW_unif_weighting_init(Tree_node * node_ptr);
  ///natural weighting:0.5 for nodes at depth<D, 1 otherwise
  void CTW_natural_weighting_init(Tree_node * node_ptr);//, bool removeGlobal

  //mpfr::mpreal recursive_CTW_prob_mpfr(Tree_node* node, int level, mpfr::mpreal MLProb=mpfr::mpreal(-1) , bool only_kpo=false, int min_level=0);



  ///SEQUENTIAL CTW learning and predicting
  ///INITIALIZATION REQUIRED
  ///update says if symbol sym should be processed(learned) after predicting, or just predict
  ///knownroot matters only if update is true (to know whether  root node should be updated or not)
  WP CTW_prob_symbol(bool update, Point_d & ctxt, unsigned sym);

  ///SEQUENTIAL CTW learning and predicting
  ///update says if symbol sym should be processed(learned) after predicting, or just predict
  WP recursive_CTW(bool update, Tree_node* node, Point_d & ctxt, unsigned sym);

  ///Initialization for sequential CTW
  void initialize_SEQCTW(unsigned int alphabet_size, vector<WP> & P0Dist);
  void recursive_initialize_SEQCTW(Tree_node* node,unsigned int alphabet_size, vector<WP> & P0Dist);


  ///Initialization for sequential CTW or CTS
  ///switching=CTS=1 for switching, otherwise weighting
  void initialize_SEQCT(int switching, unsigned int alphabet_size,bool rmoveGlobal, bool knwnroot, vector<WP> & P0Dist,regression_type regType){
    initializeEstimatorType(regType,knwnroot, rmoveGlobal );
    if(switching){
      if(removeGlobal)
	cout<<"WARNING: removeGlobal is ignored for sequential CTS"<<endl;
      initialize_SEQCTS(alphabet_size, P0Dist);
    }else
      initialize_SEQCTW(alphabet_size, P0Dist);
  }


  void initializeEstimatorType(regression_type regTyp,bool knwnroot,bool rmoveGlobal ){
    if((regTyp!=HISTO)&&(knwnroot || rmoveGlobal)){
      std::cerr<<"WARNING: knownroot and removeGlobal only make sense with histogram kind of estimation"<<std::endl;
      //exit(1);
    }
    regType=regTyp;
    knownroot=knwnroot; //use P0Dist in root level : only makes sense for HISTO
    removeGlobal=rmoveGlobal; //skip root node: only makes sense for HISTO
  }
  
  ///SEQUENTIAL CTW or CTS learning and predicting
  ///switching=CTS=1 for switching, otherwise weighting
  ///WARNING: removeGlobal is ignored for CTS
  WP CT_prob_symbol(int switching, bool update, Point_d & ctxt, unsigned sym){//, bool removeGlobal, bool knownroot
    if(switching)
      return CTS_prob_symbol(update, ctxt, sym);
    else
      return CTW_prob_symbol(update, ctxt, sym);

  }



  ///This function prunes the tree according to the pruning criterion defined in treeTraits
  FT prune();
  
  FT recursive_prune(Tree_node* node, int level);

  ///This function calculates total leaf cost without internal nodes cost
  FT total_leaf_cost();

  FT recursive_total_leaf_cost(Tree_node* node);
  
  //void get_codebook(std::list<std::pair<Point_d,FT> > & wcodebook);

  //void recursive_get_codebook(Tree_node* node, std::list<std::pair<Point_d,FT> > & wcodebook, int level);

  //  void shuffle_population_ids();
  
  ///undoes pruning
  void reset_pruning();

  void recursive_reset_pruning(Tree_node* node);
  
  double RP_KS();
  void RP_KS_acc(std::vector<size_type> & v_indx0,std::vector<size_type> & v_indx1, size_type start );
  static double RP_KS_pvalue(std::vector<size_type> & v_indx0,std::vector<size_type> & v_indx1);



  //update says if symbol sym should be processed(learned) after predicting, or just predict
    WP recursive_CTS(bool update, Tree_node* node, Point_d & ctxt, unsigned sym, size_type n, int level);//,  bool only_kpo, int min_level);
  //void CTS_process(Point_d & ctxt, int pop);

  WP predict_CTS(Point_d & c, unsigned sym);

  unsigned classify_CTS(Point_d & c);

  void recursive_initialize_SEQCTS(Tree_node* node,unsigned int alphabet_size,vector<WP> & P0Dist, int level);

  void initialize_SEQCTS(unsigned int alphabet_size, vector<WP> & P0Dist);


  ///SEQUENTIAL CTS learning and predicting
  ///INITIALIZATION REQUIRED
  ///update says if symbol sym should be processed(learned) after predicting, or just predict
  ///knownroot matters only if update is true (to know whether  root node should be updated or not)
  ///I don't know how to take care of removeGlobal sequentially (not really important. i think)
  /// n is maintained internally
  WP CTS_prob_symbol(bool update, Point_d & ctxt, unsigned sym); //, bool knownroot, bool removeGlobal, 



  //FT CTS_codelength(Point_cloud& pc, bool known_root=true,bool only_kpo=false, int min_level=0);


  ///removeGlobal=true => remove unconditional model with no switch  
  WP CTS_prob(Point_cloud& pc);//, bool removeGlobal, bool knownroot,bool only_kpo=false, int min_level=0);


  WP alpha(size_type n);

  ///logically prune acccording to internal/leaf posterior
  void logical_CTS_prune();
  void recursive_logical_CTS_prune(Tree_node* node);

  Dist_type recursive_predict_CTS_MAP(Tree_node* node, Point_d & c);
  Dist_type predict_CTS_MAP(Point_d & c);
  
  void buildFromTreeFile(std::string & input_tree_fname, Point_cloud& pc);
  size_type recursive_buildFromTreeFile(Tree_node*& nodePtr, size_type left_bound ,std::istream & input_tree_stream, Point_cloud& pc);

  void saveClusters(std::string & ofname);  
  void recursive_saveClusters(Tree_node* nodePtr, std::ofstream & fp, size_type & clusterId );  
  
  //returns p-value using chi2, an option could be added to use multinomial
  FT GTest();
  //returns part of the statistic coming from subtree node_ptr 
  FT recursive_GTest(Tree_node* nodePtr,size_type & number_of_cells);


  FT naturalPrune();
  FT recursive_naturalPrune(Tree_node* node);
  
  FT DTPrune();
  FT recursive_DTPrune(Tree_node* node);

  FT fisherTest();
  void recursive_makeFisherTable(Tree_node* node_ptr,std::list<typename Point_cloud_slice::CountVec> & table);
  
  void update_dr_counts(Point_d & ctxt, Sym_type sym, int val);
  void recursive_update_dr_counts(Tree_node* node,Point_d & ctxt, Sym_type sym, int val);
  
  
  //used for 
  void setP0Dist(P0Dist_T & _p0Dist){
    p0Dist=_p0Dist;
  }
  
  WP dr_counterBasedCTW();
  
  WP recursive_dr_counterBasedCTW(Tree_node* node);
  
};




//i===============================================================================



template <class TreeTraits> 
  typename T_RPTree<TreeTraits>::WP T_RPTree<TreeTraits>::dr_counterBasedCTW(){
    
  CGAL_precondition(root!=NULL);

   return recursive_dr_counterBasedCTW(root);
    
  }
  
template <class TreeTraits> 
  typename T_RPTree<TreeTraits>::WP T_RPTree<TreeTraits>::recursive_dr_counterBasedCTW(Tree_node* node_ptr){
    CGAL_precondition(node_ptr!=NULL);

  WP leaf_prob;
 
   if(node_ptr==root){
    leaf_prob= node_ptr->dr_uncondProb(p0Dist);
  }else
    leaf_prob= node_ptr->dr_KTProb() ;
    
  WP weighted_prob=WP(0);

  if((node_ptr->left!=NULL)&&(node_ptr->right!=NULL)){

    WP left_prob=recursive_dr_counterBasedCTW(node_ptr->left);
    WP right_prob=recursive_dr_counterBasedCTW(node_ptr->right);

    weighted_prob= leaf_prob*(node_ptr->no_split_prob) + left_prob*right_prob*(WP(1.)-node_ptr->no_split_prob);
    double w =weighted_prob.getWeightProb(); 
    if((w<0)||(w>1))
      std::cerr<<"something's wrong"<<std::endl;

    return weighted_prob;
  }else
    return leaf_prob;
   

}



template <class TreeTraits> 
void T_RPTree<TreeTraits>::update_dr_counts(Point_d & ctxt, Sym_type sym, int val){
    CGAL_precondition(root!=NULL);
    recursive_update_dr_counts(root,ctxt,sym, val);
}

template <class TreeTraits> 
void T_RPTree<TreeTraits>::recursive_update_dr_counts(Tree_node* node,Point_d & ctxt, Sym_type sym, int val){
    CGAL_precondition(node!=NULL);
    
    node->dr_counts[sym]+=val;
    
    if((node->left!=NULL) && (node->right!=NULL)){
      if(node->cut_geom->oriented_side(ctxt)<=0){
        recursive_update_dr_counts(node->left,ctxt,sym,val);
      }else{
        recursive_update_dr_counts(node->right,ctxt,sym,val);
      }
    }

}



#include <boost/math/distributions/chi_squared.hpp>

template <class TreeTraits> 
typename T_RPTree<TreeTraits>::FT T_RPTree<TreeTraits>::GTest(){
  CGAL_precondition(root!=NULL);
  
  size_type number_of_cells = 0;
  FT g = 2. * recursive_GTest(root,number_of_cells);
  
  //degrees of freedom
  FT degf = (root->slice->get_whole_pc().get_number_of_pops() - 1) * (number_of_cells - 1);
  FT pchisq_for_f;
  if(degf>0){
    boost::math::chi_squared_distribution<FT> pchisq(degf);
    pchisq_for_f =  boost::math::cdf(pchisq,g);
  }else
    pchisq_for_f =  0.;
  
  return 1 - pchisq_for_f;
}  
 
//returns part of the statistic coming from subtree node_ptr 
template <class TreeTraits> 
typename T_RPTree<TreeTraits>::FT T_RPTree<TreeTraits>::recursive_GTest(Tree_node* node_ptr,size_type & number_of_cells){
  CGAL_precondition(node_ptr!=NULL);
  if(node_ptr->pruned){
    
    number_of_cells ++;
    //here we distribute the stat among the points in the cell
    typedef typename Point_cloud_slice::CountVec CountVec;
    CountVec cellCounts;
    CountVec globalCounts;
    
    node_ptr->slice->getPopIdCounts(cellCounts);
    root->slice->getPopIdCounts(globalCounts);
    FT n = root->slice->size();
    FT ncell = node_ptr->slice->size();
    
    FT cell_stat=0.;
    for(unsigned a=0;a<cellCounts.size();a++)
      if(cellCounts[a])  //0 log 0 =0
        cell_stat += (FT)cellCounts[a] * log(n * (FT)cellCounts[a] / ((FT)globalCounts[a] * ncell) );
    
    FT stat_per_point = cell_stat/ncell;
    for(typename Point_cloud_slice::iterator p=node_ptr->slice->begin(); p!=node_ptr->slice->end(); p++)
      p->template get<6>()[0] += stat_per_point;  //we add because an average over trees is done (normalized later)
  
    return cell_stat;
    
  }else if((node_ptr->left!=NULL) && (node_ptr->right!=NULL)){
    return recursive_GTest(node_ptr->left,number_of_cells) +  recursive_GTest(node_ptr->right,number_of_cells);
  }

  return -1;
}



template <class TreeTraits> 
typename T_RPTree<TreeTraits>::FT T_RPTree<TreeTraits>::fisherTest(){
  CGAL_precondition(root!=NULL);
  
  typedef std::list<typename Point_cloud_slice::CountVec> Table;
  Table t;
  recursive_makeFisherTable(root,t);
  

  //iterate over t and put in R table
  RInside & R=RInside::instance();
  size_type nrows=t.size();
  size_type ncols=t.front().size();

  Rcpp::NumericVector deleteme(5);

  Rcpp::NumericMatrix M(nrows,ncols);
  
  typename Table::iterator it=t.begin();
  
  for(size_type i=0;i<nrows;i++){
    for(size_type j=0;j<ncols;j++)
      M(i,j)=(*it)[j];
      it++;
  }
  R["table"]=M;
  
  std::string str= "fisher.test(table)$p.value\n";
  
  double pvalue= Rcpp::as< double > (R.parseEval(str));

    
  return pvalue;
  
  
}  

template <class TreeTraits> 
void T_RPTree<TreeTraits>::recursive_makeFisherTable(Tree_node* node_ptr,std::list<typename Point_cloud_slice::CountVec> & table){
  CGAL_precondition(node_ptr!=NULL);
  if(node_ptr->pruned){
    
    typename Point_cloud_slice::CountVec cellCounts;
    
    node_ptr->slice->getPopIdCounts(cellCounts);
    
    table.push_back(cellCounts);
    
  }else if((node_ptr->left!=NULL) && (node_ptr->right!=NULL)){
    recursive_makeFisherTable(node_ptr->left,table);
    recursive_makeFisherTable(node_ptr->right,table);
  }


}




template <class TreeTraits> 
void T_RPTree<TreeTraits>::computeGainContribution(){
  CGAL_precondition(root!=NULL);
  recursive_computeGainContribution(root);
}


// template <class TreeTraits> 
// void T_RPTree<TreeTraits>::recursive_computeGainContribution(Tree_node* node_ptr){
//     CGAL_precondition(node_ptr!=NULL);
//     
//     if(node_ptr->pruned){
//     //here we distribute the gain with respect to global dist among the points in the cell
//       typedef typename Point_cloud_slice::CountVec CountVec;
//       CountVec cellCounts;
//       node_ptr->slice->getPopIdCounts(cellCounts);
//       FT avg_cost_per_point = node_ptr->leaf_cost/node_ptr->slice->size();
//       for(typename Point_cloud_slice::iterator p=node_ptr->slice->begin(); p!=node_ptr->slice->end(); p++)
//         p->template get<6>()[0] += avg_cost_per_point;  //we add because an average over trees is done (normalized later)
//     }else if((node_ptr->left!=NULL) && (node_ptr->right!=NULL)){
//       recursive_computeGainContribution(node_ptr->left);
//       recursive_computeGainContribution(node_ptr->right);
//     }
// }



template <class TreeTraits> 
void T_RPTree<TreeTraits>::recursive_computeGainContribution(Tree_node* node_ptr){
    CGAL_precondition(node_ptr!=NULL);
    
    if(node_ptr->pruned){
    //here we distribute the gain with respect to global dist among the points in the cell
      typedef typename Point_cloud_slice::CountVec CountVec;
      CountVec cellCounts;
      node_ptr->slice->getPopIdCounts(cellCounts);
      FT leaf_uncond_cost=uncondCodelength<CountVec,FT,WP>(cellCounts,node_ptr->slice->get_whole_pc().get_P0Dist());
      FT avg_gain_per_point = (leaf_uncond_cost - node_ptr->cost)/node_ptr->slice->size();
      for(typename Point_cloud_slice::iterator p=node_ptr->slice->begin(); p!=node_ptr->slice->end(); p++)
        p->template get<6>()[0] += avg_gain_per_point;  //we add because an average over trees is done (normalized later)
    }else if((node_ptr->left!=NULL) && (node_ptr->right!=NULL)){
      recursive_computeGainContribution(node_ptr->left);
      recursive_computeGainContribution(node_ptr->right);
    }
}





template <class TreeTraits> 
void T_RPTree<TreeTraits>::saveClusters(std::string & ofname){
  std::ofstream fp;
  fp.open(ofname.c_str(), std::ios::out);
  if (! fp.good()){
    std::cerr << "Fatal error: Cannot open file <" << ofname << ">\n";
    exit(EXIT_FAILURE);
  }

  size_type clusterId=0;  //global variable to count clusters

  recursive_saveClusters(root,fp,clusterId);

}

template <class TreeTraits> 
void T_RPTree<TreeTraits>::recursive_saveClusters(Tree_node* nodePtr, std::ofstream & fp, T_RPTree<TreeTraits>::size_type & clusterId ){
  CGAL_precondition(nodePtr!=NULL);
  if(((nodePtr->left==NULL) && (nodePtr->right==NULL)) || nodePtr->pruned) {//leaf
    for(typename Point_cloud_slice::iterator p=nodePtr->slice->begin(); p!=nodePtr->slice->end(); p++)
      fp << p->template get<7>() << " " << clusterId << std::endl; 
    clusterId++;
  }else{
    recursive_saveClusters(nodePtr->left, fp , clusterId);
    recursive_saveClusters(nodePtr->right, fp , clusterId);
  }

  
}


template <class TreeTraits> 
void T_RPTree<TreeTraits>::buildFromTreeFile(std::string & input_tree_fname, Point_cloud& pc){
  CGAL_precondition(pc.get_size() == 0);
  CGAL_precondition(root==NULL);
  
  std::ifstream fp;
  fp.open(input_tree_fname.c_str(), std::ios::in);
  if (! fp.good()){
    std::cerr << "Fatal error: Cannot open file <" << input_tree_fname << ">\n";
    exit(EXIT_FAILURE);
  }

  recursive_buildFromTreeFile(root,0,fp,pc);

  char c;
  
  if(fp>>c){
    std::cerr << "recursive_buildFromTreeFile: something's wrong. file has not been totally consumed:"<<c<<" \n";
    exit(EXIT_FAILURE);
  }

  
}

//file format
//nodetype 1=internal , 0=leaf
//if leaf, follows id and population
//builds subtree from nodePtr and returns the number of points contained
//builds point_cloud at the same time
template <class TreeTraits> 
typename T_RPTree<TreeTraits>::size_type T_RPTree<TreeTraits>::recursive_buildFromTreeFile(Tree_node* & nodePtr, size_type from_bound ,std::istream & input_tree_stream, Point_cloud& pc){
  CGAL_precondition(nodePtr==NULL);
  //if we are here, there should be something to read (one node to be created)
  if(input_tree_stream.eof()){
    std::cerr << "recursive_buildFromTreeFile: Missing data in istream \n";
    exit(EXIT_FAILURE);
  }
  unsigned  nodeType ;//0=leaf,1=internal
  //char c[2];
  //input_tree_stream.read (c, 1);
  //nodeType = atoi(c) ;
  input_tree_stream >> nodeType;

  nodePtr = new Tree_node();
  
  Point_cloud_slice * slice = new Point_cloud_slice(pc); 
  nodePtr->set_slice(slice);
  
  if(nodeType){ //internal
    size_type n_left =  recursive_buildFromTreeFile(nodePtr->left, from_bound, input_tree_stream, pc);
    size_type n_right =  recursive_buildFromTreeFile(nodePtr->right, from_bound+n_left, input_tree_stream, pc);
    //bounds: _beg=first element, _end=last element
    slice->set_bounds_of_slice(from_bound,from_bound+n_left+n_right-1);
    return n_left+n_right;

  }else{ //leaf
    //just stop here and set
    nodePtr->left=nodePtr->right=NULL;
    //read and insert symbol in pc
    //input_tree_stream.read (c, 1);
    //nodeType = atoi(c) ;
    typename Point_cloud::NodeIdType id;
    input_tree_stream >> id;

    input_tree_stream >> nodeType;

    if(nodeType>1){
      std::cerr << "recursive_buildFromTreeFile: bad nodeType in file \n";
      exit(EXIT_FAILURE);
    }
    
    typename Point_cloud::tuple t;
    t.template get<3>()=nodeType; 
    t.template get<7>()=id; 
    
    pc.add_tuple(t);
    //bounds: _beg=first element, _end=last element
    slice->set_bounds_of_slice(from_bound,from_bound);
    return 1;
  }
 
  
}




template <class TreeTraits> 
void T_RPTree<TreeTraits>::computeExpectedGainPerPoint(bool do_switch){//, bool removeGlobal,    bool knownroot
    //expected gain per point for CTW if do_switch=false, otherwise for CTS
    
    Point_cloud& pc = root->get_whole_pc();
    unsigned int alphabet_size= pc.get_number_of_pops();
    
//     vector<WP> P0Dist(alphabet_size);
//     for(unsigned s=0;s<alphabet_size;s++)
//       P0Dist[s]= WP(pc.getCounts()[s])/WP(pc.get_size());

    //NOW WE CONSIDER THE DISTRIBUTION THAT GENERATED THE RANDOM SEQUENCE
    vector<WP> P0Dist = pc.get_P0Dist();

    
    for(typename Point_cloud::iterator it= pc.get_begin();it!=pc.get_end();it++){

      double expec_gain=0;

      //compute prob for each symbol in each context given by given point clouds
      for(unsigned int sym=0;sym<alphabet_size;sym++){
      
	//update=false, we are not learning here
	//removeGlobal not really relevant since, during training,
	// posterior has been updated to be consistent with this option
	WP sym_prob=CT_prob_symbol(do_switch,false, it->template get<0>(),  sym); //, removeGlobal,   knownroot);

	WP P0prob_sym=P0Dist[sym];
	
	//contribution to expected gain
	expec_gain+=sym_prob.getWeightProb() * (log2(sym_prob)-log2(P0prob_sym));
      
      }
      it->template get<6>().resize(1,expec_gain);//just the expected gain=KL divergence

    }

}

template <class TreeTraits>
template <class NodeIdType, class ProbType>
void T_RPTree<TreeTraits>::compute_CTW_apost_CondProbs_weighted_by_expecGain(Complete_weighted_graph< NodeIdType, ProbType> & cwg){//,bool removeGlobal, bool knownroot){
    CGAL_precondition(root!=NULL);
    computeExpectedGainPerPoint(false, removeGlobal, knownroot);//false = CTW
    recursive_compute_CTW_apost_CondProbs_weighted_by_expecGain(root,WP(1),cwg); //WP(1) because it's conditioned on the tree
  
}

template <class TreeTraits>
template <class NodeIdType, class ProbType>
void T_RPTree<TreeTraits>::recursive_compute_CTW_apost_CondProbs_weighted_by_expecGain(Tree_node* node, WP probOfGettingHere, Complete_weighted_graph<NodeIdType, ProbType> & cwg ){
    CGAL_precondition(node!=NULL);

    //all undirected pairs in the node
    for(typename Point_cloud_slice::iterator p=node->slice->begin(); p!=node->slice->end(); p++)
        for(typename Point_cloud_slice::iterator p2=p+1; p2!=node->slice->end(); p2++){
	    if(node==root)//every pair belongs to the root node, normalizer is per tree, so we need to compute it only once
	      cwg.addNormalizer(p->template get<7>(), p2->template get<7>(),WP(p->template get<6>()[0] + p2->template get<6>()[0] ));
	    cwg.addProb(0, p->template get<7>(), p2->template get<7>(), //treeIndx=0 dummy value, not needed 
			probOfGettingHere*(node->leaf_posterior_CTW * WP(p->template get<6>()[0] + p2->template get<6>()[0] )     ));
	}
    if((node->left!=NULL) && (node->right!=NULL) ) {
        recursive_compute_CTW_apost_CondProbs_weighted_by_expecGain(node->left,probOfGettingHere*(WP(1)-node->leaf_posterior_CTW),cwg);
        recursive_compute_CTW_apost_CondProbs_weighted_by_expecGain(node->right,probOfGettingHere*(WP(1)-node->leaf_posterior_CTW),cwg);
    }
  
}




template <class TreeTraits>
template <class NodeIdType, class ProbType>
void T_RPTree<TreeTraits>::compute_CTW_apost_CondProbs(Complete_weighted_graph< NodeIdType, ProbType> & cwg , unsigned int treeIndx){
    CGAL_precondition(root!=NULL);
    recursive_compute_CTW_apost_CondProbs(root,WP(1),cwg,treeIndx); //WP(1) because it's conditioned on the tree
}

template <class TreeTraits>
template <class NodeIdType, class ProbType>
void T_RPTree<TreeTraits>::recursive_compute_CTW_apost_CondProbs(Tree_node* node, WP probOfGettingHere, Complete_weighted_graph<NodeIdType, ProbType> & cwg ,unsigned int treeIndx) {
    CGAL_precondition(node!=NULL);

    //all undirected pairs in the node
    for(typename Point_cloud_slice::iterator p=node->slice->begin(); p!=node->slice->end(); p++)
        for(typename Point_cloud_slice::iterator p2=p+1; p2!=node->slice->end(); p2++)
            cwg.addProb(treeIndx, p->template get<7>(), p2->template get<7>(), probOfGettingHere*(node->leaf_posterior_CTW));

    if((node->left!=NULL) && (node->right!=NULL) ) {
        recursive_compute_CTW_apost_CondProbs(node->left,probOfGettingHere*(WP(1)-node->leaf_posterior_CTW),cwg,treeIndx);
        recursive_compute_CTW_apost_CondProbs(node->right,probOfGettingHere*(WP(1)-node->leaf_posterior_CTW),cwg,treeIndx);
    }
}

template <class TreeTraits>
template <class NodeIdType, class ProbType>
void T_RPTree<TreeTraits>::compute_votes(Complete_weighted_graph< NodeIdType, ProbType> & cwg){
    CGAL_precondition(root!=NULL);
    recursive_compute_votes(root,cwg); 
}

template <class TreeTraits>  
template <class NodeIdType, class ProbType>
void T_RPTree<TreeTraits>::recursive_compute_votes(Tree_node* node, Complete_weighted_graph<NodeIdType, ProbType> & cwg){
    CGAL_precondition(node!=NULL);

    if((node->left!=NULL) && (node->right!=NULL) && !(node->pruned) ) {
        recursive_compute_votes(node->left,cwg);
        recursive_compute_votes(node->right,cwg);
    }else
      //all undirected pairs in the node
      for(typename Point_cloud_slice::iterator p=node->slice->begin(); p!=node->slice->end(); p++)
        for(typename Point_cloud_slice::iterator p2=p+1; p2!=node->slice->end(); p2++)
          cwg.addVote(p->template get<7>(), p2->template get<7>());

  
}


template <class TreeTraits> 
typename T_RPTree<TreeTraits>::WP T_RPTree<TreeTraits>::CTW_prob_symbol(bool update, Point_d & ctxt, unsigned sym){//, bool removeGlobal, bool knownroot){
  CGAL_precondition(root!=NULL);

  return recursive_CTW(update, root, ctxt, sym);
}

template <class TreeTraits> 
typename T_RPTree<TreeTraits>::WP T_RPTree<TreeTraits>::recursive_CTW(bool update, Tree_node* node, Point_d & ctxt, unsigned sym){//,bool removeGlobal, bool knownroot){
  CGAL_precondition(node!=NULL);
  
  //be careful of the misleading name: 
  // in the standard CTW algorithm it is KT
  // for knownroot, at level 0, prob_KT_next is P0Dist[sym]
  WP prob_KT_next=node->leafDist(sym,regType,ctxt);

  WP sym_prob;//value to be returned

  if((node->left==NULL) && (node->right==NULL) ){

    sym_prob = prob_KT_next;
     
  }
  //RECURSIVE CASE
  else{
    
    WP child_sym_prob;

    if(node->cut_geom->oriented_side(ctxt)<=0){
      child_sym_prob = recursive_CTW(update,node->left,ctxt,sym);
    }else{
      child_sym_prob = recursive_CTW(update,node->right,ctxt,sym);
    }


    sym_prob = node->leaf_posterior_CTW*prob_KT_next + (WP(1)-node->leaf_posterior_CTW)*child_sym_prob;

  }



  if(update){
    
    node->push_back_seenPoints(ctxt,sym);
    
    node->prob_KT*=prob_KT_next;//cumulated KT in this node
    node->prob[CTW]*=sym_prob;//cumulated CTW in this node
    
    //now update counts and dist
    node->cell_counts[sym]++;
    if(!(knownroot && (node==root)))
      for(unsigned i=0;i<node->leaf_dist.size();i++)
	node->leaf_dist[i]= seqKTEstimator<WP>(node->cell_counts,i);

    //update posterior (otherwise it is always equal to the initial prior:1 for leaf, 0 for root)
    if(!( ((node->left==NULL) && (node->right==NULL)) || (removeGlobal&&(node==root)) ) ){
      
      node->leaf_posterior_CTW=node->no_split_prob*node->prob_KT / 
	(node->no_split_prob*node->prob_KT 
	 + (WP(1)-node->no_split_prob)*node->left->prob[CTW] * node->right->prob[CTW]); 

    }
    
   }
    
  return sym_prob;
  
}


//P0Dist corresponds to P0-distribution (knownroot) 
template <class TreeTraits> 
void T_RPTree<TreeTraits>::initialize_SEQCTW(unsigned int alphabet_size, vector<WP> & P0Dist){//,bool removeGlobal, bool knownroot
  CGAL_precondition(root!=NULL);
  CTW_natural_weighting_init(root);//,removeGlobal,no_split_prob is initialized here
  recursive_initialize_SEQCTW(root,alphabet_size, P0Dist);//,removeGlobal,knownroot
}


//P0Dist corresponds to P0-distribution (knownroot)
template <class TreeTraits> 
void T_RPTree<TreeTraits>::recursive_initialize_SEQCTW(T_RPTree<TreeTraits>::Tree_node* node,unsigned int alphabet_size, vector<WP> & P0Dist){//,bool removeGlobal, bool knownroot
  CGAL_precondition(node!=NULL);

  node->pruned=((node->left==NULL) && (node->right==NULL) );
  node->prob[CTW]=1.0;//cumulated CTW prob in the node
  node->prob_KT=1.0;//cumulated KT prob in the node
  //node->prob_P0=1.0; not used: this was to mix with P0 everywhere
  node->cell_counts.assign(alphabet_size,0);

  node->seenPoints.clear();
  node->seenPoints.reserve(node->slice->size());
  
  
  if(knownroot && (node==root))// in this case, replace KT by P0  
    node->leaf_dist=P0Dist;
  else
    node->leaf_dist.assign(alphabet_size,1.0/(double)alphabet_size);
  
  if((node->left!=NULL) && (node->right!=NULL) ){
    recursive_initialize_SEQCTW(node->left,alphabet_size, P0Dist);
    recursive_initialize_SEQCTW(node->right,alphabet_size, P0Dist);
    //node->no_split_prob=(removeGlobal&&(node==root)?WP(0):WP(0.5)); //removeGlobal=root is skipped
  }//else//leaf node= no split 
    //node->no_split_prob=WP(1);
    

  node->leaf_posterior_CTW =node->no_split_prob; // posterior prob of this node being leaf, starts with the prior 



}



//P0Dist corresponds to P0-distribution (knownroot) 
template <class TreeTraits> 
void T_RPTree<TreeTraits>::initialize_SEQCTS(unsigned int alphabet_size, vector<WP> & P0Dist){//, bool knownroot
  CGAL_precondition(root!=NULL);
  recursive_initialize_SEQCTS(root,alphabet_size, P0Dist,0);//,knownroot
}


//SWITCH DIST
//P0Dist corresponds to P0-distribution 
template <class TreeTraits> 
void T_RPTree<TreeTraits>::recursive_initialize_SEQCTS(T_RPTree<TreeTraits>::Tree_node* node,unsigned int alphabet_size, vector<WP> & P0Dist, int level){//bool knownroot,
  CGAL_precondition(node!=NULL);

  node->pruned=((node->left==NULL) && (node->right==NULL) );
  node->prob[CTS]=1.0;
  node->prob_KT=1.0;
  //node->prob_P0=1.0; not used: this was to mix with P0 everywhere
  node->cell_counts.assign(alphabet_size,0);
  node->k=0.5;
  node->s=0.5;

  node->seenPoints.clear();
  node->seenPoints.reserve(node->slice->size());


  if(knownroot && (level==0))// in this case, replace KT by P0  
    node->leaf_dist=P0Dist;
  else
    node->leaf_dist.assign(alphabet_size,1.0/(double)alphabet_size);
  
  if((node->left!=NULL) && (node->right!=NULL) ){
    recursive_initialize_SEQCTS(node->left,alphabet_size, P0Dist, level+1);
    recursive_initialize_SEQCTS(node->right,alphabet_size, P0Dist, level+1);
  }

}

template <class TreeTraits> 
typename T_RPTree<TreeTraits>::WP T_RPTree<TreeTraits>::alpha(typename T_RPTree<TreeTraits>::size_type n){
  return WP(1.0)/WP(n);
}


//#include <numeric>


template <class TreeTraits> 
typename T_RPTree<TreeTraits>::WP T_RPTree<TreeTraits>::CTS_prob_symbol(bool update, Point_d & ctxt, unsigned sym){//, bool knownroot,bool removeGlobal, 
  CGAL_precondition(root!=NULL);

  size_type n=0;
  n= std::accumulate(root->cell_counts.begin(),root->cell_counts.end(),n)+1;
  //cerr<<n<<" ";
  return recursive_CTS(update, root, ctxt, sym,n ,0);
}




///PRECONDITION: recursive_initialize_CTS needs to be called first
///knownroot and n are irrelevant if update=false
///knownroot disabled
template <class TreeTraits> 
typename T_RPTree<TreeTraits>::WP T_RPTree<TreeTraits>::recursive_CTS(bool update, typename T_RPTree<TreeTraits>::Tree_node* node, typename T_RPTree<TreeTraits>::Point_d & c, unsigned sym, typename T_RPTree<TreeTraits>::size_type n , int level){//, bool only_kpo, int min_level){
  CGAL_precondition(node!=NULL);


  //be careful of the misleading name: 
  // in the standard CTS algorithm it is KT
  // in CTS_prime, node->prob_KT and prob_KT_next can be a mixture with P0
  // for knownroot prob_KT_next is P0Dist[sym]

  WP prob_KT_next=node->leafDist(sym,regType,c);
  

  /*else if(useP0Prob_everywhere){//here i need the posterior
    WP weighted_KT=node->prob_KT * WP(0.5);
    WP weighted_P0=node->prob_P0 * WP(0.5);
    WP P0_posterior_weight = weighted_P0 / ( weighted_KT + weighted_P0);  
    WP KT_posterior_weight = weighted_KT / ( weighted_KT + weighted_P0);  
    
    prob_KT_next= P0_posterior_weight * P0Dist[sym] + KT_posterior_weight * seqKTEstimator<WP>(node->cell_counts,sym);

    if(update)
      node->prob_P0*=P0Dist[sym];//update prob_P0
  }*/
  
  //else//standard thing
  //  prob_KT_next=seqKTEstimator<WP>(node->cell_counts,sym);


  if(update){
    node->push_back_seenPoints(c,sym);
    
    node->prob_KT*=prob_KT_next;
    //now update counts and dist
    node->cell_counts[sym]++;
    if(!(knownroot && (level==0)))
      for(unsigned i=0;i<node->leaf_dist.size();i++)
	node->leaf_dist[i]= seqKTEstimator<WP>(node->cell_counts,i);

  }
  
  if((node->left==NULL) && (node->right==NULL) ){// base case, no shrinking(pruning) should occur, it's safe to update it this way
    if(update)
      node->prob[CTS]*=prob_KT_next; //just KT

    return prob_KT_next; //BASE CASE=>done
     
  }
  //RECURSIVE CASE
  else{//save children's CTS_prob before recursive update (lt_n = <n , cts prob up to previous symbol)
    WP prob_CTS_child_lt_n; 

    //cout<<"left  previous:" <<prob_CTS_left_lt_n<<endl;
    //cout<<"right previous:"<<prob_CTS_right_lt_n<<endl;
    
    WP child_sym_prob, child_prob_up_to_n;

    if(node->cut_geom->oriented_side(c)<=0){
      prob_CTS_child_lt_n = node->left->prob[CTS];
      child_sym_prob = recursive_CTS(update,node->left,c,sym,n, level+1);//,only_kpo,min_level);
      child_prob_up_to_n = child_sym_prob * prob_CTS_child_lt_n;

    }else{
      prob_CTS_child_lt_n = node->right->prob[CTS];
      child_sym_prob = recursive_CTS(update,node->right,c,sym,n, level+1);//,only_kpo,min_level);
      child_prob_up_to_n = child_sym_prob * prob_CTS_child_lt_n;

    }

    //if(only_kpo && (node->belongs_to_partition.size()==0) || (level<min_level) )//skip this level
    //  node->prob_CTS = node->left->prob_CTS * node->right->prob_CTS;
    //else{//normal CTS stuff

    //WP z = (left? child_prob_up_to_n/ prob_CTS_left_lt_n : WP(1))*(!left? child_prob_up_to_n / prob_CTS_right_lt_n : WP(1));
    WP z= child_prob_up_to_n/ prob_CTS_child_lt_n;

    //cout<<"z:"<<z<<endl;
    //cout<<"node->k"<<node->k<<endl;
    //cout<<"node->s"<<node->s<<endl;
    
    WP prob_CTS_lt_n = node->prob[CTS];

    WP prob_CTS_up_to_n = node->k * prob_KT_next + node->s * z;

    if(update){
      node->prob[CTS] = prob_CTS_up_to_n;

      //now update weights
      
      //naive choice
      //unsigned long long total=0;
      //for(int i=0;i<node->cell_counts.size();i++)
      //  total+=node->cell_counts[i];
      //WP alpha_n_plus_1= alpha(total+1);
      
      WP alpha_n_plus_1= alpha(n+1);

      //cout<<"alpha_n_plus_1"<<alpha_n_plus_1<<endl;
      
      node->k = alpha_n_plus_1 * node->prob[CTS] + (WP(1.0)- WP(2.0)*alpha_n_plus_1)* node->k * prob_KT_next;
      node->s = alpha_n_plus_1 * node->prob[CTS] + (WP(1.0)- WP(2.0)*alpha_n_plus_1)* node->s * z;
      //cout<<"node->k"<<node->k<<endl;
      //cout<<"node->s"<<node->s<<endl;
      //}

    }

    return prob_CTS_up_to_n / prob_CTS_lt_n ;
  }


  
}


///PRECONDITION: recursive_initialize_CTS needs to be called first
///and then some learning is done with recursive_CTS (update=true)
template <class TreeTraits> 
typename T_RPTree<TreeTraits>::WP T_RPTree<TreeTraits>::predict_CTS(typename T_RPTree<TreeTraits>::Point_d & c, unsigned sym){
  CGAL_precondition(sym<=root->leaf_dist.size());
  //knownroot and n are irrelevant when update =false
  return recursive_CTS(false, root, c, sym, 0 , 0);
}

///PRECONDITION: recursive_initialize_CTS needs to be called first
///and then some learning is done with recursive_CTS (update=true)
///then it should be pruned by logical_CTS_prune
///returns the distribution of the MAP cell
template <class TreeTraits> 
typename T_RPTree<TreeTraits>::Dist_type T_RPTree<TreeTraits>::predict_CTS_MAP(typename T_RPTree<TreeTraits>::Point_d & c){
  return recursive_predict_CTS_MAP( root, c);
}


///returns the distribution of the MAP cell
template <class TreeTraits> 
typename T_RPTree<TreeTraits>::Dist_type T_RPTree<TreeTraits>::recursive_predict_CTS_MAP(typename T_RPTree<TreeTraits>::Tree_node* node, typename T_RPTree<TreeTraits>::Point_d & c){
  CGAL_precondition(node!=NULL);

  if(node->pruned)
    return node->leaf_dist;
  else 
    if((node->left==NULL) || (node->right==NULL) ){
      cerr<<"Inconsistent pruning"<<endl;
      exit(1);
    }
    else{
      if(node->cut_geom->oriented_side(c)<=0)//left
	return recursive_predict_CTS_MAP(node->left,c);
      else
	return recursive_predict_CTS_MAP(node->right,c);
    }
}



///PRECONDITION: recursive_initialize_CTS needs to be called first
///and then some learning is done with recursive_CTS (update=true)
template <class TreeTraits> 
unsigned T_RPTree<TreeTraits>::classify_CTS(typename T_RPTree<TreeTraits>::Point_d & c){
  CGAL_precondition(root!=NULL);

  WP max_prob=0;
  unsigned max_i=0;
  unsigned alphabet_size=root->leaf_dist.size();
  for(unsigned i=0;i<alphabet_size;i++){
    WP prob_i=predict_CTS(c,i);
    if(prob_i>max_prob){
      max_prob=prob_i;
      max_i=i;
    }
      
  }

  return max_i;
}


/*template <class TreeTraits> 
typename  T_RPTree<TreeTraits>::FT T_RPTree<TreeTraits>::CTS_codelength(Point_cloud& pc, bool known_root, bool only_kpo, int min_level){

  return (-log2(CTS_prob(pc, known_root, only_kpo, min_level))).toDouble(); 

  }*/

template <class TreeTraits> 
typename T_RPTree<TreeTraits>::WP T_RPTree<TreeTraits>::CTS_prob(Point_cloud& pc){//, bool removeGlobal, bool known_root, , bool only_kpo, int min_level){
  //std::cout<<"Shuffling pop before CTS calculation"<<std::endl;
  CGAL_precondition(root!=NULL);


  unsigned int alphabet_size= pc.get_number_of_pops();
 
  size_type n;
  
    ////CTS_PRIME
  /*    recursive_initialize_CTS(root, alphabet_size);

  n=1;

  for(typename Point_cloud::iterator it= pc.get_begin();it!=pc.get_end();it++){
    if((it->template get<3>()<0)||(it->template get<3>()>=alphabet_size)){
      cerr<<"Wrong symbol:"<<it->template get<3>()<<endl; 
      exit(1);
    }
    WP MLProb = WP(pc.getCounts()[it->template get<3>()])/WP(pc.get_size());


    recursive_CTS_knownroot_process(root, it->template get<0>(),it->template get<3>(), n++ ,MLProb, true, 0);
  }
  WP cts_prime=root->prob_CTS;
  cout<< "cts_prime: "<<cts_prime <<endl;
  */
  //////END CTS_PRIME
  

  n=1;

  WP total_prob(1);

//   vector<WP> P0Dist(alphabet_size);
//   for(unsigned i=0;i<alphabet_size;i++)
//     P0Dist[i]= WP(pc.getCounts()[i])/WP(pc.get_size());

  //NOW WE CONSIDER THE DISTRIBUTION THAT GENERATED THE RANDOM SEQUENCE
  vector<WP> P0Dist = pc.get_P0Dist();

  
  //bool known_root=false;
  recursive_initialize_SEQCTS(root, alphabet_size, P0Dist, 0);//, known_root

  size_type classification_errors=0;

  for(typename Point_cloud::iterator it= pc.get_begin();it!=pc.get_end();it++){
    if((it->template get<3>()<0)||(it->template get<3>()>=alphabet_size)){
      cerr<<"Wrong symbol:"<<it->template get<3>()<<endl; 
      exit(1);
    }


    //WP sym_prob1=predict_CTS(it->template get<0>(),it->template get<3>());
    //WP sym_prob2=predict_CTS(it->template get<0>(),it->template get<3>());
    
    unsigned predicted=classify_CTS(it->template get<0>());
    if(predicted!=it->template get<3>())
      classification_errors++;
    
    //WP sym_prob=
    recursive_CTS(true, root, it->template get<0>(),it->template get<3>(), n++ , 0);
    
    //cout<< it->template get<0>()<<" "<<it->template get<3>()<<" "<<sym_prob<<endl;

    //cout<<"sym_prob1: "<<sym_prob1<<"sym_prob: "<<sym_prob<<endl;
    //total_prob*=sym_prob;
  }
  
  //  cout<<fixed<<"Seq. CTS (pos seen for RP) classif err: "<<(double)classification_errors/(double) pc.get_size()<<"\t";

  WP cts_prob=root->prob[CTS];

  if(removeGlobal){//remove parasite models
    //cout<< "cts_knownroot: "<< cts_knownroot <<endl;
    //cout<< "cts_knownroot_iterative: "<< total_prob <<endl;

    //parasite= no switching= stay all the time  at root node with P0
    WP parasite_weight=WP(0.5); // at time 1, 1/2 prob of switching
    for(size_type i=1;i<pc.get_size();i++){
      parasite_weight*=(WP(1)-WP(1)/WP(i+1));
    }
    //cout<<"CTS parasite_weight: "<<parasite_weight<<endl;
    
    WP root_prob;
    if(knownroot)
      root_prob=root->uncondProb();
    else
      root_prob=root->KTProb();


    //cout<<"root_prob: "<<root_prob<<endl;

    WP cts_global_removed=(cts_prob - root_prob * parasite_weight)/(WP(1) - parasite_weight); 
    //cout<<"before correction, cts_prob: "<<cts_prob<<endl;
    //cout<< "cts_knownroot_corrected (this one is used): "<<cts_global_removed <<endl;
    

    return cts_global_removed;
  }
  
  else
    return cts_prob;

}
//void T_RPTree<TreeTraits>::process(Point_d & ctxt, int pop){
//      recursive_process(root,ctxt, pop);
//    }


 template <class TreeTraits>   unsigned T_RPTree<TreeTraits>::bsize = 100;

template <class TreeTraits> 
void T_RPTree<TreeTraits>::
recursive_split(Point_cloud& pc)
{
  //std::cerr << boost::format("Section<Building tree>\n#nb_red_points:%d  #nb_blue_points:%d in dimension:%d\n") % 
  //  pc.get_red_size() % pc.get_blue_size() % pc.get_dim();
  
  
  Point_cloud_slice *root_slice = new Point_cloud_slice(pc);
  root = new Tree_node(root_slice);
  root->level = 0; 
  if(root_slice->size()>=bsize)
    _recursive_split(root);
}


template < class TreeTraits> 
void T_RPTree<TreeTraits>::_recursive_split(Tree_node* node)
{
  
  
  Splitter_functor splitter_f;
  // call the functor to split


  ///QUICK HACK: try both types of splits, and keep the best
  
  ///SPLIT COST IS ALSO MODIFIED
//#define NORMAL_RP 1
//#ifdef NORMAL_RP 
  //// slices for the left and right subtrees
  
#ifndef NDEBUG
//  cout<< "L"<< endl;
#endif
  
  Point_cloud_slice 
    *pc_left = new Point_cloud_slice(node->get_whole_pc()), 
    *pc_right = new Point_cloud_slice(node->get_whole_pc());
  node->cut_geom=new Cut_geometry(splitter_f(*(node->slice), *pc_left, *pc_right,node->level));
  
  if((pc_left->size()==0)||(pc_right->size()==0)){ //=the splitter didn't do the job 
    //cout<<"NO SPLIT"<<endl;
    //cout.flush();
    delete pc_left;
    delete pc_right;
    return;
  }

//#else
  /* i commented it out just to be sure
  cerr<<"OPTIMIZING CUT"<<endl;
  // slices for the left and right subtrees
  Point_cloud_slice     *pc_left,    *pc_right;

  Point_cloud_slice 
    *pc_left1 = new Point_cloud_slice(node->get_whole_pc()), 
    *pc_right1 = new Point_cloud_slice(node->get_whole_pc());

  //cerr<<"here1 "<<endl;

  
  Cut_geometry * aux_cut_geom1 =new Cut_geometry(splitter_f(*(node->slice), *pc_left1, *pc_right1,true,false));

  //cerr<<"here2 "<<endl;
  //cerr.flush();
  
  typedef typename Point_cloud_slice::size_type size_type;
  typedef vector<size_type> CountVec; 
  CountVec cellCounts1_left;
  CountVec cellCounts1_right;
  pc_left1->getPopIdCounts(cellCounts1_left);
  pc_right1->getPopIdCounts(cellCounts1_right);
  FT ktLength1=KTEstimator(cellCounts1_left, cellCounts1_left.size())
    + KTEstimator(cellCounts1_right, cellCounts1_right.size());

  //cerr<<"ktLength1: "<<ktLength1<<endl;

  Point_cloud_slice 
    *pc_left2 = new Point_cloud_slice(node->get_whole_pc()), 
    *pc_right2 = new Point_cloud_slice(node->get_whole_pc());
 
  //cerr<<"here3 "<<endl;

  Cut_geometry * aux_cut_geom2 =new Cut_geometry(splitter_f(*(node->slice), *pc_left2, *pc_right2,false,true));

  //cerr<<"here4 "<<endl;

  CountVec cellCounts2_left;
  CountVec cellCounts2_right;
  pc_left2->getPopIdCounts(cellCounts2_left);
  pc_right2->getPopIdCounts(cellCounts2_right);
  FT ktLength2=KTEstimator(cellCounts2_left, cellCounts2_left.size())
    + KTEstimator(cellCounts2_right, cellCounts2_right.size());


  //cerr<<"ktLength2: "<<ktLength2<<endl;
  
  if(ktLength1<ktLength2){
    //sort them again
    splitter_f(*(node->slice), *pc_left1, *pc_right1,true,false);

    node->cut_geom=aux_cut_geom1;
    pc_left=pc_left1;
    pc_right=pc_right1;
    //cerr<<"delete1 "<<endl;
    delete pc_left2;
    delete pc_right2;
    delete aux_cut_geom2;
  }else{
    node->cut_geom=aux_cut_geom2;
    pc_left=pc_left2;
    pc_right=pc_right2;
    //cerr<<"delete2 "<<endl;
    delete pc_left1;
    delete pc_right1;
    delete aux_cut_geom1;
  }

  //cerr<<"after delete "<<endl;
  */
//#endif
  ///END QUICK HACK



  //REMARK: points p going to the left must yield Cut_geom.oriented_side(p) in {-1,0}
  //REMARK: points p going to the right must yield Cut_geom.oriented_side(p)=1



  
  
  //CHECK THAT POINTS ARE ON THE CORRECT SIDE OF THE SEPARATING OBJECT
//   for(typename Point_cloud_slice::point_d_iterator p=pc_left->get_begin_point_d();p!=pc_left->get_end_point_d();p++)
//        cerr<<"Left Side "<< node->cut_geom->oriented_side(*p)<<endl;
//   for(typename Point_cloud_slice::point_d_iterator p=pc_right->get_begin_point_d();p!=pc_right->get_end_point_d();p++)
//        cerr<<"Right Side "<< node->cut_geom->oriented_side(*p)<<endl;



  // now, create the two sub-trees for the point clouds pcl and pcr
  Tree_node *left_node  = new Tree_node(pc_left);  node->left = left_node;
  Tree_node *right_node = new Tree_node(pc_right); node->right = right_node;
  
  left_node->level=node->level+1;
  right_node->level=node->level+1;
  
  // and possibly recurse if we have enough points
//  if (pc_left->get_red_slice_size() > bsize && pc_left->get_blue_slice_size() > bsize)
  if (pc_left->size() >= bsize){
    assert(pc_left->size()< node->slice->size());
    _recursive_split(left_node);
  }
//  if (pc_right->get_red_slice_size() > bsize && pc_right->get_blue_slice_size() > bsize)
  if (pc_right->size() >= bsize){
    assert(pc_right->size()< node->slice->size());
   _recursive_split(right_node);
  }

}


template <class TreeTraits> 
void T_RPTree<TreeTraits>::adaptiveRPtree(Point_cloud& pc, FT delta)
{
  T_sq_diameter_d_JDB_GM<Kernel,point_d_iterator> sq_diam_f;

  Point_cloud_slice *root_slice = new Point_cloud_slice(pc);
  root = new Tree_node(root_slice);
  //root node is at level 0 and belons to partition 0
  root->level=0;
  root->belongs_to_partition.insert(0);
  numberOfPartitions=1;

  Nodeptr_list node_list_i_minus_1;
  node_list_i_minus_1.push_back(root);

  Nodeptr_list node_list_i;


  bool sth_has_changed=true;
  for(int i=1;sth_has_changed;i++){
    sth_has_changed=false;
    //this will split the node and attach to it the corresponding subtree that goes until diameter is halved
    for(Nodeptr_list_iter it= node_list_i_minus_1.begin();it!=node_list_i_minus_1.end();it++){
      FT diam=sqrt(sq_diam_f((*it)->slice->get_begin_point_d(),(*it)->slice->get_end_point_d(),allowed_error_diam))/2.0;
      if(diam>0.0){
	coreRPtree(*it,diam,delta);
	sth_has_changed=true;
      }
    }
    if(!sth_has_changed)
      return;

    node_list_i.clear();
    //the new partition (indexed with i) is defined by the leaves of the current tree 
    //(i do it here because several trees are built in coreRPtree, it's cleaner)
    for(Nodeptr_list_iter it= node_list_i_minus_1.begin();it!=node_list_i_minus_1.end();it++){
      recursive_add_leaves_to_partition(*it,node_list_i);
    }

    //let's tag the nodes
    for(Nodeptr_list_iter it= node_list_i.begin();it!=node_list_i.end();it++)
      (*it)->belongs_to_partition.insert(i);
    
    numberOfPartitions=i+1;

    node_list_i_minus_1.clear();
    node_list_i_minus_1.splice(node_list_i_minus_1.begin(),node_list_i); //transfer elements from node_list_i to node_list_i_minus_1 
    //The operation does not involve the construction or destruction of any element. They are transferred, no matter whether x is an lvalue or an rvalue, or whether the value_type supports move-construction or not.


  }

}


template < class TreeTraits> 
typename  T_RPTree<TreeTraits>::FT T_RPTree<TreeTraits>::avg_diam(Nodeptr_list & node_list){
  T_sq_diameter_d_JDB_GM<Kernel,point_d_iterator> sq_diam_f;
  
  FT num=0;
  FT den=0;

  for(Nodeptr_list_iter it=node_list.begin();it!=node_list.end();it++){
    num+=(*it)->slice->size() * sq_diam_f((*it)->slice->get_begin_point_d(),(*it)->slice->get_end_point_d(),allowed_error_diam);
    den+=(*it)->slice->size();
  }

  return sqrt(num/den);


}



template < class TreeTraits> 
void T_RPTree<TreeTraits>::recursive_add_leaves_to_partition(Tree_node* node_ptr,Nodeptr_list & node_list_i){
  if((node_ptr->left==NULL) && (node_ptr->right==NULL) )
    node_list_i.push_back(node_ptr);
  else{
    recursive_add_leaves_to_partition(node_ptr->left,node_list_i);
    recursive_add_leaves_to_partition(node_ptr->right,node_list_i);
  }
}


template <class TreeTraits>
double T_RPTree<TreeTraits>::allowed_error_diam=0.0; //0.0 means exact algorithm 


template <class TreeTraits>
boost::variate_generator<typename T_RPTree<TreeTraits>::RNGType &,boost::uniform_real<typename T_RPTree<TreeTraits>::FT> >* T_RPTree<TreeTraits>::bound_unif=NULL; 

template <class TreeTraits>
boost::variate_generator<typename T_RPTree<TreeTraits>::RNGType &,boost::normal_distribution<typename T_RPTree<TreeTraits>::FT> >* T_RPTree<TreeTraits>::bound_normal=NULL; 

template <class TreeTraits>
typename T_RPTree<TreeTraits>::RNGType T_RPTree<TreeTraits>::rng;

template <class TreeTraits>
unsigned int T_RPTree<TreeTraits>::dim=0;

template <class TreeTraits>
void T_RPTree<TreeTraits>::set_allowed_error_diam (double error){
  allowed_error_diam=error;
}


template <class TreeTraits>
void T_RPTree<TreeTraits>::init_random_and_dim(unsigned int _dim, unsigned int seed){
  //check if it's already initialized
  CGAL_precondition(bound_normal == NULL);
  CGAL_precondition(bound_unif == NULL);
  
  dim=_dim;

  rng.seed(seed);

  //BOTH distributions will share the same random number generator

  boost::uniform_real<FT> ureal(-1, 1);
  bound_unif=new boost::variate_generator<RNGType &,boost::uniform_real<FT> > (rng,ureal);

  boost::normal_distribution<FT> norm_dist(0,sqrt(1.0/(FT)dim));
  bound_normal=new boost::variate_generator<RNGType &,boost::normal_distribution<FT> >(rng,norm_dist);

}

template <class TreeTraits>
typename T_RPTree<TreeTraits>::Vector_d T_RPTree<TreeTraits>::random_dir( ){
  CGAL_precondition(bound_normal != NULL);

  std::vector<FT> coords;
  coords.reserve(dim);
  coords.resize(dim);
  for(unsigned i=0;i<dim;i++)
    coords[i]=(*bound_normal)();
  return Point_d(coords.size(),coords.begin(), coords.end() )-CGAL::ORIGIN;
}

template <class TreeTraits>
void  T_RPTree<TreeTraits>::getRNGState(std::stringstream & ss){
  CGAL_precondition(bound_normal != NULL);
  //Calling rr.distribution().reset() immediately prior to saving or loading engine state will ensure identical results across reloads.
  bound_normal->distribution().reset();
  ss<<rng;
  //because normal_distribution uses Box-Muller,
  //which generates pairs of normal variates.  You need
  //to call rng.distribution.reset() to clear the cached
  //result. 
}

template <class TreeTraits>
void  T_RPTree<TreeTraits>::restoreRNGState(std::stringstream & ss){
  CGAL_precondition(bound_normal != NULL);
  //Calling rr.distribution().reset() immediately prior to saving or loading engine state will ensure identical results across reloads.
  bound_normal->distribution().reset();
  ss>>rng;
  //because normal_distribution uses Box-Muller,
  //which generates pairs of normal variates.  You need
  //to call rng.distribution.reset() to clear the cached
  //result. 

}




template < class TreeTraits> 
int T_RPTree<TreeTraits>::basicRPtree(Tree_node* nodeptr, FT target_diam){
  CGAL_precondition(nodeptr!=NULL);
  CGAL_precondition(target_diam>0);
  //CGAL_precondition(random_unit_vec_gen != NULL);
  CGAL_precondition(bound_unif != NULL);

  //////////////////
  /* cout<<"test"<<endl; */
  /* std::vector<tuple> v; */
  /* for(int i=10;i>-1;i-=2){ */
  /*   tuple tt; */
  /*   tt.template get<1>()=i; */
  /*   v.push_back(tt); */
  /* } */
  /* std::sort(v.begin(),v.end(), T_lessTuple<tuple,1>()); */
  /* T_median_ordered<Kernel,typename std::vector<tuple>::iterator,T_TupleAcc<tuple,1> > median_ff;       */
  /* FT t=median_ff(v.begin(),v.end()); */
  /* tuple tt; */
  /* tt.template get<1>()=t; */
  /* typename std::vector<tuple>::iterator it=std::upper_bound(v.begin(),v.end(),tt,T_lessTuple<tuple,1>()) ; */
  /* cout<<(it-1)->template get<1>()<<" "<<it->template get<1>()<<endl; */

  ///////////////////


  int depth=nodeptr->level;

  T_sq_diameter_d_JDB_GM<Kernel,point_d_iterator> sq_diam_f;
  T_median_ordered<Kernel,PC_slice_iter,T_TupleAcc<tuple,1> > median_f;      

  FT diam_0=sqrt(sq_diam_f(nodeptr->slice->get_begin_point_d(),nodeptr->slice->get_end_point_d(),allowed_error_diam));
  
  Nodeptr_list node_list_i_minus_1;
  node_list_i_minus_1.push_back(nodeptr);

  Nodeptr_list node_list_i;

  for(int i=1;true;i++){

    FT avgdiam=avg_diam(node_list_i_minus_1);
    if((avgdiam<=target_diam) && (i % 2) )
      return depth; //depth from the root
  
    //proj_vec and jitter are used for all the cells of node_list_i_minus_1
    Vector_d proj_vec=random_dir();
    FT jitter=(*bound_unif)()*(6/sqrt((FT)dim))*diam_0;

    //median_0 only depends on A0 and proj_vec
    //but values need to be copied, otherwise a global sort would break everything (local slices)

    std::vector<FT> A0_projected(nodeptr->slice->size());
    typename Point_cloud::size_type j=0;
    for(PC_slice_iter ii=nodeptr->slice->begin();ii!=nodeptr->slice->end();ii++,j++)
      A0_projected[j] = ((*ii).template get<0>() - CGAL::ORIGIN)*proj_vec;

    //this class just performs two times nth-element
    T_median<Kernel,typename std::vector<FT>::iterator > median_FT_vec_f;
    FT median_0=median_FT_vec_f(A0_projected.begin(),A0_projected.end());

    node_list_i.clear();

    //this will split the node and attach to it the corresponding subtrees
    for(Nodeptr_list_iter it= node_list_i_minus_1.begin();it!=node_list_i_minus_1.end();it++){
      
      //project current cell's points onto proj_vec
      for(PC_slice_iter ii=(*it)->slice->begin();ii!=(*it)->slice->end();ii++)
	(*ii).template get<1>() = ((*ii).template get<0>() - CGAL::ORIGIN)*proj_vec;

      T_lessTuple<tuple,1> comp;

      //sorting is needed for both cases (even and odd), to build left and right slices
      std::sort((*it)->slice->begin(),(*it)->slice->end(), comp);

      FT t;

      if(i % 2)
	t=median_0 + jitter;
      else
	t=median_f((*it)->slice->begin(),(*it)->slice->end());


      //let's put it in a tuple to be able to use lesstTuple
      tuple tt;
      tt.template get<1>()=t;

      //items <= t
      //Returns an iterator pointing to the first element in the range [first,last) which compares greater than val.
      PC_slice_iter after_t_iter=std::upper_bound((*it)->slice->begin(),(*it)->slice->end(),tt, comp);
      //if both slices are non empty
      if((after_t_iter!=(*it)->slice->end())&&(after_t_iter!=(*it)->slice->begin())){
	  Point_cloud_slice 
	    *pc_left = new Point_cloud_slice((*it)->get_whole_pc()), 
	    *pc_right = new Point_cloud_slice((*it)->get_whole_pc());
	  
	  PC_slice_iter t_iter=after_t_iter-1;
	  (*it)->cut_geom=new Cut_geometry(Hyperplane_d(t_iter->template get<0>(),proj_vec));//Point+normal

	  typename Point_cloud_slice::size_type rel_pos= t_iter - (*it)->slice->begin();
	  pc_left->set_bounds_of_slice((*it)->slice->get_bound_beg(),(*it)->slice->get_bound_beg()+rel_pos);
	  pc_right->set_bounds_of_slice((*it)->slice->get_bound_beg()+rel_pos+1,(*it)->slice->get_bound_end());


	  //make new nodes, and assign corresponding slices
	  //put the new nodes in node_list_i
	  //assign level to them
	  Tree_node *left_node  = new Tree_node(pc_left);  (*it)->left = left_node;
	  Tree_node *right_node = new Tree_node(pc_right); (*it)->right = right_node;


	  left_node->level=(*it)->level+1;
	  right_node->level=(*it)->level+1;

	  node_list_i.push_back(left_node);
	  node_list_i.push_back(right_node);
	  
	  if(left_node->level>depth)
	    depth=left_node->level;

      }else{//the cell is not splitted, but it needs to be added to node_list_i 
	node_list_i.push_back(*it);
	  
      }


    }
    
  
    node_list_i_minus_1.clear();
    node_list_i_minus_1.splice(node_list_i_minus_1.begin(),node_list_i); //transfer elements from node_list_i to node_list_i_minus_1 
    //The operation does not involve the construction or destruction of any element. They are transferred, no matter whether x is an lvalue or an rvalue, or whether the value_type supports move-construction or not.




  }
}

template < class TreeTraits> 
void T_RPTree<TreeTraits>::coreRPtree(Tree_node* nodeptr, FT target_diam, FT delta)
{
  CGAL_precondition(nodeptr!=NULL);
  CGAL_precondition(target_diam>0);
  CGAL_precondition(delta>0);


  //call basicRPtree on node log(3n/delta) times, log is supposed to be in base 2
  int N=log2(3 * (nodeptr->slice->size()) / delta);
  int min_depth=INT_MAX;

#ifndef NDEBUG 
  //  FT dummy1,dummy2,dummy3;
  // FT bdummy1,bdummy2,bdummy3;
#endif

  string beststate;

  for(int i=0;i<N;i++){
    //best tree can' t be saved because next one will destroy ordering on point cloud vector which is a global variable
    //thus, i need to save the random state in order to be able to reproduce it
    
    //SAVE RANDOM STATE
    stringstream ss;
    getRNGState(ss);

#ifndef NDEBUG 
    //SANITY CHECK
    /* dummy1=(*bound_normal)(); */
    /* dummy2=(*bound_normal)(); */
    /* dummy3=(*bound_unif)(); */
#endif


    int depth=basicRPtree(nodeptr,target_diam);
    //now delete the nodes that have been created, otherwise there will be leaks
    if(nodeptr->left)
      _recursive_deallocate(nodeptr->left);//this deletes everything starting from nodeptr->left and finally sets it to NULL
    if(nodeptr->right)
      _recursive_deallocate(nodeptr->right);//idem
    if(nodeptr->cut_geom){
      delete nodeptr->cut_geom;
      nodeptr->cut_geom=NULL;
    }

    if(depth<min_depth){
      min_depth=depth;
      //save new best one
      beststate=ss.str();

#ifndef NDEBUG 
      /* bdummy1=dummy1; */
      /* bdummy2=dummy2; */
      /* bdummy3=dummy3; */
#endif

 
    }

  }
  //restore best tree
  //restore random state
  stringstream bestss(beststate);
  restoreRNGState(bestss);
#ifndef NDEBUG 
  /* FT dummy1check=(*bound_normal)(); */
  /* FT dummy2check=(*bound_normal)(); */
  /* FT dummy3check=(*bound_unif)(); */
  /* cerr<<"sanity check1 "<<bdummy1<<" "<<dummy1check<<endl; */
  /* cerr<<"sanity check2 "<<bdummy2<<" "<<dummy2check<<endl; */
  /* cerr<<"sanity check3 "<<bdummy3<<" "<<dummy3check<<endl; */
#endif

  int dpns=basicRPtree(nodeptr,target_diam);
  
  if(dpns!=min_depth){
    cerr<<"dpns!=min_depth. EXIT"<<endl;
    exit(1);
  }

  //this is just to shift randomness a little bit
  (*bound_normal)();
  (*bound_unif)();
}


template < class TreeTraits> 
bool levelcmp(typename T_RPTree<TreeTraits>::Tree_node * n1, typename T_RPTree<TreeTraits>::Tree_node * n2) { return n1->level<n2->level; }

template < class TreeTraits> 
int T_RPTree<TreeTraits>::max_level(Nodeptr_list & node_list_i){
  return (*std::max_element(node_list_i.begin(), node_list_i.end(),levelcmp<TreeTraits>))->level;
}


template < class TreeTraits> 
int T_RPTree<TreeTraits>::check_auto_stop(FT delta,FT sq_avgdiam_0,Nodeptr_list & node_list_i_minus_1,Nodeptr_list & node_list_i ){
  FT n=(FT)root->get_whole_pc().get_size();
  FT alpha_n=pow(log2(n),2.0) * log2(log2(n/delta))+log2(1.0/delta);
  FT sq_avgdiam_i=pow(avg_diam(node_list_i),2.0);
  FT rhs=sq_avgdiam_0 * (alpha_n/n) * pow(2.0,max_level(node_list_i));
  if(sq_avgdiam_i <=  rhs){
    //expression for i-1
    FT sq_avgdiam_im1=pow(avg_diam(node_list_i_minus_1),2.0);
    FT exp_im1=(alpha_n/n)* node_list_i_minus_1.size() +sq_avgdiam_im1; 
      
    //expression for i
    FT exp_i=(alpha_n/n)* node_list_i.size() +sq_avgdiam_i;
    
    if(exp_im1<=exp_i)
      return 1;
    else 
      return 0;

  }else // not yet
    return -1;

}


//Prob asssigned by ML OR KT on partition given by automatic criterion 
template < class TreeTraits> 
typename T_RPTree<TreeTraits>::FT T_RPTree<TreeTraits>::auto_crit_codelength(FT delta, bool ML){
  Nodeptr_list node_list_i_minus_1;
  node_list_i_minus_1.push_back(root);

  FT sq_avgdiam_0 =avg_diam(node_list_i_minus_1);
  sq_avgdiam_0*=sq_avgdiam_0;

  Nodeptr_list node_list_i;
  Nodeptr_list * final_partition_ptr;

  bool stopped=false;

  //round so as to get a upper bound for probability
  //mpreal::set_default_rnd(MPFR_RNDU);


  for(int i=1;!stopped;i++){
      
    get_next_part(node_list_i_minus_1,node_list_i,i);
    if(node_list_i.empty()){ // in this case root partition should be used
      if(ML)
	return root->MLcodelengthKPO();
      else
	return -log2(root->KTProb());
    }
    if(!stopped){
      int ret=check_auto_stop(delta,sq_avgdiam_0,node_list_i_minus_1,node_list_i );
      if(ret>=0){
	//cout<<endl<<"P Automatic stop criterion says to stop at "<<i-ret<<endl;
	stopped=true;
	if(ret==0)//partition i should be used
	  final_partition_ptr=&node_list_i;
	else//partition i-1 in this case
	  final_partition_ptr=&node_list_i_minus_1;

	//for each cell, compute  codelength 
	FT codelength=0.0;
	for(Nodeptr_list_iter it= final_partition_ptr->begin();it!=final_partition_ptr->end();it++){
	  if(ML)
	    codelength+=(*it)->MLcodelengthKPO();
	  else
	    codelength+=-log2((*it)->KTProb());
	}
	return codelength;
      }
    }
      
    node_list_i_minus_1.clear();
    node_list_i_minus_1.splice(node_list_i_minus_1.begin(),node_list_i); //transfer elements from nod

  }

  return -1;//something wrong happened

}

template < class TreeTraits> 
void T_RPTree<TreeTraits>::get_next(Tree_node* node_ptr, Nodeptr_list & node_list_i, int i){

  if(node_ptr->belongs_to_partition.find(i)!=node_ptr->belongs_to_partition.end())
    node_list_i.push_back(node_ptr);
  
  else if((node_ptr->left!=NULL)&&(node_ptr->right!=NULL)){
    get_next(node_ptr->left,node_list_i, i);
    get_next(node_ptr->right,node_list_i, i);
  }
	 
}

template < class TreeTraits> 
void T_RPTree<TreeTraits>::get_next_part(Nodeptr_list & node_list_i_minus_1, Nodeptr_list & node_list_i, int i){

    for(Nodeptr_list_iter it= node_list_i_minus_1.begin();it!=node_list_i_minus_1.end();it++){
      get_next(*it,node_list_i, i);
    }

}

template < class TreeTraits> 
void T_RPTree<TreeTraits>::print_info(Nodeptr_list & node_list_i_minus_1, int im1){

  typedef typename Point_cloud_slice::size_type size_type;

  cout<<endl<<"P"<<im1<<"\tCELL SIZE\t";
  size_type total_size=0;
  for(Nodeptr_list_iter it= node_list_i_minus_1.begin();it!=node_list_i_minus_1.end();it++){
    size_type size=(*it)->slice->size();
    cout<<size<<"\t";
    total_size+=size;
  }
  size_type cells_cnt=node_list_i_minus_1.size();


  cout<<endl<<"P"<<im1<<"\tCELL DIAM\t";
  T_sq_diameter_d_JDB_GM<Kernel,point_d_iterator> sq_diam_f;

  for(Nodeptr_list_iter it= node_list_i_minus_1.begin();it!=node_list_i_minus_1.end();it++){
    FT diam =sqrt(sq_diam_f((*it)->slice->get_begin_point_d(),(*it)->slice->get_end_point_d()));
    cout<<diam<<"\t";

  }

  cout<<endl<<"P"<<im1<<"\tCELL LEVEL\t";

  FT avg_level=0;
  for(Nodeptr_list_iter it= node_list_i_minus_1.begin();it!=node_list_i_minus_1.end();it++){
    int level =(*it)->level;
    cout<<level<<"\t";
    avg_level+=(FT)level;
  }
  avg_level/=(FT)cells_cnt;

  cout<<endl<<"P"<<im1<<"\tTOTAL SIZE\t"<<total_size;
  cout<<endl<<"P"<<im1<<"\t #  CELLS\t"<<cells_cnt;
  cout<<endl<<"P"<<im1<<"\tAVG SIZE\t"<<(FT)total_size/(FT)cells_cnt;
  cout<<endl<<"P"<<im1<<"\tAVG DIAM\t"<<avg_diam( node_list_i_minus_1) ;
  cout<<endl<<"P"<<im1<<"\tMAX LEVEL\t"<<max_level( node_list_i_minus_1) ;
  cout<<endl<<"P"<<im1<<"\tAVG LEVEL\t"<<avg_level ;

}


template < class TreeTraits> 
void T_RPTree<TreeTraits>::summary(FT delta){

  Nodeptr_list node_list_i_minus_1;
  node_list_i_minus_1.push_back(root);

  FT sq_avgdiam_0 =avg_diam(node_list_i_minus_1);
  sq_avgdiam_0*=sq_avgdiam_0;

  Nodeptr_list node_list_i;

  bool stopped=false;

  for(int i=1;true;i++){
    print_info(node_list_i_minus_1,i-1);
      
    get_next_part(node_list_i_minus_1,node_list_i,i);
    if(node_list_i.empty())
      return;
    
    if(!stopped){
      int ret=check_auto_stop(delta,sq_avgdiam_0,node_list_i_minus_1,node_list_i );
      if(ret>=0){
	cout<<endl<<"P Automatic stop criterion says to stop at "<<i-ret<<endl;
	stopped=true;
      }
    }
      
    node_list_i_minus_1.clear();
    node_list_i_minus_1.splice(node_list_i_minus_1.begin(),node_list_i); //transfer elements from nod

  }
 

}



template < class TreeTraits> 
void T_RPTree<TreeTraits>::
_recursive_deallocate(Tree_node* & node)
{
  if (node->left != NULL) {
    _recursive_deallocate(node->left);
    //delete node->left->slice;
    //delete node->left;
    //node->left = NULL;
  }
  if (node->right != NULL) {
    _recursive_deallocate(node->right);
    //delete node->right->slice;
    //delete node->right;
    //node->right = NULL;
  }
  if(node->cut_geom!=NULL){
    delete node->cut_geom;
    node->cut_geom=NULL;
  }
  if(node->slice!=NULL){
    delete node->slice;
    node->slice=NULL;
  }
  if(node!=NULL){
    delete node;
    node=NULL;
  }

//   if(delete node->rep!=NULL){
//     delete node->rep;
//     node->rep=NULL;
//   } 
}


// template < class TreeTraits> 
// void T_RPTree<TreeTraits>::recursive_deallocate()
// {
//   if(root){
//     _recursive_deallocate(root);
//     //cout<<"root dealloc"<<endl;
//     //if(root->slice)
//     //  delete root->slice;
//     //delete root;
//     //root = NULL;
//   }
// }


template <class TreeTraits> 
 typename T_RPTree<TreeTraits>::CellIndex T_RPTree<TreeTraits>::classifyKpo(PartIndex pi, Point_d query){
  CGAL_precondition(root!=NULL);
  CGAL_precondition(pi<numberOfPartitions);
  return recursive_classifyKpo(root,pi, query);
}

template <class TreeTraits> 
 typename T_RPTree<TreeTraits>::CellIndex T_RPTree<TreeTraits>::recursive_classifyKpo(Tree_node * node, PartIndex pi, Point_d query){
  if(node->belongs_to_partition.find(pi)!=node->belongs_to_partition.end())
    return (CellIndex) node;

  else if((node->cut_geom!=NULL)&&!node->pruned){//should be equivalent to left!=NULL and right!=NULL
    if(node->cut_geom->oriented_side(query)<=0)
      return recursive_classifyKpo(node->left,pi,query);
    else
      return recursive_classifyKpo(node->right,pi,query);
  }
  else{
    std::cerr<<"Something went wrong in classifyKpo"<<std::endl;
    exit(1);
  }
    

}


template <class TreeTraits> 
template <class seqRepContainer>
void T_RPTree<TreeTraits>::classify(Point_d query, seqRepContainer& representative_list)
{
  CGAL_precondition(root!=NULL);
  recursive_classify(root,query,representative_list);
}

template <class TreeTraits> 
template <class seqRepContainer>
void T_RPTree<TreeTraits>::recursive_classify(Tree_node * node,Point_d query, seqRepContainer& representative_list)
{
  representative_list.push_back(&(node->rep));
  if((node->cut_geom!=NULL)&&!node->pruned){//should be equivalent to left!=NULL and right!=NULL
    if(node->cut_geom->oriented_side(query)<=0)
      recursive_classify(node->left,query,representative_list);
    else
      recursive_classify(node->right,query,representative_list);
  }
}


template <class TreeTraits> 
double T_RPTree<TreeTraits>::RP_KS_pvalue(std::vector<T_RPTree<TreeTraits>::size_type> & vindx0,std::vector<T_RPTree<TreeTraits>::size_type> & vindx1){
  RInside & R=RInside::instance();          // get the R instance 


  Rcpp::NumericVector v_indx0(vindx0.begin(),vindx0.end());
  Rcpp::NumericVector v_indx1(vindx1.begin(),vindx1.end());


  R["v_indx0"]=v_indx0;
  R["v_indx1"]=v_indx1;
  

  std::string str0= 
    //"cat('Showing v_indx0\n'); print(v_indx0); "
    //"cat('Showing v_indx1\n'); print(v_indx1); "
  //Kolmogorov-Smirnov test, two-sided, exact p-value for sample sizes smaller than 100, otherwise it uses the asymptotic formula, it can give p-value=0
    "ks.test(v_indx0,v_indx1,\"two-sided\")[2]$p.value";

    //    "library(adk); adk.test(v_indx0,v_indx1)$adk[1,2]";
    //"wilcox.test(v_indx0,v_indx1)$p.value";

    //"cvmts.pval(cvmts.test(v_indx0,v_indx1),length(v_indx0),length(v_indx1))[1]";  
    //std::string str1= "library(\"CvM2SL2Test\")";
    //R.parseEval(str1);

  return Rcpp::as< double >(R.parseEval(str0));

}




template <class TreeTraits> 
double T_RPTree<TreeTraits>::RP_KS(){

  Point_cloud& pc=root->slice->get_whole_pc();

  std::vector<size_type> v_indx0;
  std::vector<size_type> v_indx1;
  v_indx0.reserve(pc.getCounts()[0]);
  v_indx1.reserve(pc.getCounts()[1]);

  RP_KS_acc(v_indx0,v_indx1,0);

  return RP_KS_pvalue(v_indx0,v_indx1);

}

template <class TreeTraits> 
void T_RPTree<TreeTraits>::RP_KS_acc(std::vector<T_RPTree<TreeTraits>::size_type> & v_indx0,std::vector<T_RPTree<TreeTraits>::size_type> & v_indx1,T_RPTree<TreeTraits>::size_type start){

  Point_cloud& pc=root->slice->get_whole_pc();
  
  size_type i=0;
  //size_type i0=0;
  //size_type i1=0;
  for(typename Point_cloud::iterator it=pc.get_begin();it!=pc.get_end();it++,i++)
    if((*it).template get<3>()==0){
	//indx0<<i<<endl;
	//v_indx0[i0++]=i;
      v_indx0.push_back(start+i);
    }else if ((*it).template get<3>()==1){
	//indx1<<i<<endl;
	//v_indx1[i1++]=i;
      v_indx1.push_back(start+i);
    }
  

}

/*
template <class TreeTraits> 
typename T_RPTree<TreeTraits>::FT T_RPTree<TreeTraits>::CTW_codelength(){
  CGAL_precondition(root!=NULL);

  return recursive_CTW_codelength(root,0);
  
}

template <class TreeTraits> 
typename T_RPTree<TreeTraits>::FT T_RPTree<TreeTraits>::recursive_CTW_codelength(Tree_node * node_ptr, int level){
  CGAL_precondition(node_ptr!=NULL);

  Pruning_criterion cost_f;
  FT leaf_codelength=cost_f.leaf(node_ptr->rep,level);

  if((node_ptr->left!=NULL)&&(node_ptr->right!=NULL)){
    FT weighted_prob= (pow(2,-leaf_codelength) + pow(2,-recursive_CTW_codelength(node_ptr->left,level+1))*pow(2,-recursive_CTW_codelength(node_ptr->right,level+1))) / 2;
    //cout<<"level: "<<level<<" weighted_prob: "<<weighted_prob<<"leaf codelength: "<<leaf_codelength<<" leaf prob: "<< pow(2,-leaf_codelength)<<endl;
    return -log2(weighted_prob);
  }else
    return leaf_codelength;
}
*/


template <class TreeTraits> 
void T_RPTree<TreeTraits>::CTW_unif_weighting_init(Tree_node * node_ptr){
  CGAL_precondition(node_ptr!=NULL);
  if((node_ptr->left!=NULL)&&(node_ptr->right!=NULL)){
    CTW_unif_weighting_init(node_ptr->left);
    CTW_unif_weighting_init(node_ptr->right);
    node_ptr->no_split_prob= WP(1)/ (WP(1) /  (node_ptr->left->no_split_prob * node_ptr->left->no_split_prob ) + WP(1) );
  }else
    node_ptr->no_split_prob=1.0;
}


template <class TreeTraits> 
void T_RPTree<TreeTraits>::CTW_natural_weighting_init(Tree_node * node_ptr){//, bool removeGlobal
  CGAL_precondition(node_ptr!=NULL);
  if(removeGlobal&&(node_ptr==root)&&(node_ptr->left==NULL)&&(node_ptr->right==NULL)){
    cerr<<"EMPTY MODEL CLASS (CTW with removeGLobal). exit."<<endl;
    exit(1);
  }
  if(removeGlobal&&(node_ptr==root))
    node_ptr->no_split_prob = WP(0);
  else if ((node_ptr->left==NULL)&&(node_ptr->right==NULL))
    node_ptr->no_split_prob = WP(1.0);
  else
    node_ptr->no_split_prob = WP(0.5);

  if ((node_ptr->left!=NULL)&&(node_ptr->right!=NULL)){
    CTW_natural_weighting_init(node_ptr->left);
    CTW_natural_weighting_init(node_ptr->right);
  }
}


/*
template <class TreeTraits> 
T_RPTree<TreeTraits>::WP T_RPTree<TreeTraits>::CTW_prob_known_root_unif(){
  CGAL_precondition(root!=NULL);

  cout<<"Initializing node weights for uniform tree weighting, except root node=1/2"<<endl;
  CTW_unif_weighting_init(root);
  root->no_split_prob=0.5;

  WP MLProb=root->MLProb();
  cout<<"MLCodelength: "<<-log2(MLProb)<<endl;

  return recursive_CTW_prob(root,0,true);

}

template <class TreeTraits> 
mpfr::mpreal T_RPTree<TreeTraits>::CTW_prob_mpfr_known_root(){
  CGAL_precondition(root!=NULL);

  mpfr::mpreal MLProb=root->MLProb();
  cout<<"MLCodelength: "<<-log2(MLProb)<<endl;

  return recursive_CTW_prob_mpfr(root,0,MLProb,false,0);

}
*/

/*
template <class TreeTraits> 
typename T_RPTree<TreeTraits>::WP T_RPTree<TreeTraits>::CTW_prob_no_root(){
  CGAL_precondition(root!=NULL);
  
  if((root->left!=NULL)&&(root->right!=NULL)){
    //jump directly to level 1
    return recursive_CTW_prob(root->left,1,false,0)*recursive_CTW_prob(root->right,1,false,0);
  }
  else
    return WP(-1.0);
}
*/

/*
template <class TreeTraits> 
mpfr::mpreal T_RPTree<TreeTraits>::CTW_prob_mpfr_no_root_only_kpo(){
  CGAL_precondition(root!=NULL);

  if((root->left!=NULL)&&(root->right!=NULL)){
    //jump directly to level 1
    return recursive_CTW_prob_mpfr(root->left,1,true,0)*recursive_CTW_prob_mpfr(root->right,1,true,0);
  }
  else
    return -1.0;
  
}

template <class TreeTraits> 
mpfr::mpreal T_RPTree<TreeTraits>::CTW_prob_mpfr_only_kpo(){
  CGAL_precondition(root!=NULL);

  return recursive_CTW_prob_mpfr(root,0,true,0);
  
}

*/

/*
template <class TreeTraits> 
typename T_RPTree<TreeTraits>::WP T_RPTree<TreeTraits>::recursive_CTW_parasites_weight(Tree_node* node, int level){
  CGAL_precondition(node!=NULL);
  
  if(level==0)
    return WP(node->no_split_prob); //P0 is forced at root level

   if((node->left==NULL)&&(node->right==NULL))
     return WP(0.5); //prob of using P0 (it is forced to be a leaf)
   else 
     return node->no_split_prob * WP(0.5)   + (1-node->no_split_prob)* recursive_CTW_parasites_weight(node->left, level+1) * recursive_CTW_parasites_weight(node->right, level+1)  ; //prob of being leaf * prob of using P0 + prob of being internal * (prob of subtrees)

}
*/

template <class TreeTraits> 
typename T_RPTree<TreeTraits>::WP T_RPTree<TreeTraits>::CTW_prob(){//bool only_kpo,int min_level){
  CGAL_precondition(root!=NULL);

  WP p0_prob=root->uncondProb();

  /*
  cout<<"===================================================="<<endl;
  
  //cout<<"p0:"<<-log2(p0_prob)<<" "<<p0_prob<<endl;

  WP root_weight=0.5;
  //in known_root_corrected should be  equivalent to skipping root node
  cout<<"===================================================="<<endl;
  //WP ctw_knownroot= recursive_CTW_prob(root,0,false);//,MLProb,only_kpo,min_level);
  cout<<"ctw_knownroot:"<<-log2(ctw_knownroot)<<" "<<ctw_knownroot<<endl;

  WP ctw_knownroot_corrected=(ctw_knownroot - p0_prob * root_weight)/(WP(1) - root_weight); 
  cout<<"ctw_knownroot_corrected:"<<-log2(ctw_knownroot_corrected)<<" "<<ctw_knownroot_corrected<<endl;

  */ 

  if(removeGlobal){
    root->no_split_prob=WP(0);
    return recursive_CTW_prob(root,0, p0_prob);
    //WP ctw_knownroot_corrected2=
    //return CTW_prob_no_root();
  }else 
    return recursive_CTW_prob(root,0, p0_prob);

  
  //cout<<"ctw_knownroot_corrected(different calculation)(this one is used):"<<-log2(ctw_knownroot_corrected2)<<" "<<ctw_knownroot_corrected2<<endl;
  



  /*
  WP ctw_prime= recursive_CTW_prob(root,0,true);//,MLProb,only_kpo,min_level);
  cout<<"ctw_prime:"<<-log2(ctw_prime)<<" "<<ctw_prime<<endl;
  WP parasites_weight=recursive_CTW_parasites_weight(root,0);
  cout<<"parasites_weight:"<<parasites_weight<<endl;

  WP ctw_prime_corrected=(ctw_prime - p0_prob * parasites_weight)/(WP(1) - parasites_weight); 
  cout<<"ctw_prime_corrected:"<<-log2(ctw_prime_corrected)<<" "<<ctw_prime_corrected<<endl;
  
  //be careful: here splitting probs are reassigned
  cout<<"Initializing node weights for uniform tree weighting, except root node=1/2"<<endl;
  CTW_unif_weighting_init(root);
  root->no_split_prob=0.5;

  WP ctw_unif_prime = recursive_CTW_prob(root,0,true); 
  cout<<"ctw_unif_prime:"<<-log2(ctw_unif_prime)<<" "<<ctw_unif_prime<<endl;
  //recompute parasite weight with unif splitting probs
  WP parasites_weight_unif=recursive_CTW_parasites_weight(root,0);
  cout<<"parasites_weight_unif:"<<parasites_weight_unif<<endl;
  WP ctw_unif_prime_corrected=(ctw_unif_prime - p0_prob * parasites_weight)/(WP(1) - parasites_weight); 
  cout<<"ctw_unif_prime_corrected(this one is used):"<<-log2(ctw_unif_prime_corrected)<<" "<<ctw_unif_prime_corrected<<endl;
  */

  //cout<<"===================================================="<<endl;
  

  
}

/*
template <class TreeTraits> 
mpfr::mpreal T_RPTree<TreeTraits>::CTW_prob_mpfr_deeper_levels(int min_level){

  return recursive_CTW_prob_mpfr(root,0,false,min_level);

}
*/

template <class TreeTraits> 
typename T_RPTree<TreeTraits>::WP T_RPTree<TreeTraits>::recursive_CTW_prob(Tree_node * node_ptr, int level,  WP P0Prob){// , bool only_kpo, int min_level){
  CGAL_precondition(node_ptr!=NULL);


  //this should make probabilities smaller
  //mpreal::set_default_rnd(MPFR_RNDU);
  //mpfr::mpreal leaf_codelength(cost_f.leaf(node_ptr->rep,level));
  //mpfr::mpreal leaf_codelength=node_ptr->(cost_f.leaf(rep,level));
  //mpreal::set_default_rnd(MPFR_RNDD);
  //mpfr::mpreal leaf_prob=pow(mpfr::mpreal(2),-leaf_codelength);

  //  cout<<"no_root_only_kpo:"<<no_root_only_kpo<<" node_ptr->belongs_to_partition.size():"<<node_ptr->belongs_to_partition.size()<<" (node_ptr->belongs_to_partition.find(0)!=node_ptr->belongs_to_partition.end()):"<<(node_ptr->belongs_to_partition.find(0)!=node_ptr->belongs_to_partition.end())<<std::endl;

  
  WP leaf_prob;

  /*bool skip_level=only_kpo && (node_ptr->belongs_to_partition.size()==0) || (level<min_level) ;
  if(skip_level){
    cout<<"SKIPPING LEVEL"<<endl;
    WP leaf_prob=0;
    }else{
  */

  if((level==0) && knownroot){
    //cout<<"USING P0PROB INSTEAD OF KT: "<<MLProb<<endl;
    leaf_prob= P0Prob;
  }else
    leaf_prob= node_ptr->KTProb() ;

  //}

  //if(level==0){ // NO KT here. Global proportion is known
  //  leaf_prob= node_ptr->globalProb();
  //  //cout<<"root codelength:"<<-log2(leaf_prob)<<" "<<leaf_prob<<endl;
  //}else if(globalProb){
  //  //cout<<"level: "<< level <<"node_ptr->MLProb(): "<<node_ptr->globalProb()<<endl;
  //  leaf_prob= WP(0.5) * (node_ptr->KTProb() + node_ptr->globalProb());
  
  //else
  
  //leaf_prob= node_ptr->KTProb();
  


  /* cout<<"level: "<<level<<"leaf_prob: "<<leaf_prob<<endl; */
  /* //this seems to never happen with mpfr */
  /* if(leaf_prob==mpfr::mpreal(0)){ */
  /*   cout<<"PRECISION ERROR"<<endl; */
  /*   cerr<<"PRECISION ERROR"<<endl; */
  /* } */

  WP weighted_prob=WP(0);

  if((node_ptr->left!=NULL)&&(node_ptr->right!=NULL)){
    //mpfr::mpreal weighted_prob= (pow(mpfr::mpreal(2),-leaf_codelength) + pow(mpfr::mpreal(2),-recursive_CTW_codelength_mpfr(node_ptr->left,level+1))*pow(mpfr::mpreal(2),-recursive_CTW_codelength_mpfr(node_ptr->right,level+1))) / mpfr::mpreal(2);

    WP left_prob=recursive_CTW_prob(node_ptr->left,level+1, P0Prob );//,globalProb); //,only_kpo,min_level);
    WP right_prob=recursive_CTW_prob(node_ptr->right,level+1 ,  P0Prob );//,globalProb); //-1,only_kpo,min_level);

    //cout<<"no_split_prob: "<<node_ptr->no_split_prob<<endl;

    /*WP weighted_prob= (skip_level ?
				 left_prob*right_prob:
				 leaf_prob*(node_ptr->no_split_prob) + left_prob*right_prob*(1-node_ptr->no_split_prob)  );
    */

    weighted_prob= leaf_prob*(node_ptr->no_split_prob) + left_prob*right_prob*(WP(1.0)-node_ptr->no_split_prob);
    double w =weighted_prob.getWeightProb(); 
    if((w<0)||(w>1))
      std::cerr<<"something's wrong"<<std::endl;
    //cout << "level: "<<level<<" weighted_prob: "<<weighted_prob<<"leaf prob: "<<leaf_prob<<endl;

  }
   

  //now update counts and dist
  node_ptr->slice->getPopIdCounts(node_ptr->cell_counts);
  unsigned int alphabet_size= root->get_whole_pc().get_number_of_pops();
  node_ptr->leaf_dist.resize(alphabet_size);
  if(!(knownroot && (node_ptr==root)))
    for(unsigned i=0;i<node_ptr->leaf_dist.size();i++)
      node_ptr->leaf_dist[i]= seqKTEstimator<WP>(node_ptr->cell_counts,i);
  else
    for(unsigned i=0;i<node_ptr->leaf_dist.size();i++)
 //     node_ptr->leaf_dist[i]= MLEstimator<WP>(node_ptr->cell_counts,i);
       node_ptr->leaf_dist[i]= root->get_whole_pc().get_P0Dist()[i];
  
  
  if((node_ptr->left!=NULL)&&(node_ptr->right!=NULL)){
    node_ptr->leaf_posterior_CTW = node_ptr->no_split_prob* leaf_prob / weighted_prob;  
    return weighted_prob;
  }else{
    node_ptr->leaf_posterior_CTW = WP(1);
    return leaf_prob;
  }


}



template <class TreeTraits> 
void T_RPTree<TreeTraits>::logical_CTS_prune(){
  CGAL_precondition(root!=NULL);
  
  if(root)
    recursive_logical_CTS_prune(root);
}


template <class TreeTraits> 
void T_RPTree<TreeTraits>::recursive_logical_CTS_prune(Tree_node * node_ptr){
  CGAL_precondition(node_ptr!=NULL);
  node_ptr->pruned=(node_ptr->leaf_posterior_CTS() > node_ptr->internal_posterior_CTS());
  if((node_ptr->left!=NULL)&&(node_ptr->right!=NULL)){
    recursive_logical_CTS_prune(node_ptr->left);
    recursive_logical_CTS_prune(node_ptr->right);
  }
}


template <class TreeTraits> 
typename T_RPTree<TreeTraits>::FT T_RPTree<TreeTraits>::DTPrune(){
  CGAL_precondition(root!=NULL);

  typedef typename Point_cloud_slice::CountVec CountVec;
  CountVec cellCounts;
  root->slice->getPopIdCounts(cellCounts);
  FT leaf_cost = KTEstimator<CountVec,FT>(cellCounts, cellCounts.size());
  
  if((root->left==NULL)&&(root->right==NULL)){
    root->pruned = true;
    return leaf_cost; //no tree description cost
  }else{
    FT internal_cost = recursive_DTPrune(root);
    if(leaf_cost<internal_cost){
      root->pruned = true;
      return leaf_cost+1; //1 bit to describe if root is internal or not
    }else{
      root->pruned = false;
      return internal_cost+1; //1 bit to describe if root is internal or not
    }
      
  }
}


template <class TreeTraits> 
typename T_RPTree<TreeTraits>::FT T_RPTree<TreeTraits>::recursive_DTPrune(Tree_node * node_ptr){
  CGAL_precondition(node_ptr!=NULL);
  CGAL_precondition(node_ptr->left!=NULL);
  CGAL_precondition(node_ptr->right!=NULL);

  FT total_cost;
  bool left_is_terminal = (node_ptr->left->left==NULL)&&(node_ptr->left->right==NULL);
  bool right_is_terminal = (node_ptr->right->left==NULL)&&(node_ptr->right->right==NULL);
  if(left_is_terminal&&right_is_terminal)
    total_cost=0; //no tree description cost
  else if(left_is_terminal||right_is_terminal)
    total_cost=1; // just 1 bit to say whether it is creation or accretion
  else
    total_cost=log2(3); // three possibilities creation, accreation or merge
  
  Tree_node * ptri = node_ptr->left;
  for(int i=0;i<2;i++){
    typedef typename Point_cloud_slice::CountVec CountVec;
    CountVec cellCounts;
    ptri->slice->getPopIdCounts(cellCounts);
    FT leaf_cost_i = KTEstimator<CountVec,FT>(cellCounts, cellCounts.size());
     
    FT internal_cost_i=0;//0 is irrelevant, just to avoid undefined stuff 
    bool ptri_is_terminal = (ptri->left==NULL)&&(ptri->right==NULL);
    if(!ptri_is_terminal)
      internal_cost_i= recursive_DTPrune(ptri);
    
    ptri->pruned = ptri_is_terminal || (leaf_cost_i < internal_cost_i);
    total_cost+= (ptri->pruned?leaf_cost_i:internal_cost_i);
    //process the other child
    ptri = node_ptr->right;
  }
  
  return total_cost;
    
}

template <class TreeTraits> 
typename T_RPTree<TreeTraits>::FT T_RPTree<TreeTraits>::naturalPrune(){
  CGAL_precondition(root!=NULL);
  
  return recursive_naturalPrune(root);
}

template <class TreeTraits> 
typename T_RPTree<TreeTraits>::FT T_RPTree<TreeTraits>::recursive_naturalPrune(Tree_node * node_ptr){
  CGAL_precondition(node_ptr!=NULL);
  
  typedef typename Point_cloud_slice::CountVec CountVec;
  
  CountVec cellCounts;
  node_ptr->slice->getPopIdCounts(cellCounts);

  FT leaf_cost = KTEstimator<CountVec,FT>(cellCounts, cellCounts.size()) + 1;
  
  if((node_ptr->left!=NULL)&&(node_ptr->right!=NULL)){
    FT internal_cost = recursive_naturalPrune(node_ptr->left) +
                       recursive_naturalPrune(node_ptr->right) + 1;
    
    if(leaf_cost<internal_cost){
      node_ptr->pruned=true;
      node_ptr->cost=leaf_cost;
    }else{
      node_ptr->pruned=false;
      node_ptr->cost=internal_cost;
    }
  }else{
    node_ptr->pruned=true;
    node_ptr->cost=leaf_cost -1; //-1 because there is no choice: must be a leaf
  }

  return node_ptr->cost;
 
}

template <class TreeTraits> 
typename T_RPTree<TreeTraits>::FT T_RPTree<TreeTraits>::prune(){
  CGAL_precondition(root!=NULL);
  
  Pruning_criterion cost_f;
  FT initial=cost_f.initial(root->rep); 
  FT total_cost=recursive_prune(root,0)+initial;
  root->cost+=initial;
  root->leaf_cost+=initial;
  return total_cost;
}

template <class TreeTraits> 
typename T_RPTree<TreeTraits>::FT T_RPTree<TreeTraits>::recursive_prune(Tree_node * node_ptr, int level){
  CGAL_precondition(node_ptr!=NULL);

  Pruning_criterion cost_f;
  FT leaf_cost=cost_f.leaf(node_ptr->rep,level);
  node_ptr->leaf_cost=leaf_cost;

  if((node_ptr->left!=NULL)&&(node_ptr->right!=NULL)){
    
    FT internal_cost=recursive_prune(node_ptr->left,level+1)+ recursive_prune(node_ptr->right,level+1) + cost_f.split(node_ptr->rep,node_ptr->left->rep,node_ptr->right->rep,*(node_ptr->cut_geom));
  
    //now, children are pruned
    //let's see at this level
  
    if(leaf_cost<internal_cost){
      //let's make the node a leaf 
      //_recursive_deallocate(node_ptr);
      //logical prune
      node_ptr->pruned=true;
      node_ptr->cost=leaf_cost;
      
    }else 
      node_ptr->cost=internal_cost;
    
  }else{
      node_ptr->cost=leaf_cost;
      node_ptr->pruned=true;
  }
      
  return node_ptr->cost;
}

template <class TreeTraits> 
typename T_RPTree<TreeTraits>::FT T_RPTree<TreeTraits>::total_leaf_cost(){
  CGAL_precondition(root!=NULL);
 
  return recursive_total_leaf_cost(root);
}

template <class TreeTraits> 
typename T_RPTree<TreeTraits>::FT T_RPTree<TreeTraits>::recursive_total_leaf_cost(Tree_node* node){
   CGAL_precondition(node!=NULL);
   if((node->left==NULL)&&(node->right==NULL)||node->pruned)
     return node->cost;
   else 
     return recursive_total_leaf_cost(node->left) + recursive_total_leaf_cost(node->right);
}

/*
template <class TreeTraits>
void T_RPTree<TreeTraits>::get_codebook(std::list<std::pair<Point_d,FT> > & wcodebook){
  CGAL_precondition(root!=NULL);
  recursive_get_codebook(root,wcodebook,0);
}

template <class TreeTraits>
void T_RPTree<TreeTraits>::recursive_get_codebook(Tree_node* node, std::list<std::pair<Point_d,FT> > & wcodebook, int level){
   CGAL_precondition(node!=NULL);  
   if((node->left==NULL)&&(node->right==NULL)||node->pruned)
     wcodebook.push_back(std::make_pair(node->rep.get_center(),pow(2,-level)));
   else{ 
     recursive_get_codebook(node->left,wcodebook,level+1);
     recursive_get_codebook(node->right,wcodebook,level+1);
   }
   
}
*/

/* template <class TreeTraits> */
/* void T_RPTree<TreeTraits>::shuffle_population_ids(){ */
/*   CGAL_precondition(root!=NULL);   */
/*   root->get_whole_pc().shuffle_population_ids(); */
/* } */



template <class TreeTraits>
void T_RPTree<TreeTraits>::reset_pruning(){
  CGAL_precondition(root!=NULL);
  recursive_reset_pruning(root);
}

template <class TreeTraits>
void T_RPTree<TreeTraits>::recursive_reset_pruning(Tree_node* node){
  CGAL_precondition(node!=NULL);
  node->pruned=((node->left==NULL)&&(node->right==NULL));
  if(node->left!=NULL)
    recursive_reset_pruning(node->left);

  if(node->right!=NULL)
    recursive_reset_pruning(node->right);

}



#endif
