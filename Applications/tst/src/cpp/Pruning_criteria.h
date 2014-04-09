
#ifndef _PRUNING_CRITERIA_H_
#define _PRUNING_CRITERIA_H_

#include "RPTree.h"

#include "Representatives.h"
///This functor helps in defining if a node should be kept as a leaf or as an internal(=splitting) one 
///according to model+data description cost
///using distance to flag criterion
template <class PointcloudSlice, class Codelength_functor_type>
class T_Pruning_distance_to_flag_functor{
  
public:
//  typedef typename NodeTraits::Point_cloud_slice_type  PointcloudSlice;
  typedef typename PointcloudSlice::K		Kernel;
  typedef typename PointcloudSlice::iterator	iterator;
  typedef typename PointcloudSlice::point_d_iterator	point_d_iterator;
  typedef typename PointcloudSlice::tuple	tuple;

  typedef typename Kernel::FT			FT;
  typedef typename Kernel::Point_d		Point_d;
  typedef typename Kernel::Vector_d		Vector_d;
  
//  typedef T_RPTree_node<NodeTraits,T_Pruning_distance_to_flag_functor<NodeTraits,Codelength_functor_type> > TreeNode;
  
  typedef T_mean_representative<PointcloudSlice> Representative;
  
public:


  ///Cost of describing the split of the given internal node (= cost of representing the left/right representatives (as a shift from parent representative))
  ///Only model description cost
  FT split(Representative & parent_rep, Representative & left_child_rep, Representative & right_child_rep ){//representatives could be seen as a coding hypothesis, thus it would make sense to calculate them here, but this would lead to inefficiencies due multiple calculations
//     CGAL_precondition(node_ptr != NULL);
//     CGAL_precondition(node_ptr->left != NULL);
//     CGAL_precondition(node_ptr->right != NULL);
//  
    // cost of representing the two new centers 
    //1 bit per new node for tree description
  
    Codelength_functor_type codelength_f;
//    return 2 + codelength_f.cost(node_ptr->rep.get_rep(),node_ptr->left->rep.get_rep()) + codelength_f.cost(node_ptr->rep.get_rep(),node_ptr->right->rep.get_rep()); 
      return 2 + codelength_f.cost(left_child_rep.get_center()-parent_rep.get_center()) + codelength_f.cost(right_child_rep.get_center()-parent_rep.get_center()); 
      
  }
  
  ///Cost of describing this node as a leaf (=encode the vectors defined by the Representative and each point)
  ///Only data description cost
  FT leaf(Representative & rep, int level){
    //CGAL_precondition(node_ptr != NULL);
 
    Codelength_functor_type codelength_f;

    FT leaf=0;
    for(point_d_iterator it=rep.get_slice_ptr()->get_begin_point_d();it!=rep.get_slice_ptr()->get_end_point_d();it++){
      leaf+=codelength_f.cost(*it-rep.get_center() ) + level; 
    }
    //we describing a slice belonging to a leaf we need to know when it is going to finish, we therefore describe the size
    //this is non sequential
    //return leaf + int_code_length(node_ptr->slice->size()); 
    
    //SEQUENTIAL VERSION: describe leaf
    return leaf;
  }

  ///Cost of describing the first (root) representative with respect to the ORIGIN
  ///should be called only with root node, otherwise it has no sense
  ///Only model description cost
  FT initial(Representative & root_rep){
    //CGAL_precondition(root != NULL);
    
    Codelength_functor_type codelength_f;
    
    return codelength_f.cost(root_rep.get_center()-Point_d(root_rep.get_center().dimension(),CGAL::ORIGIN)) +1;//1 bit for tree description
    
  }
};



///This functor helps in defining if a node should be kept as a leaf or as an internal(=splitting) one 
///according to model+data description cost
///using bounding ball coding criterion
template <class PointcloudSlice, class Codelength_functor_type>
class T_Pruning_enc_ball_functor{
  
public:
  typedef typename PointcloudSlice::K		Kernel;
  typedef typename PointcloudSlice::iterator	iterator;
  typedef typename PointcloudSlice::point_d_iterator	point_d_iterator;
  typedef typename PointcloudSlice::tuple	tuple;

  typedef typename Kernel::FT			FT;
  typedef typename Kernel::Point_d		Point_d;
  typedef typename Kernel::Vector_d		Vector_d;

  typedef T_enc_ball_representative<PointcloudSlice> Representative;
  
public:
  ///Cost of describing the split of the given internal node (= cost of representing the two new balls INSTEAD OF the parent one + tree description) 
  ///Only model description cost
  FT split(Representative & parent_rep, Representative & left_child_rep, Representative & right_child_rep ){//representatives could be seen as a coding hypothesis, thus it would make sense to calculate them here, but this would lead to inefficiencies due multiple calculations
    // cost of describing the two new balls minus the cost of describing the parent ball
    //1 bit per new node for tree description
  
    Codelength_functor_type codelength_f;
//    Point_d orig(parent_rep.get_center().dimension(),CGAL::ORIGIN);

    return 2  
      - codelength_f.cost(parent_rep.get_center()-CGAL::ORIGIN) - codelength_f.double_code_length( CGAL::sqrt(CGAL::to_double(parent_rep.get_squared_radius())))
      + codelength_f.cost(left_child_rep.get_center()-CGAL::ORIGIN) + codelength_f.double_code_length( CGAL::sqrt(CGAL::to_double(left_child_rep.get_squared_radius()))) 
      + codelength_f.cost(right_child_rep.get_center()-CGAL::ORIGIN) + codelength_f.double_code_length( CGAL::sqrt(CGAL::to_double(right_child_rep.get_squared_radius()))); 
      
  }
  
  ///Cost of describing this node as a leaf (=encode the points with the help of the representative (hypothesis))
  ///i.e. points uniformly distributed in the sphere containing them and probability of being in this the sphere=2^-level
  ///Only data description cost
  FT leaf(Representative & rep, int level){

    Codelength_functor_type codelength_f;

    
    FT one_point_in_sphere_cost;
    if(rep.get_squared_radius()==0)
      one_point_in_sphere_cost=0;
    else
      one_point_in_sphere_cost=codelength_f.uniform_sphere(rep.get_squared_radius());//,rep.get_center().dimension())
    
//    CGAL_assertion(one_point_in_sphere_cost>=0);
  
    if(one_point_in_sphere_cost<0)
      one_point_in_sphere_cost=0;
  
//     FT leaf=0;
// 
//     for(point_d_iterator it=rep.get_slice_ptr()->get_begin_point_d();it!=rep.get_slice_ptr()->get_end_point_d();it++){
//       leaf+=one_point_in_sphere_cost + level; 
//     }

    return one_point_in_sphere_cost*(rep.get_slice_ptr()->get_end_point_d()-rep.get_slice_ptr()->get_begin_point_d()) ;
  }

  ///Cost of root node (just 1 bit) (the description for the rest of the nodes is included in the splitting cost (2=adding to new nodes) )
  ///should be called only with root node, otherwise it has no sense
  ///Only model description cost
  FT initial(Representative & root_rep){
    
    
    return 1;//1 bit for tree description (root)
    
  }
  
};

  


///This functor helps in defining if a node should be kept as a leaf or as an internal(=splitting) one 
///by calculating the term for the mutual information corresponding to the node and the subtrees

template <class PointcloudSlice>
class T_Pruning_mut_info_functor{
  
public:
//  typedef typename NodeTraits::Point_cloud_slice_type  PointcloudSlice;
  typedef typename PointcloudSlice::K		Kernel;
  typedef typename PointcloudSlice::iterator	iterator;
  typedef typename PointcloudSlice::point_d_iterator	point_d_iterator;
  //typedef typename PointcloudSlice::tuple	tuple;

  typedef typename Kernel::FT			FT;
  typedef typename Kernel::Point_d		Point_d;
  typedef typename Kernel::Vector_d		Vector_d;
  
  typedef T_mut_info_representative<PointcloudSlice> Representative;

  typedef Point_cloud::size_type size_type;
  typedef vector<size_type> CountVec; 

  
public:

  
  
  FT lmbda(size_type n){
    CGAL_assertion(n>0);
//    return 1.0/sqrt((FT)n);
//      return 1.0/(FT)n;
//	return 1.0/(FT)n*n;
      return 1.0/sqrt(sqrt((FT)n));
    
  }

  ///split cost: 0
  FT split(Representative & parent_rep, Representative & left_child_rep, Representative & right_child_rep ){
// A BUG HERE	FT aux=log2(left_child_rep.get_slice_ptr()->size()) - log2(parent_rep.get_slice_ptr()->size());
// 	return aux;// should be log*

    return 0;
  }
  
  ///mutual information for this node (considered as a leaf)
  FT leaf(Representative & rep, int level){
    
    
    CountVec cellCounts;
    rep.get_slice_ptr()->getPopIdCounts(cellCounts);

    const CountVec & globalCounts=rep.get_slice_ptr()->get_whole_pc().getCounts();
    
    size_type totalGlobalCounts=0;

    for(CountVec::const_iterator it=globalCounts.begin();it!=globalCounts.end();it++) 
      totalGlobalCounts+=*it;

    size_type totalCellCounts=0;
  
//     size_type w=0;
    FT globalProbLength=0.0;

    int i=0;
    for(CountVec::iterator it=cellCounts.begin();it!=cellCounts.end();it++, i++) {
      totalCellCounts+=*it;
      FT p_i=(FT)globalCounts[i]/(FT)totalGlobalCounts;
      FT log2_p_i = log2(p_i);
      FT c_i=cellCounts[i];
      globalProbLength+=-c_i*log2_p_i;
//       w+=*it * *it;
    }
    
    CGAL_assertion(totalGlobalCounts>0);
    CGAL_assertion(totalCellCounts>0);

    if(totalCellCounts==totalGlobalCounts)//at root level, cost should be 0 by def.
      return 0.0;

    
    FT ktLength=KTEstimator<CountVec,FT>(cellCounts, globalCounts.size());
    FT aux=(ktLength-globalProbLength)/totalGlobalCounts; //normalized by totalcellcounts then ponderated by pcell
    return aux;
  
  
    size_type n_of_pops=globalCounts.size();
    
/*    FT lambda_star=(FT)n_of_pops*((FT)(totalCellCounts*totalCellCounts) - (FT)w)/((FT)(totalCellCounts-1)*((FT)(n_of_pops*w) - (FT)(totalCellCounts*totalCellCounts)));
    if(lambda_star>1)
      lambda_star=1;*/
//    CGAL_assertion(lambda_star>=0.0);
//    CGAL_assertion(lambda_star<=1.0);

    
//      rep.set_lambda(lambda_star);
    
    
    FT cell_KL_divergence=0;
    for(int i=0;i!=n_of_pops;i++){//sum over populations
      //ML estimation for population globally
      FT p_ML_popGlobal=(FT)globalCounts[i]/(FT)totalGlobalCounts;
      //ML estimation for population in the cell
      FT p_ML_popCell=(FT)cellCounts[i]/(FT)totalCellCounts;
      //shrinkage
      FT l=lmbda(totalCellCounts);
      
      FT p_SH_cell = l * p_ML_popGlobal + (1-l) * p_ML_popCell;

      if(i!=0)	//equal sized populations for KT 
	CGAL_assertion(globalCounts[i]==globalCounts[i-1]);
	  
      FT p_KT_cell = ((FT)cellCounts[i]+0.5)/((FT)totalCellCounts + globalCounts.size()/2.0);
      CGAL_assertion(p_KT_cell>0);
      
      CGAL_assertion(p_ML_popGlobal>0);
      CGAL_assertion(p_SH_cell>0);
//      cell_KL_divergence+=p_SH_cell*(log2(p_SH_cell)-log2(p_ML_popGlobal));

//      cell_KL_divergence+=p_KT_cell*(log2(p_KT_cell)-log2(p_ML_popGlobal));
      cell_KL_divergence+=p_ML_popCell*(log2(p_KT_cell)-log2(p_ML_popGlobal));

      
    } 

    FT pcell=(FT)totalCellCounts/(FT)totalGlobalCounts;
    FT aux2=- pcell*cell_KL_divergence;
    return aux2; // negative sign because cost needs to be minimized (and we want maximal mutual information)
  }

  ///just 0 here
  FT initial(Representative & root_rep){
    return 0;
  }
};


///This functor helps in defining if a node should be kept as a leaf or as an internal(=splitting) one 
///by calculating codelength using a context tree

template <class PointcloudSlice,class SplitType> //SplitType: dummy parameter
class T_Pruning_seqcodelength_functor{
  
public:
//  typedef typename NodeTraits::Point_cloud_slice_type  PointcloudSlice;
  typedef typename PointcloudSlice::K		Kernel;
  typedef typename PointcloudSlice::iterator	iterator;
  typedef typename PointcloudSlice::point_d_iterator	point_d_iterator;
  //typedef typename PointcloudSlice::tuple	tuple;

  typedef typename Kernel::FT			FT;
  typedef typename Kernel::Point_d		Point_d;
  typedef typename Kernel::Vector_d		Vector_d;
  
  typedef T_prob_representative<PointcloudSlice> Representative;
  typedef typename T_prob_representative<PointcloudSlice>::CountVec CountVec;
  

  typedef Point_cloud::size_type size_type;
  typedef typename SplitType::Cut_geom Cut_geometry;

  
public:

  
  ///split cost: 2 new nodes for tree description
  FT split(Representative & parent_rep, Representative & left_child_rep, Representative & right_child_rep , Cut_geometry &  dummy){
    ///QUICK HACK + 1 for cut type description (hypersphere or hyperplane) 
//#define NORMAL_RP 1
//#ifdef NORMAL_RP 
    return 2;
//#else
    /* i comment it out just to be sure
    cerr<<"cut optimize, adding 1 bit"<<endl;
    return 3;
    */
//#endif
  }
  
  ///code length for this node (considered as a leaf)
  FT leaf(Representative & rep, int level){
    
    
    CountVec cellCounts;
    rep.get_slice_ptr()->getPopIdCounts(cellCounts);

    size_type totalCellCounts=0;

    for(typename CountVec::const_iterator it=cellCounts.begin();it!=cellCounts.end();it++) 
      totalCellCounts+=*it;

  
    //CGAL_assertion(totalCellCounts>0);

   
    vector<FT> dist(cellCounts.size());
    for(unsigned i=0;i<cellCounts.size();i++) 
      dist[i]=((FT)cellCounts[i]+0.5)/((FT)totalCellCounts + cellCounts.size()/2.0);
      
    rep.set_rep(dist);
    rep.set_counts(cellCounts);

    FT ktLength=KTEstimator<CountVec,FT>(cellCounts, cellCounts.size());
    
    return ktLength;
  
  }

  ///1 bit for tree root description
  FT initial(Representative & root_rep){
    return 1;
  }
};


///This functor helps in defining if a node should be kept as a leaf or as an internal(=splitting) one 
///by calculating codelength using a context tree
///takes into account axis optimization (axis parallel or pca based) and splitting point
/// resp log(dim) + log(cell_size) ( UNIFORM PRIOR)
///also considers hypersphere cut (1 bit to say hypersphere or hyperplane)
///in case of hypersphere, only splitting index to be described : log(cell_size)
template <class PointcloudSlice, class SplitType>
class T_Pruning_seqcodelength_color_opt_functor{
  
public:
//  typedef typename NodeTraits::Point_cloud_slice_type  PointcloudSlice;
  typedef typename PointcloudSlice::K		Kernel;
  typedef typename PointcloudSlice::iterator	iterator;
  typedef typename PointcloudSlice::point_d_iterator	point_d_iterator;
  //typedef typename PointcloudSlice::tuple	tuple;

  typedef typename Kernel::FT			FT;
  typedef typename Kernel::Point_d		Point_d;
  typedef typename Kernel::Vector_d		Vector_d;
  
  typedef T_prob_representative<PointcloudSlice> Representative;
  typedef typename T_prob_representative<PointcloudSlice>::CountVec CountVec;
  

  typedef Point_cloud::size_type size_type;

  typedef typename SplitType::Cut_geom Cut_geometry;
  
public:

  
  ///split cost: 2 new nodes for tree description
  ///1 bit: sphere or plane
  ///plane:+splitting direction and splitting point
  ///sphere: splitting point
  //  FT split(Representative & parent_rep, Representative & left_child_rep, Representative & right_child_rep ){
  //KLUDGE: i need to pass the cut geometry, representative is just made from slice, it doesn't know the cut
  //in fact: pruning criterion and splitters should be more connected now
  FT split(Representative & parent_rep, Representative & left_child_rep, Representative & right_child_rep , Cut_geometry & cut_geom){
    //cerr<<"split cost: "<<1.0 + log2(parent_rep.get_slice_ptr()->get_dim()) + log2(parent_rep.get_slice_ptr()->size())<<endl;

    //TRY WITH just 2.0 (describe just tree structure, not geometry)(equivalent to weighting)
    return 2.0;
    ///////////////////////////////////

    if(cut_geom.which()==1)//hyperplane
      return 2.0 + 1.0 + log2(parent_rep.get_slice_ptr()->get_dim()) + log2(parent_rep.get_slice_ptr()->size());
    else //hypersphere
      return 2.0 + 1.0 + log2(parent_rep.get_slice_ptr()->size());
      
  }
  
  ///code length for this node (considered as a leaf)
  FT leaf(Representative & rep, int level){
    
    
    CountVec cellCounts;
    rep.get_slice_ptr()->getPopIdCounts(cellCounts);

    size_type totalCellCounts=0;

    for(typename CountVec::const_iterator it=cellCounts.begin();it!=cellCounts.end();it++) 
      totalCellCounts+=*it;

  
    //CGAL_assertion(totalCellCounts>0);

   
    vector<FT> dist(cellCounts.size());
    for(unsigned i=0;i<cellCounts.size();i++) 
      dist[i]=((FT)cellCounts[i]+0.5)/((FT)totalCellCounts + cellCounts.size()/2.0);
      
    rep.set_rep(dist);
    rep.set_counts(cellCounts);

    FT ktLength=KTEstimator<CountVec,FT>(cellCounts, cellCounts.size());
    
    return ktLength;
  
  }

  ///1 bit for tree root description
  FT initial(Representative & root_rep){
    return 1;
  }
};


///A dummy pruning functor, used just for defining representative class
///which is used for storing already seen points with associated color

template <class PointcloudSlice>
class T_NOPruning_functor{
  
public:
//  typedef typename NodeTraits::Point_cloud_slice_type  PointcloudSlice;
  typedef typename PointcloudSlice::K		Kernel;
  typedef typename PointcloudSlice::iterator	iterator;
  typedef typename PointcloudSlice::point_d_iterator	point_d_iterator;
  //typedef typename PointcloudSlice::tuple	tuple;

  typedef typename Kernel::FT			FT;
  typedef typename Kernel::Point_d		Point_d;
  typedef typename Kernel::Vector_d		Vector_d;
  
  typedef T_seenPoints_representative<PointcloudSlice> Representative;

  typedef Point_cloud::size_type size_type;
//  typedef vector<size_type> CountVec; 

  
public:

  
/*  ///dummy split cost: 0
  FT split(Representative & parent_rep, Representative & left_child_rep, Representative & right_child_rep ){
    return 0;
  }
  
  ///dummy code length for this node (considered as a leaf)
  FT leaf(Representative & rep, int level){
    
    return 0;
  
  }

  ///dummy
  FT initial(Representative & root_rep){
    return 0;
  }*/
};



#endif
