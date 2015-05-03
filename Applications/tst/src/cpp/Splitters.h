#ifndef _TREE_NODE_SPLITTERS_H_
#define _TREE_NODE_SPLITTERS_H_

#include "Dim_d_tools.h"
#include <algorithm>
//#include "boost/tuple/tuple.hpp"

#include <CGAL/point_generators_d.h>
//#include <CGAL/Kernel_d/Hyperplane_d.h>
//#include <CGAL/Kernel_d/Sphere_d.h>

// This file implements seveal strategies to split a point cloud


#include "boost/variant.hpp"
#include <CGAL/enum.h>

///This class is used to represent a distance split. 
///We define this since CGAL::Sphere_d is not based on (center,radius)
template<class Kernel>
class My_Sphere_d{
public:
  typedef typename Kernel::FT FT;
  typedef typename Kernel::Point_d Point_d;

  Point_d center;
  FT squared_radius;

  My_Sphere_d(Point_d c, FT r):center(c),squared_radius(r){}
  CGAL::Oriented_side oriented_side(Point_d p){
    return CGAL::Oriented_side(CGAL::Bounded_side(CGAL_NTS compare(squared_radius,
                                       CGAL::squared_distance(center,p))) * CGAL::CLOCKWISE); //CLOCKWISE ?
  }
};

///This class represents the geometry of the object separating two slices which in this case can be either a My_Sphere_d or a CGAL::Hyperplane_d.
///The two options are handled internally with a boost::variant (not really necessary, could be changed).
template<class Kernel>
class Cut_geometry{
protected:
  boost::variant< My_Sphere_d<Kernel>,typename Kernel::Hyperplane_d> cut;
public:
  typedef typename Kernel::FT FT;
  typedef typename Kernel::Point_d Point_d;

  Cut_geometry<Kernel>(My_Sphere_d<Kernel> sphere):cut(sphere){}
  Cut_geometry<Kernel>(typename Kernel::Hyperplane_d hyperplane):cut(hyperplane){}
  CGAL::Oriented_side oriented_side(Point_d p){
    if(cut.which()==1)
      return boost::get<typename Kernel::Hyperplane_d >(cut).oriented_side(p);
    else
      return boost::get<My_Sphere_d<Kernel> >(cut).oriented_side(p);
    
  }
  int which(){
    return cut.which();
  }
  
  typename Kernel::Hyperplane_d& getHyperplane(){
    return boost::get<typename Kernel::Hyperplane_d >(cut);
  }
  My_Sphere_d<Kernel>& getSphere(){
    return boost::get<My_Sphere_d<Kernel> >(cut);
  }


};

#include <boost/random/normal_distribution.hpp>
#include <boost/random/uniform_real.hpp> 
#include <boost/random/variate_generator.hpp>
#include <vector>

template<typename Tuple, std::size_t N>
  class T_lessTup{

 public:
  bool operator()(const Tuple& left, const Tuple& right) const{ 
    return left.template get<N>() < right.template get<N>(); 
  }
};

template <int element, class Type, class Iterator>
struct GetIthElement{
    Type operator()(Iterator i) const
    {
      return i->template get<element>();
    }
  };


#include <boost/algorithm/minmax_element.hpp>
  
template <class PointcloudSlice>
class T_RPMAX_splitter_functor{

  
public:
  typedef typename PointcloudSlice::K           Kernel;
  typedef typename PointcloudSlice::iterator    iterator;
  typedef typename PointcloudSlice::point_d_iterator    point_d_iterator;
 // typedef typename PointcloudSlice::proj_iterator    proj_iterator;
  typedef typename PointcloudSlice::tuple       tuple;
  typedef typename PointcloudSlice::size_type index_type;
  typedef typename PointcloudSlice::TupleToProj TupleToProj;

  typedef typename Kernel::FT                   FT;
  typedef typename Kernel::Point_d              Point_d;
  typedef typename Kernel::Vector_d              Vector_d;

  typedef typename Kernel::Hyperplane_d         Hyperplane_d;
  typedef Cut_geometry<Kernel>  Cut_geom;

protected:  

  typedef boost::random::mt19937 RNGType;
  
  static unsigned int dim;

  //random number generator shared among boost variate_generators
  static RNGType rng;
  
  //JITTER
  static boost::variate_generator<RNGType &,boost::uniform_real<FT> >* bound_unif;
  static boost::variate_generator<RNGType &,boost::uniform_real<FT> >* bound_unif01;
  
  static boost::variate_generator<RNGType &,boost::normal_distribution<FT> > * bound_normal;
 
public:  

  static void init_random_vec_gen(unsigned int _dim, unsigned int seed){
    //check if it's already initialized
    CGAL_precondition(bound_unif == NULL);
    CGAL_precondition(bound_unif01 == NULL);
    CGAL_precondition(bound_normal == NULL);
    
    dim=_dim;
    
    rng.seed(seed);

    boost::uniform_real<FT> ureal(-1, 1);
    bound_unif=new boost::variate_generator<RNGType &,boost::uniform_real<FT> > (rng,ureal);

    boost::uniform_real<FT> ureal01(0, 1);
    bound_unif01=new boost::variate_generator<RNGType &,boost::uniform_real<FT> > (rng,ureal01);

    
    boost::normal_distribution<FT> norm_dist(0.,1.);
    bound_normal=new boost::variate_generator<RNGType &,boost::normal_distribution<FT> >(rng,norm_dist);

    
  }

  Vector_d random_dir( ){ //unit vector (as in dasgupta's paper which is != kpotufe's paper)
    CGAL_precondition(bound_normal != NULL);

    std::vector<FT> coords;
    coords.reserve(dim);
    coords.resize(dim);
    for(unsigned i=0;i<dim;i++)
      coords[i]=(*bound_normal)();
    
    Vector_d dir = Point_d(coords.size(),coords.begin(), coords.end() ) -CGAL::ORIGIN;
    return dir/CGAL::sqrt(dir.squared_length());
  }


    ///REMARK: points p going to the left must yield Cut_geom.oriented_side(p) in {-1,0}
  ///REMARK: points p going to the right must yield Cut_geom.oriented_side(p)=1
  //SIMPLE BUT BALANCED VERSION 
  Cut_geom operator_parenthesis_very_small_jitter(PointcloudSlice& all, PointcloudSlice& left, PointcloudSlice& right)
  {
    CGAL_precondition(all.size() > 1);//otherwise nothing to split
    CGAL_precondition(bound_normal != NULL);
    CGAL_precondition(bound_unif01 != NULL);
    
    Vector_d proj_vec = random_dir();

    //projection value is in position 1 of the tuple
    for(iterator ii=all.begin();ii!=all.end();ii++)
      ii->template get<1>() = (ii->template get<0>() - CGAL::ORIGIN)*proj_vec;

    typedef T_lessTup<tuple,1> Comp; 
    Comp comp;
    
    
    //perform the quicksort-like step
    //relative position of the pivot for median split
    //when the number of elements is even, we can just take as pivot the element located at n/2=floor((n+1)/2)
    //when the number of elements is odd, we can just take as pivot the element located at (n+1)/2=floor((n+1)/2)
    typename PointcloudSlice::index_type pivot_rel_pos=(all.size()+1)/2-1;
    if(all.size()>2){
      if(all.size()%2){//odd  e.g.1,2,3 2 options :  {1,2}{3} (given by pivot_rel_pos) or {1}{2,3} 
        if((*bound_unif01)()<0.5)
          pivot_rel_pos--;
      }else{//even three options e.g. 1,2,3,4 {1,2}{3,4}(given by pivot_rel_pos), {1}{2,3,4} or {1,2,3}{4}
        if((*bound_unif01)()<0.33)
          pivot_rel_pos--;
        else if((*bound_unif01)()<0.66)
          pivot_rel_pos++;
      }
    }
    std::nth_element<iterator>(all.begin(), all.begin()+pivot_rel_pos, all.end(), comp );


    left.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()+pivot_rel_pos);
    right.set_bounds_of_slice(all.get_bound_beg()+pivot_rel_pos+1,all.get_bound_end());
    
    return Hyperplane_d((all.begin()+pivot_rel_pos)->template get<0>(),proj_vec);//Point+normal
  }

  
  
  ///REMARK: points p going to the left must yield Cut_geom.oriented_side(p) in {-1,0}
  ///REMARK: points p going to the right must yield Cut_geom.oriented_side(p)=1
  //SIMPLE VERSION
  //uniform_jitter_at_start
  Cut_geom operator_uniform_jitter_at_beginning(PointcloudSlice& all, PointcloudSlice& left, PointcloudSlice& right,
    int level
  )
  {
    CGAL_precondition(all.size() > 1);//otherwise nothing to split

    
    Vector_d proj_vec = random_dir();

    //projection value is in position 1 of the tuple
    for(iterator ii=all.begin();ii!=all.end();ii++)
      ii->template get<1>() = (ii->template get<0>() - CGAL::ORIGIN)*proj_vec;

    typedef T_lessTup<tuple,1> Comp; 
    Comp comp;
    
    index_type pivot_rel_pos;
    if(!level){//level 0=root : shift everything
      boost::random::uniform_int_distribution<index_type> int_distribution(0, all.size()-2);
      pivot_rel_pos = int_distribution(rng);
    }else //simply the median
      pivot_rel_pos=(all.size()+1)/2-1;

    
    
    //perform the quicksort-like step
    std::nth_element<iterator>(all.begin(), all.begin()+pivot_rel_pos, all.end(), comp );


    left.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()+pivot_rel_pos);
    right.set_bounds_of_slice(all.get_bound_beg()+pivot_rel_pos+1,all.get_bound_end());
    
    return Hyperplane_d((all.begin()+pivot_rel_pos)->template get<0>(),proj_vec);//Point+normal
  }
    
  ///REMARK: points p going to the left must yield Cut_geom.oriented_side(p) in {-1,0}
  ///REMARK: points p going to the right must yield Cut_geom.oriented_side(p)=1
  //CONTAINS DASGUPTA'S VERSION AND ALSO ONE BASED ON THE PROJECTED VALUES
  Cut_geom operator()(PointcloudSlice& all, PointcloudSlice& left, PointcloudSlice& right,int level)
  {
    CGAL_precondition(all.size() > 1);//otherwise nothing to split
    CGAL_precondition(bound_unif != NULL);

#define DASGUPTA
#ifndef NDEBUG
            cout<<"D";
            cout.flush();
#endif    
            
#ifdef PROJVERSION    
    CGAL_precondition(bound_unif01 != NULL);

#endif       

    if(all.all_equal() ){//refuse to split
      left.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()-1);
      right.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()-1);
      return Hyperplane_d();
    }

    
    
    iterator after_t_iter;
    Vector_d proj_vec;

    do{
      
    //projection value is in position 1 of the tuple
    proj_vec=random_dir();
    
#ifndef NDEBUG
//    cout<<proj_vec<< "SQ_l:"<< proj_vec.squared_length()<<endl;
#endif    
    
    for(iterator ii=all.begin();ii!=all.end();ii++)
      ii->template get<1>() = (ii->template get<0>() - CGAL::ORIGIN)*proj_vec;

    typedef T_lessTup<tuple,1> Comp; 
    Comp comp;
  
    
//// DASGUPTA'S PROCEDURE TO COMPUTE THE MEDIAN AND JITTER
#ifdef DASGUPTA      
    //pick any x
    point_d_iterator x = all.get_begin_point_d();
    //find the distance to the farthest point from it
    T_max_sqdist_to_point_d<Kernel, point_d_iterator> max_sqdist;
    FT max_dist_to_x=CGAL::sqrt(max_sqdist(*x,all.get_begin_point_d(),all.get_end_point_d()));
  
    FT jitter=(*bound_unif)()*(6.*max_dist_to_x /sqrt((FT)dim));
    
     //perform the quicksort-like step
    //relative position of the pivot for median split
    //when the number of elements is even, we can just take as pivot the element located at n/2=floor((n+1)/2)
    //when the number of elements is odd, we can just take as pivot the element located at (n+1)/2=floor((n+1)/2)
    //typename PointcloudSlice::index_type pivot_rel_pos=(all.size()+1)/2-1;
    //std::nth_element<iterator>(all.begin(), all.begin()+pivot_rel_pos, all.end(), lessTuple<tuple,1> );


    typedef GetIthElement<1,FT,iterator> Get;
    
    //this class does it by performing two times nth-element
    //this doesn't work because proj_iterator is const and nth_element needs to write it
     T_median<Kernel,iterator , Comp , Get > median_FT_vec_f2;
     FT median=median_FT_vec_f2(all.begin(),all.end());

//     //use a new vector instead of get<0> 
//     std::vector<FT> projected(all.size());
//     typename PointcloudSlice::size_type j=0;
//     for(iterator ii=all.begin();ii!=all.end();ii++,j++)
//       projected[j] = ii->template get<1>() ;
//     T_median<Kernel,typename std::vector<FT>::iterator > median_FT_vec_f;
//     FT median=median_FT_vec_f(projected.begin(),projected.end());
//     
//     cout<<"MEDIAN"<<median<<endl;

    
    
    FT split_at=median+jitter;
    
    
#endif    

    
#if 0
    ///INSTEAD OF DASGUPTA'S PROCEDURE WE USE THE FOLLOWING
    std::pair< iterator, iterator > minmax=boost::minmax_element(all.begin(),all.end(),comp);
  
    FT split_at=(*bound_unif01)() * (minmax.second->template get<1>() - minmax.first->template get<1>())
                + minmax.first->template get<1>();

#endif    

                
    //sorting is needed 
    std::sort(all.begin(),all.end(),comp);

    //let's put it in a tuple to be able to use lesstTuple
    tuple tt;
    tt.template get<1>()=split_at;

    
    //items <= median+jitter
    //Returns an iterator pointing to the first element in the range [first,last) which compares greater than val.
      after_t_iter=std::upper_bound(all.begin(),all.end(),tt,comp);
      //if one of the slices is empty it should be because projection gave the same result (highly improbable)
      //let's do it again: do-while
      if((after_t_iter==all.end())||(after_t_iter==all.begin())){
#ifndef NDEBUG
//        for(iterator i=all.begin();i!=all.end();i++){
//          cout<<i->template get<0>()<<" proj: "<<i->template get<1>()<<endl;
//        }
#endif
          
#ifndef NDEBUG
//         cout<<".";
//         cout.flush();
#endif

        
      }
    }while((after_t_iter==all.end())||(after_t_iter==all.begin()));
          
    iterator t_iter=after_t_iter-1;

    typename PointcloudSlice::size_type rel_pos= t_iter - all.begin();
    left.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()+rel_pos);
    right.set_bounds_of_slice(all.get_bound_beg()+rel_pos+1,all.get_bound_end());

    return Hyperplane_d(t_iter->template get<0>(),proj_vec);//Point+normal


  }

};



template <class PointcloudSlice>
boost::variate_generator<typename T_RPMAX_splitter_functor<PointcloudSlice>::RNGType &,boost::uniform_real<typename T_RPMAX_splitter_functor<PointcloudSlice>::FT> >* T_RPMAX_splitter_functor<PointcloudSlice>::bound_unif=NULL; 

template <class PointcloudSlice>
boost::variate_generator<typename T_RPMAX_splitter_functor<PointcloudSlice>::RNGType &,boost::uniform_real<typename T_RPMAX_splitter_functor<PointcloudSlice>::FT> >* T_RPMAX_splitter_functor<PointcloudSlice>::bound_unif01=NULL; 

template <class PointcloudSlice>
boost::variate_generator<typename T_RPMAX_splitter_functor<PointcloudSlice>::RNGType &,boost::normal_distribution<typename T_RPMAX_splitter_functor<PointcloudSlice>::FT> >* T_RPMAX_splitter_functor<PointcloudSlice>::bound_normal=NULL; 

template <class PointcloudSlice>
typename T_RPMAX_splitter_functor<PointcloudSlice>::RNGType T_RPMAX_splitter_functor<PointcloudSlice>::rng;

template <class PointcloudSlice>
unsigned int T_RPMAX_splitter_functor<PointcloudSlice>::dim;













///This functor performs the standard split rule described in Dasgupta-Freund 2009
///It uses the standard nth_element function to reorder the given slices
///It returns in byref parameters the two generated slices 
///Before being used it is necessary to set the constant_c and to initialize
///the random unit vector generator.
///It uses Malandain-Boissonat's algorithm for diameter calculation
///It returns a Cut_geometry object describing the geometry of the split performed (hyperplane or hypersphere)
template <class PointcloudSlice>
class T_RP_splitter_functor{

  
public:
  typedef typename PointcloudSlice::K		Kernel;
  typedef typename PointcloudSlice::iterator	iterator;
  typedef typename PointcloudSlice::point_d_iterator	point_d_iterator;
  typedef typename PointcloudSlice::tuple	tuple;
  typedef typename PointcloudSlice::size_type index_type;

  typedef typename Kernel::FT			FT;
  typedef typename Kernel::Point_d		Point_d;

  typedef My_Sphere_d<Kernel>			Sphere_d;
  typedef typename Kernel::Hyperplane_d		Hyperplane_d;
  typedef Cut_geometry<Kernel>	Cut_geom;

protected:  
  static FT *constant_c;
  static CGAL::Random_points_on_sphere_d<Point_d>* random_unit_vec_gen; 
  static char* proj_dir;
  
  ///JITTER
  //static boost::variate_generator<boost::rand48&,boost::uniform_real<FT> >* bound_unif;
  ///END JITTER


//  static boost::normal_distribution<FT>* norm_dist; 
//  static boost::variate_generator<boost::rand48&,boost::normal_distribution<FT> > * bound_normal;


  typename PointcloudSlice::K::Vector_d prin_comp_exact(typename PointcloudSlice::point_d_iterator c_beg, typename PointcloudSlice::point_d_iterator c_end){
    CGAL_precondition(c_beg != c_end);
    typedef typename PointcloudSlice::size_type size_type;

    RInside & R=RInside::instance();          // get the R instance 
    size_type nrows=c_end-c_beg;
    size_type ncols=c_beg->dimension();
    Rcpp::NumericMatrix slice(nrows,ncols);


    for(size_type i=0;i<nrows;i++){
      for(size_type j=0;j<ncols;j++)
	slice(i,j)=(*c_beg)[j];
      c_beg++;
    }
    R["slice"]=slice;

    std::string str0= "as.vector(prcomp(slice, scale = TRUE)[2]$rotation[,1])";

    SEXP ans = R.parseEval(str0);

    Rcpp::NumericVector Rv(ans);

    typename PointcloudSlice::K::Vector_d v(ncols,Rv.begin(),Rv.end());    

    //std::cout<<"principal component estimation: "<<v<<endl;
    
    return v;
  }

  ///principal component of variance, using iterative estimation suggested in the paper "RPtree for vector quantization" 
  typename PointcloudSlice::K::Vector_d prin_comp_approx(typename PointcloudSlice::point_d_iterator c_beg, typename PointcloudSlice::point_d_iterator c_end){
    CGAL_precondition(c_beg != c_end);

    typename PointcloudSlice::K::Vector_d v= (*c_beg) - CGAL::ORIGIN;
    //std::cerr<<"initial vec is "<<v<<endl;
    FT t=0;

    while (c_beg != c_end) {
      t+=1.0;
      FT gamma_t=1/t;
      //std::cerr<<"point is "<<*c_beg<<endl;
      typename PointcloudSlice::K::Vector_d x = (*c_beg) - CGAL::ORIGIN;
      v = (1-gamma_t)*v +   (gamma_t*(x*x)*v)/(CGAL::sqrt(v.squared_length()));
      //std::cerr<<"estimated vec is "<<v<<endl;
      c_beg++;
    }
    //std::cerr<<"principal component estimation: "<<v<<endl;
    
    return v;
  }

  
public:  
 
  static void set_constant_c(FT c){
    //check if it's already initialized
    CGAL_precondition(constant_c == NULL);
    constant_c=new FT(c);
  }

  static void init_random_vec_gen(unsigned int dim, CGAL::Random & r){
    //check if it's already initialized
    CGAL_precondition(random_unit_vec_gen == NULL);
    //CGAL_precondition(norm_dist == NULL);
    //CGAL_precondition(bound_normal == NULL);
    
    random_unit_vec_gen=new CGAL::Random_points_on_sphere_d<Point_d>(dim,1,r); //dimension, unit sphere (radius=1), default random number generator
    //cout<<"Seed: "<<CGAL::default_random.get_seed()<<endl;
    
    
      //boost::rand48 r(std::time(0));
    //norm_dist=new boost::normal_distribution<FT>(0,1);
    //bound_normal=new boost::variate_generator<boost::rand48&,boost::normal_distribution<FT> >(r,norm_dist);

    
    ///JITTER
    //boost::rand48 r2(r.get_seed()+1);
    //boost::uniform_real<FT> ureal(-1, 1);
    //bound_unif=new boost::variate_generator<boost::rand48&,boost::uniform_real<FT> > (r2,ureal);
    ///END JITTER

    
  }

  static void set_proj_dir(char pd){
    //check if it's already initialized
    CGAL_precondition(proj_dir == NULL);
    CGAL_precondition((pd == 'r')||(pd == 'a')||(pd == 'e'));
    proj_dir=new char(pd);
  }

  
  ///REMARK: points p going to the left must yield Cut_geom.oriented_side(p) in {-1,0}
  ///REMARK: points p going to the right must yield Cut_geom.oriented_side(p)=1
  //  Cut_geom operator()(PointcloudSlice& all, PointcloudSlice& left, PointcloudSlice& right, bool forceDistanceSplit=false, bool forceProjectionSplit=false)
  Cut_geom operator()(PointcloudSlice& all, PointcloudSlice& left, PointcloudSlice& right,
    int level)
  {
    CGAL_precondition(all.size() > 1);//otherwise nothing to split
    CGAL_precondition(random_unit_vec_gen != NULL);
    CGAL_precondition(constant_c != NULL);
    CGAL_precondition(proj_dir != NULL);
   // CGAL_precondition(norm_dist != NULL);
  //  CGAL_precondition(bound_normal != NULL);
  //  CGAL_precondition(!(forceDistanceSplit&&forceProjectionSplit));
    

//    T_sq_diameter_d<Kernel, point_d_iterator> sq_diam_f;
//    FT sq_diam=sq_diam_f(all.get_begin_point_d(),all.get_end_point_d());
    
    //T_sq_diameter_d_Har_Peled<Kernel, point_d_iterator> sq_diam_f_peled;
    //FT sq_diam=sq_diam_f_peled(all.get_begin_point_d(),all.get_end_point_d());

    T_sq_diameter_d_JDB_GM<Kernel, point_d_iterator> sq_diam_f_JDB_GM;
    FT sq_diam=0.0;
    if(*constant_c>0.0)//avoid this calculation when c==0
      sq_diam=/*_JDB_GM*/sq_diam_f_JDB_GM(all.get_begin_point_d(),all.get_end_point_d(),true); //false= approximate algorithm, true=exact
    
//    T_sq_diameter_d_Peled<Kernel, point_d_iterator> sq_diam_f_peled;
//    FT sq_diam_peled=sq_diam_f_peled(all.get_begin_point_d(),all.get_end_point_d());
    
//    cout<<"DIAMETER REL DIFF vs BRUTE "<<" JDB_GM "<<100*abs(sq_diam_JDB_GM-sq_diam)/sq_diam<<"% PELED "<<100*abs(sq_diam_peled-sq_diam)/sq_diam<<"%"<<endl;
    

    FT avg_sq_diam=0.0;
    Point_d mean;//
    if(*constant_c>0.0){//avoid this calculation when c==0
      T_barycenter_d<Kernel, point_d_iterator> barycentr;
      mean=barycentr(all.get_begin_point_d(),all.get_end_point_d());
      T_avg_sqdist_to_point_d<Kernel, point_d_iterator> avg_sqdist;
      //see RPTree paper (Trans. Info. Theory) Corollary 6
      avg_sq_diam=2 * avg_sqdist(mean,all.get_begin_point_d(),all.get_end_point_d());
    }

    /* if(forceDistanceSplit){ */
    /*   T_barycenter_d<Kernel, point_d_iterator> barycentr; */
    /*   mean=barycentr(all.get_begin_point_d(),all.get_end_point_d()); */
    /* } */

    bool hyperpl;
    typename PointcloudSlice::K::Vector_d proj_vec;
    if(sq_diam <= *constant_c * avg_sq_diam ){
      //if((!forceDistanceSplit && (sq_diam <= *constant_c * avg_sq_diam))|| forceProjectionSplit ){
      //random projection split
      //cerr<<".";
      hyperpl=true;
      
      if(*proj_dir=='e')
	proj_vec=prin_comp_exact(all.get_begin_point_d(),all.get_end_point_d());
      else if(*proj_dir=='a')
	proj_vec=prin_comp_approx(all.get_begin_point_d(),all.get_end_point_d());
      else{
	typename PointcloudSlice::K::Point_d rand_point = *(*random_unit_vec_gen);
	//cout<<rand_point<<endl;
	(*random_unit_vec_gen)++;//for next time
	proj_vec=rand_point - CGAL::ORIGIN;
      }


      //cout<<"proj_vec: "<<proj_vec<<endl;
      
      //RANDOM vector X has a spherical normal distribution if and only if its entries are independent normal variables with common variance
//       vector<FT> n;
//       int dim=all.get_dim();
//       n.resize(dim);
//       for(int k=0;k<dim;k++)
// 	n[k]=bound_normal();
// 
//       typename PointcloudSlice::K::Vector_d random_vec(dim,n.begin(),n.end());

      
      // cerr<<"random unit vector is "<< random_unit_vec <<endl;

      
      for(typename PointcloudSlice::iterator i=all.begin();i!=all.end();i++)
	(*i).template get<1>() = ((*i).template get<0>() - CGAL::ORIGIN)*proj_vec;
    
    }
    else{
      //distance split 
      //cerr<<"x";
      //cerr<<"mean is "<<mean<<endl;
      hyperpl=false;
      for(typename PointcloudSlice::iterator i=all.begin();i!=all.end();i++)
	(*i).template get<1>() = CGAL::squared_distance( (*i).template get<0>() , mean); // no need to take square root
      
       
    }
   
    //perform the quicksort-like step
    //relative position of the pivot for median split
    //when the number of elements is even, we can just take as pivot the element located at n/2=floor((n+1)/2)
    //when the number of elements is odd, we can just take as pivot the element located at (n+1)/2=floor((n+1)/2)
    //typename PointcloudSlice::index_type pivot_rel_pos=(all.size()+1)/2-1;
    //std::nth_element<iterator>(all.begin(), all.begin()+pivot_rel_pos, all.end(), lessTuple<tuple,1> );
    
    //projection value and weight are in positions 1,4 respectively, position 5 is for calculations
    

    #ifndef NDEBUG 
    //cout<<"BEFOR WM"<<endl;
    #endif

    iterator pivot_pos= weighted_median<iterator,1,4,5>(all.begin(),all.end());
    
    ///JITTER EXPERIMENT
    ///between -MAX% +MAX% 
    //FT max_jitter=0.1;
    //FT jitter=(((FT)all.size())/2.0)*(*bound_unif)() *max_jitter;
    //cerr<<"==========================================="<<endl;
    //cerr<<"pivot before jitter:"<<pivot_pos-all.begin()<<endl;
    //cerr<<"jitter:"<<jitter<<endl;
    //pivot_pos+=jitter;
    //cerr<<"pivot after jitter:"<<pivot_pos-all.begin()<<endl;
    //cerr<<"total number:"<<all.size()<<endl;
    //cerr<<"==========================================="<<endl;
    ///END JITTER

    //A bad split occurs if pivot_pos==end-1: left_slice=parent slice => infinite recursion
    //we need to mOve it to the previous one (it must exist since we verify that number of elements>1
    if(pivot_pos+1==all.end())
      pivot_pos--;


    #ifndef NDEBUG 
    //cout<<"WM is: ("<<pivot_pos->template get<1>()<<","<<pivot_pos->template get<4>()<<","<<pivot_pos->template get<5>()<<")"<<endl;
    #endif

    
    //left.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()+pivot_rel_pos);
    //right.set_bounds_of_slice(all.get_bound_beg()+pivot_rel_pos+1,all.get_bound_end());
    index_type rel_pos=pivot_pos-all.begin();
    left.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()+rel_pos);
    right.set_bounds_of_slice(all.get_bound_beg()+rel_pos+1,all.get_bound_end());

    
    if(hyperpl){
      //return Hyperplane_d((all.begin()+pivot_rel_pos)->template get<0>(),proj_vec);//Point+normal
      return Hyperplane_d(pivot_pos->template get<0>(),proj_vec);//Point+normal
    }else
      //return Sphere_d(mean,(all.begin()+pivot_rel_pos)->template get<1>());
      return Sphere_d(mean,pivot_pos->template get<1>());
    
  }

};


template <class PointcloudSlice>
typename T_RP_splitter_functor<PointcloudSlice>::FT* T_RP_splitter_functor<PointcloudSlice>::constant_c=NULL;

template <class PointcloudSlice>
CGAL::Random_points_on_sphere_d<typename PointcloudSlice::K::Point_d >* T_RP_splitter_functor<PointcloudSlice>::random_unit_vec_gen=NULL; 

///JITTER
//template <class PointcloudSlice>
//boost::variate_generator<boost::rand48&,boost::uniform_real<typename T_RP_splitter_functor<PointcloudSlice>::FT> >* T_RP_splitter_functor<PointcloudSlice>::bound_unif=NULL; 
///END JITTER

template <class PointcloudSlice>
char* T_RP_splitter_functor<PointcloudSlice>::proj_dir=NULL;


//template <class PointcloudSlice>
//boost::normal_distribution<typename PointcloudSlice::K::FT>* T_RP_splitter_functor<PointcloudSlice>::norm_dist=NULL;

//template <class PointcloudSlice>
//boost::variate_generator<boost::rand48&,boost::normal_distribution<typename PointcloudSlice::K::FT> > * T_RP_splitter_functor<PointcloudSlice>::bound_normal=NULL;


template <class PointcloudSlice>
class T_KD_splitter_functor{

  
public:
  typedef typename PointcloudSlice::K		Kernel;
  typedef typename PointcloudSlice::iterator	iterator;
  typedef typename PointcloudSlice::point_d_iterator	point_d_iterator;
  typedef typename PointcloudSlice::tuple	tuple;

  typedef typename Kernel::FT			FT;
  typedef typename Kernel::Point_d		Point_d;
  typedef typename Kernel::Vector_d		Vector_d;

  typedef typename Kernel::Hyperplane_d		Hyperplane_d;
  typedef Hyperplane_d	Cut_geom;
  
  Cut_geom operator()(PointcloudSlice& all, PointcloudSlice& left, PointcloudSlice& right){
    CGAL_precondition(all.size() > 1);//otherwise nothing to split


    int dim=all.get_dim();
    
    std::vector<FT> proj;
    proj.reserve(all.size());    
    
    //choose direction with max variance
    //Vector_d max_var_vec;
    FT max_var=-1;
    int max_axis=-1;
    for(int i=0;i<dim;i++){
      //Vector_d unit_vec(dim,typename Vector_d::Base_vector(),i);
      
      proj.clear();//doesn't affect capacity
      for(point_d_iterator it=all.get_begin_point_d(); it!=all.get_end_point_d();it++)
	//proj.push_back( ((*it)- CGAL::ORIGIN)*unit_vec);
	proj.push_back( (*it)[i] );
      
      T_variance_estimator< Kernel,typename std::vector<FT>::iterator > var_est;
      FT var=var_est(proj.begin(),proj.end());

#ifdef DEBUG      
      std::cerr<<"variance axis "<<i<<" : "<<var<<std::endl;
#endif      
      
      if(max_var<var){
	max_var=var;
	//max_var_vec=unit_vec;
	max_axis=i;
      }
	
    }
  
#ifdef DEBUG
    cerr<<"Performing projection split on axis ...";
    cerr<< max_axis ;//<<endl;
    cerr<<"-";
#endif
    
    for(typename PointcloudSlice::iterator i=all.begin();i!=all.end();i++){
      //(*i).template get<1>() = ((*i).template get<0>() - CGAL::ORIGIN)*max_var_vec;
      (*i).template get<1>() = (*i).template get<0>()[max_axis];
      //cerr<<(*i).template get<1>()<<" ";
    }
    //cerr<<endl;

    //perform the quicksort-like step
    typename PointcloudSlice::index_type pivot_rel_pos=(all.size()+1)/2-1;
    std::nth_element<iterator>(all.begin(), all.begin()+pivot_rel_pos, all.end(), lessTuple<tuple,1> );
    
    left.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()+pivot_rel_pos);
    right.set_bounds_of_slice(all.get_bound_beg()+pivot_rel_pos+1,all.get_bound_end());
    
    /////DEBUG
#ifdef DEBUG
    cerr<<"LEFT:";
    for(typename PointcloudSlice::iterator i=left.begin();i!=left.end();i++)
      cerr<<(*i).template get<1>()<<" ";
    cerr<<endl;
    cerr<<"RIGHT:";
    for(typename PointcloudSlice::iterator i=right.begin();i!=right.end();i++)
      cerr<<(*i).template get<1>()<<" ";
    cerr<<endl;
#endif
    /////END DEBUG

      
    return Hyperplane_d((all.begin()+pivot_rel_pos)->template get<0>(),Vector_d(dim,typename Vector_d::Base_vector(),max_axis));//Point+normal
     
  }
  
};





template <class PointcloudSlice>
class T_color_opt_splitter_functor{
  
public:
  typedef typename PointcloudSlice::K		Kernel;
  typedef typename PointcloudSlice::iterator	iterator;
  typedef typename PointcloudSlice::point_d_iterator	point_d_iterator;
  typedef typename PointcloudSlice::tuple	tuple;

  typedef typename Kernel::FT			FT;
  typedef typename Kernel::Point_d		Point_d;
  typedef typename Kernel::Vector_d		Vector_d;

  typedef typename Kernel::Hyperplane_d		Hyperplane_d;
  typedef My_Sphere_d<Kernel>			Sphere_d;
  typedef Cut_geometry<Kernel>	Cut_geom;//here we allow planes and spheres


 protected:
  static char* proj_dir;
  static CGAL::Random_points_on_sphere_d<Point_d>* random_unit_vec_gen; 

 public:
  
  static void init_random_vec_gen(unsigned int dim, CGAL::Random &  r){
    CGAL_precondition(random_unit_vec_gen == NULL);
    random_unit_vec_gen=new CGAL::Random_points_on_sphere_d<Point_d>(dim,1,r); //dimension, unit sphe
  }

  
  static void set_proj_dir(char pd){
    //check if it's already initialized
    CGAL_precondition(proj_dir == NULL);
    //CGAL_precondition((pd == 'r')||(pd == 'a')||(pd == 'e'));
    CGAL_precondition((pd == 'x')||(pd == 'e')||(pd == 'r'));
    proj_dir=new char(pd);
  }

  
  std::vector<Vector_d> prin_comp_exact(typename PointcloudSlice::point_d_iterator c_beg, typename PointcloudSlice::point_d_iterator c_end){
    CGAL_precondition(c_beg != c_end);
    typedef typename PointcloudSlice::size_type size_type;

    RInside & R=RInside::instance();          // get the R instance 
    size_type nrows=c_end-c_beg;
    size_type ncols=c_beg->dimension();
    Rcpp::NumericMatrix slice(nrows,ncols);


    for(size_type i=0;i<nrows;i++){
      for(size_type j=0;j<ncols;j++)
	slice(i,j)=(*c_beg)[j];
      c_beg++;
    }
    R["slice"]=slice;

    

    std::string str0= "resPCA=prcomp(slice, scale = TRUE)[2]$rotation; ncol(resPCA)";
    
    //it is possible that the number of eigenvectors < ncols
    int neigenvectors = Rcpp::as< int >(R.parseEval(str0));

    //cout<<"neigenvectors: "<<neigenvectors<<endl;

    vector<Vector_d> ret;
    for(int d=1;d<=neigenvectors;d++){

      stringstream oss;
      oss<<"as.vector(resPCA[,"<<d<<"])";
      //cout<<oss.str()<<endl;

      SEXP ans = R.parseEval(oss.str());

      Rcpp::NumericVector Rv(ans);
      Vector_d v(ncols,Rv.begin(),Rv.end());    
      ret.push_back(v);
      //cout<<v<<endl;
    }


    //std::cout<<"principal component estimation: "<<v<<endl;
    
    return ret;
  }



  //this version only does hyperplane cuts at the median
  //it optimizes the cutting direction accordingly to kt codelenght (it sees the colors)
  Cut_geom just_axis_operator_parenthesis(PointcloudSlice& all, PointcloudSlice& left, PointcloudSlice& right){
    CGAL_precondition(all.size() > 1);//otherwise nothing to split
    CGAL_precondition(proj_dir!=NULL);    
    CGAL_precondition(random_unit_vec_gen != NULL);
  
    typedef typename PointcloudSlice::size_type size_type;
    
    int dim=all.get_dim();
    int pops=all.get_number_of_pops();
    size_type size=all.size();

    if(all.is_monocolor()){//don't split anything
      //make empty slices
      left.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()-1);
      right.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()-1);
      //just return an empty sphere
      return Sphere_d(Point_d(dim, CGAL::ORIGIN),0.0);
    }


    //HYPERPLANE CUT
    //choose direction giving minimum codelength slices
    
    std::vector<Vector_d> basis;
    if(*proj_dir=='e') //pca basis
      basis=prin_comp_exact(all.get_begin_point_d(),all.get_end_point_d());
    else if(*proj_dir=='x') // standard euclidean basis
      for(int d=0;d<dim;d++)
	basis.push_back(Vector_d(dim,typename Vector_d::Base_vector(),d));
    else //proj_dir==r random
      for(int d=0;d<dim;d++)
	basis.push_back(*((*random_unit_vec_gen)++)-CGAL::ORIGIN);
      

    FT min_hyperplane_codelength=-1;
    int best_axis;

    //always split at the median
    typename PointcloudSlice::index_type pivot_rel_pos=(all.size()+1)/2-1;

    int dim_basis=basis.size();
    for(int i=0;i<dim_basis;i++){
      //cout<<"projection on "<<basis[i]<<endl;
      //cerr<<"axis: "<<i<<endl;

      //first, project it
      for( size_type j=0;j<size;j++) 
	//all.at_sortCrit(j)=all.at_point_d(j)[i];
	all.at_sortCrit(j)= (all.at_point_d(j) - CGAL::ORIGIN)*basis[i];

      //relative position of the pivot for median split
      //when the number of elements is even, we can just take as pivot the element located at n/2=floor((n+1)/2)
      //when the number of elements is odd, we can just take as pivot the element located at (n+1)/2=floor((n+1)/2)

      std::nth_element<iterator>(all.begin(), all.begin()+pivot_rel_pos, all.end(), lessTuple<tuple,1> );

      typedef vector<size_type> CountVec; 
      CountVec cellCounts_left;
      CountVec cellCounts_right;

      PointcloudSlice l(all.get_whole_pc()),r(all.get_whole_pc());
      l.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()+pivot_rel_pos);
      r.set_bounds_of_slice(all.get_bound_beg()+pivot_rel_pos+1,all.get_bound_end());

      l.getPopIdCounts(cellCounts_left);
      r.getPopIdCounts(cellCounts_right);
      
      FT min_codelength_on_axis=KTEstimator<CountVec,FT>(cellCounts_left, cellCounts_left.size())
	  + KTEstimator<CountVec,FT>(cellCounts_right, cellCounts_right.size());

      if((min_hyperplane_codelength==-1)||(min_codelength_on_axis<min_hyperplane_codelength)){
	min_hyperplane_codelength=min_codelength_on_axis;
	best_axis=i;
      }

    }
    
    for( size_type j=0;j<size;j++) 
      all.at_sortCrit(j)= (all.at_point_d(j) - CGAL::ORIGIN)*basis[best_axis];


    std::nth_element<iterator>(all.begin(), all.begin()+pivot_rel_pos, all.end(), lessTuple<tuple,1> );

    
    left.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()+pivot_rel_pos);
    right.set_bounds_of_slice(all.get_bound_beg()+pivot_rel_pos+1,all.get_bound_end());
      
    return Hyperplane_d(all.at_point_d(pivot_rel_pos),
			  basis[best_axis]);//Point+normal


  }


  //here we optimize axis and spltting point
  //there is also the possibility to use spheres, why not
  Cut_geom operator()(PointcloudSlice& all, PointcloudSlice& left, PointcloudSlice& right){
    CGAL_precondition(all.size() > 1);//otherwise nothing to split
    CGAL_precondition(proj_dir!=NULL);    
    CGAL_precondition(random_unit_vec_gen != NULL);
  
    typedef typename PointcloudSlice::size_type size_type;
    
    int dim=all.get_dim();
    int pops=all.get_number_of_pops();
    size_type size=all.size();

    if(all.is_monocolor()){//don't split anything
      //make empty slices
      left.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()-1);
      right.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()-1);
      //just return an empty sphere
      return Sphere_d(Point_d(dim, CGAL::ORIGIN),0.0);
    }

    /* if(all.is_monocolor()){//we need to split anyway. we can't stop the recursion from here */
   
    /*   std::vector<FT> proj; */
    /*   proj.reserve(all.size());     */
    
    /*   //first axis will do the job */
    /*   int max_axis=0; */

    /*   cerr<<"-"; */
      
    /*   for(typename PointcloudSlice::iterator i=all.begin();i!=all.end();i++) */
    /* 	//(*i).template get<1>() = ((*i).template get<0>() - CGAL::ORIGIN)*max_var_vec; */
    /* 	(*i).template get<1>() = (*i).template get<0>()[max_axis]; */

    /*   //perform the quicksort-like step */
    /*   typename PointcloudSlice::index_type pivot_rel_pos=(all.size()+1)/2-1; */
    /*   std::nth_element<iterator>(all.begin(), all.begin()+pivot_rel_pos, all.end(), lessTuple<tuple,1> ); */
    
    /*   left.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()+pivot_rel_pos); */
    /*   right.set_bounds_of_slice(all.get_bound_beg()+pivot_rel_pos+1,all.get_bound_end()); */
      
    /*   return Hyperplane_d((all.begin()+pivot_rel_pos)->template get<0>(),Vector_d(dim,typename Vector_d::Base_vector(),max_axis));//Point+normal */

      
    /* } */


   
    //HYPERPLANE CUT
    //choose direction giving minimum codelength slices
    
    std::vector<Vector_d> basis;
    if(*proj_dir=='e') //pca basis
      basis=prin_comp_exact(all.get_begin_point_d(),all.get_end_point_d());
    else if(*proj_dir=='x') // standard euclidean basis
      for(int d=0;d<dim;d++)
	basis.push_back(Vector_d(dim,typename Vector_d::Base_vector(),d));
    else //proj_dir==r random
      for(int d=0;d<dim;d++)
	basis.push_back(*((*random_unit_vec_gen)++)-CGAL::ORIGIN);
      

    FT min_hyperplane_codelength=-1;
    int best_axis;
    size_type best_hyperplane_splitting_index;
    int dim_basis=basis.size();
    for(int i=0;i<dim_basis;i++){
      //cout<<"projection on "<<basis[i]<<endl;
      
      
      //cerr<<"axis: "<<i<<endl;

      //here we need a complete sort (nth_element is not possible since we don't know the pivot
      //first, project it
      for( size_type j=0;j<size;j++) 
	//all.at_sortCrit(j)=all.at_point_d(j)[i];
	all.at_sortCrit(j)= (all.at_point_d(j) - CGAL::ORIGIN)*basis[i];
      std::sort(all.begin(),all.end(),lessTuple<tuple,1>);


      FT min_codelength_on_axis=-1;
      size_type best_splitting_index_on_axis;
      //compute best splitting point for this direction
      //each subcell must contain at least one point
      //pivot is included in left cell

      typedef vector<size_type> CountVec; 
      CountVec cellCounts_left(pops,0);
      CountVec cellCounts_right;
      all.getPopIdCounts(cellCounts_right);//put all counts in the right slice
      
      //now, let's iterate over labels, following axis order
      for( size_type j=0;j<size-1;j++){ //-1 to avoid empty right slice
	//immediately add point to left slice
	cellCounts_left[all.at_pop(j)]++;
	//and remove it from right slice
	cellCounts_right[all.at_pop(j)]--;
	
	FT ktLength=KTEstimator<CountVec,FT>(cellCounts_left, cellCounts_left.size())
	  + KTEstimator<CountVec,FT>(cellCounts_right, cellCounts_right.size());
	
	if((min_codelength_on_axis==-1)||(ktLength<min_codelength_on_axis)){
	  //cerr<<"better ktLength: "<<ktLength<<endl;
	  min_codelength_on_axis=ktLength;
	  best_splitting_index_on_axis=j;
	}
      }
    
      
      if((min_hyperplane_codelength==-1)||(min_codelength_on_axis<min_hyperplane_codelength)){
	min_hyperplane_codelength=min_codelength_on_axis;
	best_axis=i;
	best_hyperplane_splitting_index=best_splitting_index_on_axis;
      }
      
    }
    //cerr<<"Performing projection split on axis ..."<< best_axis <<endl;
    //cerr<<"Performing projection split on index ..."<< best_splitting_index <<endl;
    //cerr<<"codelength obtained ..."<< min_codelength <<endl;



    //HYPERSPHERE CUT
    //choose direction giving minimum codelength slices

    FT min_hypersphere_codelength=-1;
    size_type best_hypersphere_splitting_index;


    //here we need a complete sort (nth_element is not possible since we don't know the pivot
    //first, compute distance to mean
    Point_d mean;
    T_barycenter_d<Kernel, point_d_iterator> barycentr;
    mean=barycentr(all.get_begin_point_d(),all.get_end_point_d());
    for( size_type j=0;j<size;j++) 
      all.at_sortCrit(j) = CGAL::squared_distance(all.at_point_d(j)  , mean); // no need to take square root

    std::sort(all.begin(),all.end(),lessTuple<tuple,1>);


    typedef vector<size_type> CountVec; 
    CountVec cellCounts_left(pops,0);
    CountVec cellCounts_right;
    all.getPopIdCounts(cellCounts_right);//put all counts in the right slice

    //now, let's iterate over labels, following distance to mean order
    for( size_type j=0;j<size-1;j++){ //-1 to avoid empty right slice
      //immediately add point to left slice
      cellCounts_left[all.at_pop(j)]++;
      //and remove it from right slice
      cellCounts_right[all.at_pop(j)]--;
	
      FT ktLength=KTEstimator<CountVec,FT>(cellCounts_left, cellCounts_left.size())
	+ KTEstimator<CountVec,FT>(cellCounts_right, cellCounts_right.size());
	
      if((min_hypersphere_codelength==-1)||(ktLength<min_hypersphere_codelength)){
	//cerr<<"better ktLength: "<<ktLength<<endl;
	min_hypersphere_codelength=ktLength;
	best_hypersphere_splitting_index=j;
      }
    }


    //perform the quicksort-like step// here we don't need complete sort, we know the pivot now
    //first check which is best
    size_type best_splitting_index;

    //when comparing codelengths we need to take into account that for hyperplanes, the chosen axis needs to be described
    bool plane=false;
    if(min_hyperplane_codelength + log2(dim)<=min_hypersphere_codelength)
        plane=true;
    
    //ONlY PLANE
    //plane=true;
    if(plane){
      //first, project it
      //cout<<"best aixs"<<best_axis<<" base vector "<<basis[best_axis]<<endl;
      for( size_type j=0;j<size;j++) 
	//	all.at_sortCrit(j)=all.at_point_d(j)[best_axis];
      	all.at_sortCrit(j)= (all.at_point_d(j) - CGAL::ORIGIN)*basis[best_axis];

      best_splitting_index=best_hyperplane_splitting_index;
      cout<<"p";
    }

    else{
      //first, assign distance wrt mean

      for( size_type j=0;j<size;j++) 
	all.at_sortCrit(j) = CGAL::squared_distance(all.at_point_d(j)  , mean); // no need to take square root

      best_splitting_index=best_hypersphere_splitting_index;
      cout<<"S";
    }

    std::nth_element<iterator>(all.begin(), all.begin()+best_splitting_index, all.end(), lessTuple<tuple,1> );
    
    left.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()+best_splitting_index);
    right.set_bounds_of_slice(all.get_bound_beg()+best_splitting_index+1,all.get_bound_end());
      
    if(plane)
      return Hyperplane_d(all.at_point_d(best_splitting_index),
			  //Vector_d(dim,typename Vector_d::Base_vector(),best_axis)
			  basis[best_axis]);//Point+normal

   else
      return Sphere_d(mean,all.at_sortCrit(best_splitting_index));

    
  }
  

};


template <class PointcloudSlice>
char* T_color_opt_splitter_functor<PointcloudSlice>::proj_dir=NULL;

template <class PointcloudSlice>
CGAL::Random_points_on_sphere_d<typename PointcloudSlice::K::Point_d >* T_color_opt_splitter_functor<PointcloudSlice>::random_unit_vec_gen=NULL; 


template <class PointcloudSlice>
class T_color_opt_pi_KD_splitter_functor{
  
public:
  typedef typename PointcloudSlice::K		Kernel;
  typedef typename PointcloudSlice::iterator	iterator;
  typedef typename PointcloudSlice::point_d_iterator	point_d_iterator;
  typedef typename PointcloudSlice::tuple	tuple;

  typedef typename Kernel::FT			FT;
  typedef typename Kernel::Point_d		Point_d;
  typedef typename Kernel::Vector_d		Vector_d;

  typedef typename Kernel::Hyperplane_d		Hyperplane_d;
  typedef My_Sphere_d<Kernel>			Sphere_d;
  typedef Cut_geometry<Kernel>	Cut_geom;//here we allow planes and spheres
  
  typedef typename PointcloudSlice::size_type size_type;
  typedef vector<size_type> CountVec; 
 

  double compute_min_ratio(CountVec & left, CountVec & right){
    size_type min_left=*std::min_element(left.begin(),left.end());
    size_type min_right=*std::min_element(right.begin(),right.end());
    size_type max_left=*std::max_element(left.begin(),left.end());
    size_type max_right=*std::max_element(right.begin(),right.end());

    if((min_left==0)&&(min_right==0))
      return DBL_MAX;
    
    else if(min_left==0)
      return ((double)max_right)/((double)min_right);

    else if(min_right==0)
      return ((double)max_left)/((double)min_left);

    else
      return min(((double)max_right)/((double)min_right),((double)max_left)/((double)min_left));

  }

  Cut_geom operator()(PointcloudSlice& all, PointcloudSlice& left, PointcloudSlice& right){
    CGAL_precondition(all.size() > 1);//otherwise nothing to split
    
   
    int dim=all.get_dim();
    int pops=all.get_number_of_pops();
    size_type size=all.size();

    if(all.is_monocolor()){//don't split anything
      //make empty slices
      left.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()-1);
      right.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()-1);
      //just return an empty sphere
      return Sphere_d(Point_d(dim, CGAL::ORIGIN),0.0);
    }

   
    //HYPERPLANE CUT
    //choose direction giving minimum codelength slices

    FT max_min_hyperplane=-1;
    int best_axis;
    size_type best_hyperplane_splitting_index;
    for(int i=0;i<dim;i++){
      
      //cerr<<"axis: "<<i<<endl;

      //here we need a complete sort (nth_element is not possible since we don't know the pivot
      //first, project it
      for( size_type j=0;j<size;j++) 
	all.at_sortCrit(j)=all.at_point_d(j)[i];
      std::sort(all.begin(),all.end(),lessTuple<tuple,1>);


      FT max_min_on_axis=-1;
      size_type best_splitting_index_on_axis;
      //compute best splitting point for this direction
      //each subcell must contain at least one point
      //pivot is included in left cell

      CountVec cellCounts_left(pops,0);
      CountVec cellCounts_right;
      all.getPopIdCounts(cellCounts_right);//put all counts in the right slice
      
      //now, let's iterate over labels, following axis order
      for( size_type j=0;j<size-1;j++){ //-1 to avoid empty right slice
	//immediately add point to left slice
	cellCounts_left[all.at_pop(j)]++;
	//and remove it from right slice
	cellCounts_right[all.at_pop(j)]--;
	
	FT min_axis_index=compute_min_ratio(cellCounts_left,cellCounts_right);
	
	if((max_min_on_axis==-1)||(min_axis_index>max_min_on_axis)){
	  //cout<<"better index min_ratio: "<<min_axis_index<<" index:"<<j<<endl;
	  max_min_on_axis=min_axis_index;
	  best_splitting_index_on_axis=j;
	}
      }
    
      
      if((max_min_hyperplane==-1)||(max_min_on_axis>max_min_hyperplane)){
	//cout<<"better axis min ratio ..."<< max_min_on_axis<<" axis: "<<i  <<endl;
	max_min_hyperplane=max_min_on_axis;
	best_axis=i;
	best_hyperplane_splitting_index=best_splitting_index_on_axis;
      }
      
    }
    //cerr<<"Performing projection split on axis ..."<< best_axis <<endl;
    //cerr<<"Performing projection split on index ..."<< best_splitting_index <<endl;



    //HYPERSPHERE CUT
    //choose direction giving minimum codelength slices

    FT max_min_hypersphere=-1;
    size_type best_hypersphere_splitting_index;


    //here we need a complete sort (nth_element is not possible since we don't know the pivot
    //first, compute distance to mean
    Point_d mean;
    T_barycenter_d<Kernel, point_d_iterator> barycentr;
    mean=barycentr(all.get_begin_point_d(),all.get_end_point_d());
    for( size_type j=0;j<size;j++) 
      all.at_sortCrit(j) = CGAL::squared_distance(all.at_point_d(j)  , mean); // no need to take square root

    std::sort(all.begin(),all.end(),lessTuple<tuple,1>);


    typedef vector<size_type> CountVec; 
    CountVec cellCounts_left(pops,0);
    CountVec cellCounts_right;
    all.getPopIdCounts(cellCounts_right);//put all counts in the right slice

    //now, let's iterate over labels, following distance to mean order
    for( size_type j=0;j<size-1;j++){ //-1 to avoid empty right slice
      //immediately add point to left slice
      cellCounts_left[all.at_pop(j)]++;
      //and remove it from right slice
      cellCounts_right[all.at_pop(j)]--;
	
      FT min_index=compute_min_ratio(cellCounts_left,cellCounts_right);


      if((max_min_hypersphere==-1)||(min_index>max_min_hypersphere)){
	//cout<<"better index min_ratio: "<<min_index<<endl;
	max_min_hypersphere=min_index;
	best_hypersphere_splitting_index=j;
      }
    }


    //cout<<"best_plane: "<< max_min_hyperplane <<endl;
    //cout<<"best_sphere: "<< max_min_hypersphere <<endl;

    //perform the quicksort-like step// here we don't need complete sort, we know the pivot now
    //first check which is best
    size_type best_splitting_index;

    //when comparing codelengths we need to take into account that for hyperplanes, the chosen axis needs to be described , but here i can't
    bool plane=false;
    if(max_min_hyperplane > max_min_hypersphere)
      plane=true;
    
    if(plane){
      //first, project it
      for( size_type j=0;j<size;j++) 
	all.at_sortCrit(j)=all.at_point_d(j)[best_axis];
      
      best_splitting_index=best_hyperplane_splitting_index;
      cout<<"p";
    }else{
      //first, assign distance wrt mean

      for( size_type j=0;j<size;j++) 
	all.at_sortCrit(j) = CGAL::squared_distance(all.at_point_d(j)  , mean); // no need to take square root

      best_splitting_index=best_hypersphere_splitting_index;
      cout<<"S";
    }

    std::nth_element<iterator>(all.begin(), all.begin()+best_splitting_index, all.end(), lessTuple<tuple,1> );
    
    left.set_bounds_of_slice(all.get_bound_beg(),all.get_bound_beg()+best_splitting_index);
    right.set_bounds_of_slice(all.get_bound_beg()+best_splitting_index+1,all.get_bound_end());
      
    if(plane)
      return Hyperplane_d(all.at_point_d(best_splitting_index),
			  Vector_d(dim,typename Vector_d::Base_vector(),
				   best_axis));//Point+normal
    else
      return Sphere_d(mean,all.at_sortCrit(best_splitting_index));

    
  }
  
};





//this functor calculates the relative position of the pivot for the median case
//when the number of elements is even, we can just take as pivot the element located at n/2=floor((n+1)/2)
//when the number of elements is odd, we can just take as pivot the element located at (n+1)/2=floor((n+1)/2)
// template <class PointcloudSlice>
// class T_Median_Pivot_functor{
// public:
//   typename PointcloudSlice::index_type operator()(PointcloudSlice& all){
//     return (all.size()+1)/2-1;
//   }
// };



//template <class PointcloudSlice>
//bool compareTuple(typename PointcloudSlice::tuple i,typename PointcloudSlice::tuple j){ return boost::get<1>(i) < boost::get<1>(j);} 



// template <class PointcloudSlice>
// class T_RPRule_Order_functor{
// public:
//   typedef typename PointcloudSlice::K		Kernel;
//   typedef typename PointcloudSlice::iterator	iterator;
//   typedef typename PointcloudSlice::point_d_iterator	point_d_iterator;
// 
//   typedef typename Kernel::FT			FT;
//   typedef typename Kernel::Point_d		Point_d;
// 
// protected:
//   static CGAL::Random_points_on_sphere_d<Point_d>* random_unit_vec_gen; 
//   static FT* constant_c;
// public:
//  
//    static void set_constant_c(FT c){
//      //check if it's already initialized
//      CGAL_precondition(constant_c == NULL);
//      constant_c=new FT(c);
//    }
// 
//   static void init_random_vec_gen(unsigned int dim){
//     //check if it's already initialized
//     CGAL_precondition(random_unit_vec_gen == NULL);
//     
//     random_unit_vec_gen=new CGAL::Random_points_on_sphere_d<Point_d>(dim,1); //dimension, unit sphere (radius=1), default random number generator
//   }
// 
//   void operator()(PointcloudSlice& all){
//     CGAL_precondition(random_unit_vec_gen != NULL);
//     CGAL_precondition(constant_c != NULL);
//     
//     T_sq_diameter_d<Kernel, point_d_iterator> sq_diam_f;
//     FT sq_diam=sq_diam_f(all.get_begin_point_d(),all.get_end_point_d());
//     
//     T_barycenter_d<Kernel, point_d_iterator> barycentr;
//     Point_d mean=barycentr(all.get_begin_point_d(),all.get_end_point_d());
// 
//     T_avg_sqdist_to_point_d<Kernel, point_d_iterator> avg_sqdist;
//     FT avg_sq_diam=2 * avg_sqdist(mean,all.get_begin_point_d(),all.get_end_point_d());
// 
//     if(sq_diam <= *constant_c * avg_sq_diam ){
//       //random projection split
//       cerr<<"Performing random projection split..."<<endl;
//       typename PointcloudSlice::K::Vector_d random_unit_vec(*((*random_unit_vec_gen)++)-CGAL::ORIGIN);
//       cerr<<"random unit vector is "<< random_unit_vec <<endl;
// 
//       
//       for(typename PointcloudSlice::iterator i=all.begin();i!=all.end();i++)
// 	(*i).template get<1>() = ((*i).template get<0>() - CGAL::ORIGIN)*random_unit_vec;
//     
//     }
//     else{
//       //distance split 
//       cerr<<"Performing distance split..."<<endl;
//       cerr<<"mean is "<<mean<<endl;
//       for(typename PointcloudSlice::iterator i=all.begin();i!=all.end();i++)
// 	(*i).template get<1>() = CGAL::squared_distance( (*i).template get<0>() , mean); // no need to take square root
//       
//        
//     }
//      
//     
//   }
// };

// template <class PointcloudSlice>
// CGAL::Random_points_on_sphere_d<typename PointcloudSlice::K::Point_d >* T_RPRule_Order_functor<PointcloudSlice>::random_unit_vec_gen=NULL; 
// 
// template <class PointcloudSlice>
// typename T_RPRule_Order_functor<PointcloudSlice>::FT * T_RPRule_Order_functor<PointcloudSlice>::constant_c=NULL; 


#endif
