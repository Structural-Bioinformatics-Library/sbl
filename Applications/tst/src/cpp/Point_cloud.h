#ifndef _POINT_CLOUD_H_
#define _POINT_CLOUD_H_

#include <iostream>
#include <fstream>

#include <boost/format.hpp>
#include <string.h>

#include <boost/tuple/tuple.hpp>
#include <boost/iterator/transform_iterator.hpp>
#include <boost/iterator/filter_iterator.hpp>

#include <boost/serialization/nvp.hpp>

#include <boost/random/mersenne_twister.hpp>
#include <boost/random/uniform_int_distribution.hpp>

#include <ctime>
#include <vector>


#include <RInside.h>                    // for the embedded R via RInside


template<typename Tuple, std::size_t N>
bool lessTuple(const Tuple& left, const Tuple& right){ return left.template get<N>() < right.template get<N>(); }


template<typename Tuple, std::size_t N>
  class T_lessTuple{

 public:
  bool operator()(const Tuple& left, const Tuple& right){ 
    return left.template get<N>() < right.template get<N>(); 
  }
};


template<typename Tuple, std::size_t N>
  class T_TupleAcc{

 public:
  typename boost::tuples::element<N, Tuple>::type operator()(const Tuple& t){ 
    return t.template get<N>() ; 
  }
};


/*****************************************************************************//**

A point cloud contains d-dimensional points. We shall organize it into a 
binary tree, typically a RPTree. In doing so, we recurvisely split the 
cloud into two sub-clouds. However, in building the tree, we do not explicitely
pass sub-clouds to the sub-trees: instead, we pass a range delimiting the sub-clouds
within the containers used to store the original point cloud.

For this to be possible, each partitionning step permutates the points
in the main container: this permutation is identical to that carried
out by quicksort to position the keys wrt the median.

This can be done by means of the standard function nth_element which is O(n) 
in average, there are other algorithms that are O(n) worst case,
see http://en.wikipedia.org/wiki/Selection_algorithm .

Each element in the collection is a tuple of a point_d and an FT number which is used
to define the order of the points. Additionally, other attributes can be contained in the 
tuples as the id of the RPTREE's leaf to which the point belongs, or a color (population id)
of the point.

**********************************************************************************/


#include "LogWeightProb.h"

//i===============================================================================
// point cloud
//i===============================================================================
template <class Kernel>
class T_point_cloud{

public:
  typedef Kernel 		      K;
  typedef typename K::FT         FT;
  typedef typename K::Point_d    Point_d;
  
  ///the FT number defines the order (example: the projection onto a line gives a scalar number which is used for sorting)
  ///the string is for identifying the leaf node to which the point belongs after sorting
  ///the unsigned int value gives the population id of the point
  ///the two double values are used to assign weights to points, for example, for weighted_median calculation. The first one is for assigning them once and the other is for calculations
  ///the vector<WP::FT_Type> is for the compression gain obtained for each point in each permutation
  /// or just the expected gain using a posterior dist (vector with just one element at index0)
  ///size_type( 7th element) : id of the point : for the graph persistence, each point corresponds to a node that must be identified
  ///8th element: conditional a posteriori prob of symbol 0 
  typedef std::size_t NodeIdType;
  typedef unsigned int Sym_Type;
  typedef  LogWeightProb<double> WP;   
  typedef boost::tuple<Point_d,FT,std::string, Sym_Type,double,double, std::vector<WP::FT_Type> , NodeIdType, WP::FT_Type > tuple;
  typedef std::vector<tuple> vect; 
  typedef typename vect::size_type        size_type;
 
  typedef std::vector<WP> P0Dist_T;
  
  typedef typename vect::iterator        iterator;
  typedef typename vect::const_iterator        const_iterator;

  typedef std::vector<size_type> 		CountVec;

  ///This struct is used with the boost::transform_iterator trick to see a collection of tuples containing Point_d and other stuff as a collection of just Point_d. 
  template <int element, class Type>
  struct TupleToithElement:
  public std::unary_function<Type, tuple const&>
  {
    Type operator()(tuple const& p) const
    {
      return p.template get<element>();
    }
  };

  template <int element, class Type>
  struct NonConstTupleToithElement:
  public std::unary_function<Type, tuple const&>
  {
    Type operator()(tuple & p) const
    {
      return p.template get<element>();
    }
  };

  
  typedef WP::FT_Type & FT_Type_ref;

  struct TupleToFirstOf6thElement:
  public std::unary_function<FT_Type_ref, tuple const&>
  {
    FT_Type_ref operator()(tuple & p) const
    {
      if(p.template get<6>().size()==0)
        p.template get<6>().resize(1);
      return p.template get<6>()[0];
    }
  };

  
  typedef const Point_d & Point_d_const_ref;
  typedef const Sym_Type & Sym_Type_const_ref;
  
  typedef TupleToithElement<0,Point_d_const_ref> TupleToPoint_d;
  typedef TupleToithElement<3,Sym_Type_const_ref> TupleToSymType;
  typedef NonConstTupleToithElement<8,FT_Type_ref> TupleToPcond;
  typedef TupleToFirstOf6thElement TupleToGain;
  typedef TupleToithElement<1,FT> TupleToProj;

  
  typedef boost::transform_iterator<TupleToPoint_d, const_iterator, Point_d_const_ref> point_d_iterator;
  typedef boost::transform_iterator<TupleToSymType, const_iterator, Sym_Type_const_ref> sym_type_iterator;
  typedef boost::transform_iterator<TupleToGain, iterator, FT_Type_ref> gain_iterator;
  typedef boost::transform_iterator<TupleToPcond, iterator, FT_Type_ref> pcond_iterator;
  typedef boost::transform_iterator<TupleToProj, iterator, FT> proj_iterator;

  
  
  ///This allows to iterate over some specific population
  struct Belongs_to_pop {
    unsigned int pop;    
    Belongs_to_pop(unsigned int p){pop=p;}
    bool operator()(tuple & t) { return t.template get<3>()==pop; }
  };
  
  typedef boost::filter_iterator<Belongs_to_pop, iterator> pop_filtered_iterator;
  typedef boost::transform_iterator<TupleToPoint_d, pop_filtered_iterator , Point_d> pop_filtered_point_d_iterator;



protected:
  unsigned int dim;
  
  //parameter of the bernoulli distribution used to build this point cloud
  P0Dist_T P0Dist;
  
  vect  points;

  std::vector<Sym_Type> saved_state;

  //contains the specification (or filename) for each population id (if they were loaded separately, otherwise there is just one file)
  std::vector<std::string> spec_vec; 

  
  boost::random::mt19937 gen; //mersenne_twister

  //  boost::random::mt19937 perm_gen; //mersenne_twister for permutations based test

  
  ///number of points for each population
  CountVec counts;
  
public:
  
 T_point_cloud() : dim(0) {
    gen.seed(std::time(0));
    //boost::random::uniform_int_distribution<> unif();
    //perm_gen.seed(unif(gen));
  }
  
  ~T_point_cloud(){
    //std::cout<<"Destructor of point_cloud called"<<std::endl;
    
  }

//   ~T_point_cloud(){
//     if(saved_state!=NULL)
//       delete saved_state;
//     saved_state=NULL;
//   }

  
  ///this is used when number of pops are known in advance
  ///you can't call load_point_cloud after this
  ///points need to be added only by means of add_point or add_tuple
//  T_point_cloud(unsigned int npops, unsigned int _dim) : dim(_dim), counts(npops) {gen.seed(std::time(0));   }
  T_point_cloud(unsigned int npops, unsigned int _dim, size_type res_size) : dim(_dim), counts(npops) {gen.seed(std::time(0)); points.reserve(res_size);   }

  void set_npops(unsigned npops){
    counts.resize(npops);
  }
  
  size_type get_dim() const {return dim;}
  size_type get_size() const {return points.size();}

  void set_P0Dist(std::vector<WP> & P0Dst){P0Dist=P0Dst;}
  std::vector<WP> get_P0Dist(){return P0Dist;}
  
  iterator get_begin() {return points.begin();}
  iterator get_end() {return points.end();}

  point_d_iterator get_begin_point_d() {return point_d_iterator(points.begin(), TupleToPoint_d());}
  point_d_iterator get_end_point_d() {return point_d_iterator(points.end(), TupleToPoint_d());}

  sym_type_iterator get_begin_sym_type() {return sym_type_iterator(points.begin(), TupleToSymType());}
  sym_type_iterator get_end_sym_type() {return sym_type_iterator(points.end(), TupleToSymType());}

  gain_iterator get_begin_gain(){return gain_iterator(points.begin(), TupleToGain());}
  gain_iterator get_end_gain(){return gain_iterator(points.end(), TupleToGain());}

  pcond_iterator get_begin_pcond(){return pcond_iterator(points.begin(), TupleToPcond());}
  pcond_iterator get_end_pcond(){return pcond_iterator(points.end(), TupleToPcond());}


  proj_iterator get_begin_proj(){return proj_iterator(points.begin(), TupleToProj());}
  proj_iterator get_end_proj(){return proj_iterator(points.end(), TupleToProj());}

  
  pop_filtered_point_d_iterator get_begin_pop_filtered_point_d(int pop) {return pop_filtered_point_d_iterator(pop_filtered_iterator(Belongs_to_pop(pop),points.begin(),points.end()),TupleToPoint_d());}
  pop_filtered_point_d_iterator get_end_pop_filtered_point_d(int pop) {return pop_filtered_point_d_iterator(pop_filtered_iterator(Belongs_to_pop(pop),points.end(),points.end()),TupleToPoint_d());}


  Point_d& at_point_d(size_type i){return (points.at(i)).template get<0>();}

  tuple& at(size_type i){return (points.at(i));}

  //coordinate filter: only consider coordinates from coord_from to coord_to
  void load_point_cloud(std::string fname, size_type max_samples= std::numeric_limits<size_type>::max(), int coord_from=0, int coord_to=-1);
  void load_point_cloud_from_R(std::string fname);
  
  ///this one is to be used when multiple pops are specified in just one file
  ///first line contains dimension, number of points and number of populations
  ///after the coordinates of each point one integer in [0..number of pops-1] indicates the population which the point belongs to
  void load_multiple_pops_point_cloud(std::string fname);
  void load_multiple_pops_point_cloud_from_R(std::string fname);

  //this is only used when loading pops from one file (load_multiple_pops...)
  //the training population is exactly the one given, no theta0 sampling
  //then P0Dist is ML of the given data
  void set_P0Dist_as_ML();
  
  //mix the point clouds in pcs into this object
  // each point cloud in pcs must contain only one population
  //by randomly selecting from pcs with multinomial dist specified by P0Dist 
  //until n samples are produced or no more samples are left from the selected pop
  //pcs are modified by shuffling and  consuming samples from each one
  template <class RNGType>
  void sampleFromPops(RNGType & rng, std::vector<T_point_cloud*> pcs,std::vector<WP> * P0Dist,size_type n);


  //deletes content of this and then
  //samples from pcs using two windows of size W each and separated by a buffer of size b intially
  //until n samples are produced or no more samples are left from the selected pop
  template <class RNGType>
  void sampleFromSerie(RNGType & rng, T_point_cloud* pcz,std::vector<WP> P0Dist,size_type n, size_type w, 
                       size_type b, size_type shift=0);

  
  void add_point(Point_d p);
  void add_tuple(tuple t);
  
  ///just shuffles the id part of each tuple 
  void shuffle_population_ids(boost::random::mt19937 & gener);
  ///save population ids order (e.g., before shuffling)
  void save_ids_state();
  ///restore population ids order (e.g., after shuffling)
  void restore_ids_state();
  

  
  ///shuffles the point cloud
  template <class RNGType>
  void full_shuffle(RNGType & rng);
  
  //uses built-in RNG
  void default_full_shuffle();
  
  unsigned int get_number_of_pops(){ return counts.size();}
  
  const CountVec & getCounts(){ return counts;}
  //void setRandomSeed(boost::random::mt19937::result_type seed){ gen.seed(seed);}
  
  std::string getSpec(int population_id){return (population_id<(int)spec_vec.size()?spec_vec[population_id]:"");}

  ///assigns to each sample of population p a weight total_num_of_samples
  void assign_proportional_weights();

  //assigns to each sample a weight of 1
  void assign_equal_weights();
  
  //assign id to points : useful for graph persistence
  //must be called after everything is loaded
  void assign_id_to_points();
  
  //starts from it and consumes toConsume symbols 0
  std::vector<size_type> resizeConsume(iterator it,size_type toConsume);
  
  //first erase everything, then copy from from to this
  void copyFrom(T_point_cloud & from, size_type max_samples, size_type shift=0);
  
  
  
};


// Implementation
//i===============================================================================



//first erase everything, then copy from from to this
template <class Kernel>
void T_point_cloud<Kernel>::copyFrom(T_point_cloud<Kernel> & from, size_type max_samples, size_type shift){
  points.clear();
  points.reserve(max_samples);
  
  for(iterator it=from.get_begin()+shift;(it!=from.get_end())&&(max_samples>0);it++,max_samples--)
    points.push_back(*it);
  
}



//starts from it and consumes toConsume symbols 0
template <class Kernel>
std::vector<typename T_point_cloud<Kernel>::size_type> T_point_cloud<Kernel>::resizeConsume(iterator it,size_type toConsume){
  std::vector<size_type> shift(2,0);

  shift[0]=toConsume;
  shift[1]=0;
  while((toConsume>0) && (it!=this->get_end())){
    Sym_Type & sym2 = (it++)->template get<3>();
    if(sym2==0)
      --toConsume;
    else
      shift[1]++;
  }  
  
  vect newVec;
  size_type remainingSize = this->get_end()-it; 
  newVec.reserve(remainingSize);
  std::cout<<"Copying from "<<it-this->get_begin()<<std::endl;

  std::copy(it,this->get_end(),std::back_inserter(newVec));
  
  points.clear();
  points.reserve(remainingSize);
  std::copy(newVec.begin(),newVec.end(),std::back_inserter(points));
   
  return shift;
    
}



template <class Kernel>
void T_point_cloud<Kernel>::assign_id_to_points(){
  for(size_type i=0;i<points.size();i++){
    points[i].template get<7>() = i; 
  }
}


template <class Kernel>
void T_point_cloud<Kernel>::load_multiple_pops_point_cloud(std::string fname){
  
  if(points.size()>0){
    std::cerr << "Fatal error: Only one file is admitted for files with mixed populations \n";
    exit(EXIT_FAILURE);
  }

  int population_id;
  
  size_type nb, i, j,d, pops;
  std::vector<double> coords;
  
  std::ifstream fp;
  fp.open(fname.c_str(), std::ios::in);
  // check
  if (! fp.good()){
    std::cerr << "Fatal error: Cannot open file <" << fname << ">\n";
    exit(EXIT_FAILURE);
  }
  
  fp >> d >> nb >> pops;
  
  if(d==0){
    std::cerr << "Invalid dimension in file <" << fname << ">\n";
    exit(EXIT_FAILURE);
  }

  if(nb==0){
    std::cerr << "No points in file <" << fname << ">\n";
    exit(EXIT_FAILURE);
  }

 
  if(dim==0)
    dim=d;
  else if(d!=dim){
    std::cerr << "Fatal error: dimension does not match <" << fname << ">\n";
    exit(EXIT_FAILURE);
  }
    
  if(pops==0){
    std::cerr << "Bad number of populations <" << fname << ">\n";
    exit(EXIT_FAILURE);
  }


  counts.resize(pops);
  
  coords.reserve(dim);
  coords.resize(dim);
  
  points.reserve(points.size()+nb);
  
  for(i=0;i<nb;i++){
    for(j=0;j<dim;j++){
      if(fp.eof()){
	std::cerr << "Missing data in <" << fname << ">\n";
	exit(EXIT_FAILURE);
      }else{
	fp >> coords[j];
#ifndef NDEBUG 
	//	if(i<=1){
	//std::cout<<coords[j]<<" ";
	//if(j==dim-1)
	//  std::cout<<std::endl;
	//}
#endif
      }
    }
    fp >> population_id;
    Point_d p(coords.size(), coords.begin(), coords.end());
    points.push_back(tuple(p,0.0,"",population_id));
    counts[population_id]++;
  }
  
  spec_vec.push_back(fname);
  
  fp.close();
  std::cout << boost::format("Section<Loading points>\n#nb points:%d \n\n") % points.size() ;
  
  set_P0Dist_as_ML();
  
}



template <class Kernel>
void T_point_cloud<Kernel>::load_point_cloud(std::string fname,  size_type max_samples, int coord_from, int coord_to)
{
  int population_id=counts.size();
  
  size_type nb, i, j,d;
  
  
  std::ifstream fp;
  fp.open(fname.c_str(), std::ios::in);
  // check
  if (! fp.good()){
    std::cerr << "Fatal error: Cannot open file <" << fname << ">\n";
    exit(EXIT_FAILURE);
  }
  
  fp >> d >> nb;
  
  if(d==0){
    std::cerr << "Invalid dimension in file <" << fname << ">\n";
    exit(EXIT_FAILURE);
  }

  if(nb==0){
    std::cerr << "No points in file <" << fname << ">\n";
    exit(EXIT_FAILURE);
  }

 
  size_type filtered_d;
  bool filtered = false;
  
  if(coord_to>=(int)d){
    std::cerr << "wrong coord_to " << coord_to << " in " << fname << ">\n";
    exit(EXIT_FAILURE);
  }
  
  if(coord_to>=coord_from){
    filtered_d = coord_to-std::max(coord_from,0)+1;
    filtered_d = std::min(filtered_d,d); //can't be larger than d
    filtered = true;
  }else //no filter
    filtered_d = d;
  
  if(dim==0)
      dim=filtered_d;
  else if(filtered_d!=dim){
    std::cerr << "Fatal error: dimension does not match <" << fname << ">\n";
    exit(EXIT_FAILURE);
  }
    
  
  //coords.reserve(dim);
  //coords.resize(dim);
  std::vector<double> coords(dim);
  
  if(max_samples<nb)
    std::cout<<"Loading only "<<max_samples<< " samples."<<std::endl;
  
  nb = std::min(nb,max_samples);
  
  points.reserve(points.size()+nb);
  
  double trash;//we put here the coordinates that we want to filter out
  
  
  for(i=0;i<nb;i++){
    size_type index_in_coords=0;
    for(j=0;j<d;j++){
      if(fp.eof()){
	std::cerr << "Missing data in <" << fname << ">\n";
	exit(EXIT_FAILURE);
      }else{
        if(!filtered || (((int)j>=coord_from) && ((int)j<=coord_to)))
          fp >> coords[index_in_coords++];
        else
          fp >> trash;
#ifndef NDEBUG 
	//	if(i<=1){
	//std::cout<<coords[j]<<" ";
	//if(j==dim-1)
	//  std::cout<<std::endl;
	//}
#endif
      }
    }
    Point_d p(coords.size(), coords.begin(), coords.end());
    points.push_back(tuple(p,0.0,"",population_id));
  }

  counts.push_back(nb);

  spec_vec.push_back(fname);
  
  fp.close();
  std::cout << boost::format("Section<Loading points>\n#nb points:%d \n\n") % points.size() ;
  std::cout << "Dimension: " <<dim <<std::endl;
}



template <class Kernel>
void T_point_cloud<Kernel>::load_point_cloud_from_R(std::string fname)
{
  int population_id=counts.size();

  size_type nb, i, j,d;
  std::vector<double> coords;
  

  // load bigmatrix in R using descriptor (descriptor is assumed to have the variable name "desc")
  RInside & R=RInside::instance();          // get the R instance 
  std::string str0= "library('bigmemory')\n";
  R.parseEval(str0);
  str0 += "load('" + fname +  "')\n";
  R.parseEval(str0);
  str0 += "bdata<-attach.big.matrix(desc)\n";
  R.parseEval(str0);
  str0 += "Rmatrix<-as.matrix(bdata)\n";
  //R.parseEval(str0); 
  
  SEXP ans = R.parseEval(str0);

  Rcpp::NumericMatrix M(ans);
  // find dimension and n

  d=M.ncol();
  nb=M.nrow();
  
  if(d==0){
    std::cerr << "Invalid matrix dimension, described by <" << fname << ">\n";
    exit(EXIT_FAILURE);
  }

  if(nb==0){
    std::cerr << "No points matrix described by<" << fname << ">\n";
    exit(EXIT_FAILURE);
  }

 
  if(dim==0)
    dim=d;
  else if(d!=dim){
    std::cerr << "Fatal error: dimension does not match <" << fname << ">\n";
    exit(EXIT_FAILURE);
  }
    
  
  coords.reserve(dim);
  coords.resize(dim);
  
  points.reserve(points.size()+nb);
  
   for(i=0;i<nb;i++){
     for(j=0;j<dim;j++){
 	coords[j]=M(i,j);
 #ifndef NDEBUG 
 	// if(i<=10){
 	//   std::cout<<coords[j]<<" ";
 	//   if(j==dim-1)
 	//     std::cout<<std::endl;
 	// }
 #endif
       
     }
     Point_d p(coords.size(), coords.begin(), coords.end());
     points.push_back(tuple(p,0.0,"",population_id));
   }
 
   counts.push_back(nb);
 
  spec_vec.push_back(fname);

  std::cout << boost::format("Section<Loading points>\n#nb points:%d \n\n") % points.size() ;

  //release R resources
  str0 ="rm(bdata)\n";
  str0+="rm(Rmatrix)\n";
  str0+="gc()\n";
  R.parseEval(str0); 
  

#ifndef NDEBUG 
  // int ii=0;
  // for(pop_filtered_point_d_iterator it=this->get_begin_pop_filtered_point_d(population_id);(it!=this->get_end_pop_filtered_point_d(population_id))&&(ii<=10);it++,ii++)
  //   std::cout<<*it<<std::endl;
#endif
  

}

template <class Kernel>
void T_point_cloud<Kernel>::load_multiple_pops_point_cloud_from_R(std::string fname)
{
  size_type nb, i, j,d, pops;
  std::vector<double> coords;
  

  // load bigmatrix in R using descriptor (descriptor is assumed to have the variable name "desc")
  RInside & R=RInside::instance();          // get the R instance 
  std::string str0= "library('bigmemory')\n";
  R.parseEval(str0);
  str0 += "load('" + fname +  "')\n";
  R.parseEval(str0);
  str0 += "bdata<-attach.big.matrix(desc)\n";
  R.parseEval(str0);
  str0 += "Rmatrix<-as.matrix(bdata)\n";
  //R.parseEval(str0); 
  
  SEXP ans = R.parseEval(str0);

  Rcpp::NumericMatrix M(ans);
  // find dimension and n

  d=M.ncol()-1; // -1 because of label
  nb=M.nrow();
  
  str0 = "length(unique(Rmatrix[,dim(Rmatrix)[2]]))\n";
  pops = Rcpp::as< int >(R.parseEval(str0));

  std::cout << "Found " << pops << " populations" << std::endl;
  
  if(pops<2){
    std::cerr << "Invalid number of populations " << pops << "\n";
    exit(EXIT_FAILURE);
  }

  
  if(d==0){
    std::cerr << "Invalid matrix dimension, described by <" << fname << ">\n";
    exit(EXIT_FAILURE);
  }

  if(nb==0){
    std::cerr << "No points matrix described by<" << fname << ">\n";
    exit(EXIT_FAILURE);
  }

 
  if(dim==0)
    dim=d;
  else if(d!=dim){
    std::cerr << "Fatal error: dimension does not match <" << fname << ">\n";
    exit(EXIT_FAILURE);
  }
    
  counts.resize(pops);

  
  coords.reserve(dim);
  coords.resize(dim);
  
  points.reserve(points.size()+nb);
  
   for(i=0;i<nb;i++){
     for(j=0;j<dim;j++){
 	coords[j]=M(i,j);
 #ifndef NDEBUG 
 	// if(i<=10){
 	//   std::cout<<coords[j]<<" ";
 	//   if(j==dim-1)
 	//     std::cout<<std::endl;
 	// }
 #endif
       
     }
     int population_id = M(i,dim);
     Point_d p(coords.size(), coords.begin(), coords.end());
     points.push_back(tuple(p,0.0,"",population_id));
     counts[population_id]++;
   }
  
  spec_vec.push_back(fname);

  std::cout << boost::format("Section<Loading points>\n#nb points:%d \n\n") % points.size() ;

  //release R resources
  str0 ="rm(bdata)\n";
  str0+="rm(Rmatrix)\n";
  str0+="gc()\n";
  R.parseEval(str0); 
  

#ifndef NDEBUG 
  // int ii=0;
  // for(pop_filtered_point_d_iterator it=this->get_begin_pop_filtered_point_d(population_id);(it!=this->get_end_pop_filtered_point_d(population_id))&&(ii<=10);it++,ii++)
  //   std::cout<<*it<<std::endl;
#endif
  
  set_P0Dist_as_ML();

  
}


template <class Kernel>
void T_point_cloud<Kernel>::set_P0Dist_as_ML()
{
  //build ML dist
  std::cout << "using ML dist as reference (normally, no theta0 sampling was used)" << std::endl;
  unsigned npops=counts.size();
  P0Dist.resize(npops); 
  for(unsigned s=0;s<npops;s++){
    P0Dist[s]= WP(counts[s])/WP(points.size());
    std::cout << P0Dist[s].getWeightProb() << " ";
  }
  std::cout << std::endl;

  
}


#include <boost/random/discrete_distribution.hpp>
#include <boost/random/variate_generator.hpp>
#include <algorithm> // for copy
#include <iterator> // for ostream_iterator

template <class Kernel>
template <class RNGType>
void T_point_cloud<Kernel>::sampleFromPops(RNGType & rng,std::vector<T_point_cloud<Kernel> *> pcs,std::vector<WP> * P0Dst,size_type maxn){

  unsigned npops = pcs.size();
  CGAL_precondition(npops>0);

  dim = pcs[0]->get_dim();
  
  size_type total_given_samples = 0;
  
  counts.resize(npops,0);
  
  for(unsigned i=0; i!=npops;i++){
    CGAL_precondition(dim==pcs[i]->get_dim());
    CGAL_precondition(pcs[i]->get_number_of_pops()==1);
    total_given_samples+=pcs[i]->get_size();
    spec_vec.push_back(pcs[i]->getSpec(0)); //each point cloud is supposed to contain only one population
    
    //shuffle each population
    pcs[i]->full_shuffle(rng);
    
  }
  
  if(P0Dst!= NULL){
    CGAL_precondition(npops==P0Dist.size());
    P0Dist = *P0Dst;
  }else{
    //build ML dist
    P0Dist.resize(npops);
    for(unsigned s=0;s<npops;s++)
      P0Dist[s]= WP(pcs[s]->get_size())/WP(total_given_samples);

  }
  
  std::cout<<"Sampling from populations according to the following distribution: "<<std::endl;
  std::vector<double> P0Double(npops);
  for(unsigned s=0;s<npops;s++){
    P0Double[s]= P0Dist[s].getWeightProb();
    std::cout<<P0Double[s]<<" ";
  }
  std::cout<<std::endl;
  boost::random::discrete_distribution<> dist(P0Double.begin(), P0Double.end());

  boost::variate_generator<RNGType&, boost::random::discrete_distribution<> > randomNumber(rng, dist);
   
  size_type maxnsamples = std::min(total_given_samples,maxn);
  points.reserve(maxnsamples);
  
  for(size_type i = 0; i<maxnsamples;i++){
    int randPop = randomNumber();
    
    if(pcs[randPop]->points.size()>0){
      //std::cout<<randPop;

      points.push_back(tuple(pcs[randPop]->points.back().template get<0>(),
			     0.0,"",randPop));
      counts[randPop]++;
      
      pcs[randPop]->points.pop_back();//consume it
      
    }else
      break;

  }
  std::cout<<std::endl;

  std::cout<<"number of samples generated from each population:";
  copy(counts.begin(), counts.end(), std::ostream_iterator<size_type>(std::cout, " "));
  std::cout<<std::endl;
  
  std::cout<<"Unused samples according to desired number of samples: "<<points.capacity()-points.size()<< std::endl;

  unsigned nonempty_pops=0;
  size_type acc = 0;
  for(unsigned s=0;s<npops;s++){
    acc += pcs[s]->points.size();
    if(counts[s]>0)
      nonempty_pops++;
  }
  std::cout<<"Unused samples: "<<acc<< std::endl;
  if(nonempty_pops<2){
    std::cerr<<"Less than 2 non empty populations. Aborting."<<std::endl;
    exit(1);
  }
  
//   if(false){
//     std::cout<<"USING ML of the pops after sampling"<<std::endl;
//     for(unsigned s=0; s<npops; s++)
//       P0Dist[s]= WP(getCounts()[s])/WP(get_size());
//   }
  
  
}

template <class Kernel>
template <class RNGType>
void T_point_cloud<Kernel>::sampleFromSerie(RNGType & rng, T_point_cloud* pcz,std::vector<WP> P0Dist,
                                            size_type maxn, size_type w, size_type b, size_type shift){
  unsigned npops = 2;
  dim = pcz->get_dim();
  
  size_type total_given_samples = pcz->get_size();
  
  counts.resize(npops,0);

  std::cout<<"Sampling from populations according to the following distribution: "<<std::endl;
  std::vector<double> P0Double(npops);
  for(unsigned s=0;s<npops;s++){
    P0Double[s]= P0Dist[s].getWeightProb();
    std::cout<<P0Double[s]<<" ";
  }
  std::cout<<std::endl;
  boost::random::discrete_distribution<> dist(P0Double.begin(), P0Double.end());

  boost::variate_generator<RNGType&, boost::random::discrete_distribution<> > randomNumber(rng, dist);
  
  points.clear();
  points.reserve(std::min(2*total_given_samples-w-b,maxn) );//could do - shift but not necessary
  
  //indices for each window
  size_type i = shift;
  size_type j = shift + w + b; 
  
  for(size_type nsamples= 0;(nsamples<maxn) && (i<total_given_samples) && (j<total_given_samples);nsamples++){
    int randPop = randomNumber();

    points.push_back(tuple(pcz->points[(randPop?j++:i++)].template get<0>(),0.0,"",randPop));

    counts[randPop]++;

  }

  //std::cout<<"last index for first window: "<<i<<std::endl;
  //std::cout<<"last index for second window: "<<j<<std::endl;
  
}


template <class Kernel>
void T_point_cloud<Kernel>::add_point(Point_d p)
{
   points.push_back(p);//this just instantiates the point_d part of the triple
}


template <class Kernel>
void T_point_cloud<Kernel>::add_tuple(tuple t)
{
   points.push_back(t);
   counts[t.template get<3>()]++;
}

#include <algorithm>
#include <boost/random/uniform_int.hpp>
#include <boost/random/variate_generator.hpp>

template <class Kernel>
template <class RNGType>
void T_point_cloud<Kernel>::full_shuffle(RNGType & rng){
  boost::uniform_int<> uni_dist;
  boost::variate_generator<RNGType&, boost::uniform_int<> > randomNumber(rng, uni_dist);
  std::random_shuffle(points.begin(),points.end(),randomNumber);
}

//uses built-in random number generator
template <class Kernel>
void T_point_cloud<Kernel>::default_full_shuffle(){
  std::random_shuffle(points.begin(),points.end());
}

//based on stl's random_shuffle
template <class Kernel>
void T_point_cloud<Kernel>::shuffle_population_ids(boost::random::mt19937 & gener){
  typename iterator::difference_type i, n;
  n = (points.end()-points.begin());
  for (i=n-1; i>0; --i){ 
    boost::random::uniform_int_distribution<> dist(0, i);
    int rnd_index=dist(gener);
    //if(i>n-10)
    //  std::cout<<"DEBUG rnd_index"<<rnd_index<<std::endl;
    std::swap (points.begin()[i].template get<3>(),points.begin()[rnd_index].template get<3>());
  }
}


template <class Kernel>
void T_point_cloud<Kernel>::save_ids_state(){
  //if(saved_state!=NULL)
  saved_state.resize(points.size());
  //else
  //  saved_state=new std::vector<Sym_Type>(points.size());

  for(size_type i=0;i<points.size();i++){
    //if(i<100)
    //  std::cout<<points[i].template get<3>()<<std::endl;
    saved_state[i]=points[i].template get<3>();
  }

}

template <class Kernel>
void T_point_cloud<Kernel>::restore_ids_state(){
  //CGAL_precondition(saved_state != NULL);
  CGAL_precondition(saved_state.size()==points.size());

  for(size_type i=0;i<points.size();i++){
    points[i].template get<3>()=saved_state[i];
    //if(i<100)
    //  std::cout<<points[i].template get<3>()<<std::endl;
  }

}




//assigns to each sample of population p a weight total_num_of_samples/samples_in_p
template <class Kernel>
void T_point_cloud<Kernel>::assign_proportional_weights(){
  for(iterator it=points.begin();it!=points.end();it++)
    it->template get<4>() = (double)points.size()/(double)counts[it->template get<3>()];
}

//assigns to each sample a weight of 1
template <class Kernel>
void T_point_cloud<Kernel>::assign_equal_weights(){
  for(iterator it=points.begin();it!=points.end();it++)
    it->template get<4>() = 1;
}





///This class a represent a subset of a (sorted) T_point_cloud by means of two indexes (begin-end)
//i===============================================================================
// point cloud slice: we only keep 2 iterators to store the subset
// of a point cloud
//i===============================================================================
template <class Point_cloud>
class T_point_cloud_slice{
public:
  typedef typename Point_cloud::K 				    K;
  typedef typename K::Point_d                  Point_d;
  typedef typename K::Vector_d                  Vector_d;
  typedef typename K::FT 				    FT;

  typedef typename Point_cloud::size_type   	    index_type;
  typedef typename Point_cloud::iterator   	    iterator;
  typedef typename Point_cloud::point_d_iterator   	    point_d_iterator;
  typedef typename Point_cloud::TupleToProj                 TupleToProj;
  typedef typename Point_cloud::proj_iterator            proj_iterator;
  typedef typename Point_cloud::tuple 			tuple;
  typedef typename Point_cloud::size_type 		size_type;
  typedef typename Point_cloud::CountVec                CountVec;
  
  typedef T_lessTuple<tuple,1> lessProj;
  
  typedef Point_cloud P_cloud;
protected:
  Point_cloud& whole_pc; // reference to the whole point cloud
  index_type _beg, _end;   // slice of red points

public:  
  T_point_cloud_slice(Point_cloud& apc) : 
    whole_pc(apc),
    _beg(0), _end(apc.get_size()-1) {}

  Point_cloud& get_whole_pc() {return whole_pc;}
  
  void set_bounds_of_slice(index_type a, index_type b){
    _beg = a; _end = b;}

  index_type get_bound_beg(){return _beg;}
  index_type get_bound_end(){return _end;}

  // How many points in the whole cloud and in each sub-cloud?
  size_t get_whole_cloud_size() const{ return whole_pc.get_size();}
  
  size_t size() const{ return _end-_beg+1;}
  
  iterator begin(){return whole_pc.get_begin()+_beg;}
  iterator end(){return whole_pc.get_begin()+_end+1;} //+1 because end iterator needs to be past the last element
  
  point_d_iterator get_begin_point_d() {return whole_pc.get_begin_point_d()+_beg;}
  point_d_iterator get_end_point_d() {return whole_pc.get_begin_point_d()+_end+1;}

  proj_iterator get_begin_proj(){return proj_iterator(begin(), TupleToProj());}
  proj_iterator get_end_proj(){return proj_iterator(end(), TupleToProj());}

  
  
  Point_d& at_point_d(size_type i){return (whole_pc.at(i+_beg)).template get<0>();}
  FT& at_sortCrit(size_type i){return (whole_pc.at(i+_beg)).template get<1>();}
  unsigned int& at_pop(size_type i){return (whole_pc.at(i+_beg)).template get<3>();}

  
  size_type get_dim() const {return whole_pc.get_dim();}

  unsigned int get_number_of_pops(){ return whole_pc.get_number_of_pops();}

  bool is_monocolor(){
    if(size()==0)
      return true;//why not...
    else{
      unsigned int first_element_pop=at_pop(0);
      for(unsigned i=1;i<size();i++)
	if(at_pop(i)!=first_element_pop)
	  return false;
      return true;
    }
      
  }

  void getPopIdCounts(CountVec & v){
    int npops=whole_pc.get_number_of_pops();
    v.resize(npops);
    for(int i=0;i<npops;i++)
      v[i]=0;
    for(iterator it=begin();it!=end();it++)
	v[it->template get<3>()]++;
  }
  
  bool isPoint_dPresent(Point_d & p){
    std::cerr<<"verifying.."<<std::endl;
    return (find(get_begin_point_d(),get_end_point_d(),p)!=get_end_point_d());
  }
  
  bool all_equal(){
    for(unsigned i=0;i<size()-1;i++)
        if(at_point_d(i)!=at_point_d(i+1))
          return false;
    
    return true;
  }

  
};



//i===============================================================================

#endif
