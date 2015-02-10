#ifndef INSTANTIATIONS_H_
#define INSTANTIATIONS_H_

#include <boost/serialization/export.hpp>
#include <boost/graph/graph_concepts.hpp>

// Points in d-dimenions, and point cloud
//i===============================================================================

#include<CGAL/Cartesian_d.h>

typedef CGAL::Cartesian_d<double>                    Kernel_d;


//#include <CGAL/Gmpq.h>
//typedef  CGAL::Cartesian_d<CGAL::Gmpq>           Kernel_d;




// Selected geometric types
//typedef Kernel_d::FT                 FT;
//typedef Kernel_d::Point_d            Point_d;
//typedef Kernel_d::Vector_d           Vector_d; 


#include "Point_cloud.h"
typedef T_point_cloud<Kernel_d>        Point_cloud;
typedef T_point_cloud_slice<Point_cloud>  Point_cloud_slice;

    typedef Point_cloud::WP WP;
    typedef Point_cloud::Point_d Point_d;
    typedef Point_cloud::Sym_Type Sym_type;
    typedef Point_cloud::P0Dist_T P0Dist_T;
    typedef Point_cloud::size_type size_type;
    typedef Point_cloud::point_d_iterator point_d_iterator;
    typedef Point_cloud::sym_type_iterator sym_type_iterator;


    typedef point_d_iterator Ctxt_iterator;
    typedef sym_type_iterator Sym_iterator;

//#include "mpreal.h"
//using mpfr::mpreal; 

#include "LogWeightProb.h"
    

template <class Kernel, class Pair, class DistFunctor=typename Kernel::Squared_distance_d>
struct Distance
{
public:
  typedef typename Kernel::FT     FT;
  typedef Pair Point;
  typedef FT         ElementType;
  typedef FT         ResultType;
private:
  DistFunctor s_dist; //it's a functor, then I need an instance object
public:
  inline FT operator()(const Pair& p, const Pair& q)const{return s_dist(*p.first, *q.first);}
  template <class U, class V>
  inline ResultType accum_dist(const U& a, const V& b, std::size_t)const
  {
    return (a-b)*(a-b);
  }
  template <class Iterator1, class Iterator2>
  inline ResultType operator()(Iterator1 a, Iterator2 b, std::size_t size, ResultType worst_dist = -1)const
  {
    ResultType res = 0;
    for(unsigned i = 0; i < size; i++, a++, b++)
      res += this->accum_dist(*a, *b, size);
    return res;
  }
};

// template <class Kernel, class Pair>
// typename Kernel::Squared_distance_d  Distance<Kernel, Pair>::s_dist;

#include <math.h>    

template <class Kernel, class Pair>
struct MinkowskiDistance
{
public:
  typedef typename Kernel::FT     FT;
  typedef Pair Point;
  typedef FT         ElementType;
  typedef FT         ResultType;

  template <class U, class V>
  inline ResultType accum_dist(const U& a, const V& b, std::size_t)const
  {
    FT power=1./3.;
    return std::pow(std::abs(a-b),power);
  }
  template <class Iterator1, class Iterator2>
  inline ResultType operator()(Iterator1 a, Iterator2 b, std::size_t size, ResultType worst_dist = -1)const
  {
    ResultType res = 0;
    for(unsigned i = 0; i < size; i++, a++, b++)
      res += this->accum_dist(*a, *b, size);
    return res;
  }
};






#include <CGAL/Weighted_Minkowski_distance.h>

// template <class Kernel>
// class MinkowskiDistance{
// public:
//   typedef typename Kernel::FT     FT;
//   typedef typename Kernel::Point_d     Point_d;
// 
// 
//   FT operator()(Point_d p, Point_d q){
//     std::vector<FT> weights(1.,p.dimension());
// 
//     FT power = 1./3.;
//     
//     std::cout<<"computing minkowski for "<<p<<" and "<<std::endl<<q<<std::endl;
//     std::cout<<"power: "<<power<<std::endl;
//     
// 
//     CGAL::Weighted_Minkowski_distance<Kernel> mink(power,p.dimension(),weights);
//     FT res= mink.transformed_distance(p,q);
//     
//     std::cout<<"result: "<< res << std::endl;
//     
//     return res;
//   }
//   
// };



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
  double power;
public:
  K_power_of_N(){}
  K_power_of_N(double _power):power(_power){}
  K_power_of_N(K_power_of_N & kpwn){
    this->power = kpwn.power;
  }
  
  void setPower(double _power){power=_power;}
  
  SizeType operator()(SizeType n){
    //return std::max(floor(pow(n,power)),1.0);
    return ceil(pow(n,power));
  }
  
  std::string toString(){
    std::ostringstream s;
    s << power;
    //return std::string("max_floor_n^")+s.str()+"_1";
    return std::string("ceil_n^")+s.str();
  }
  
};

//template <class SizeType>
//double K_power_of_N<SizeType>::power;   

template <class SizeType>
class K_C_power_of_log_of_N{
  static double power;
  static double c;
public:
  static void setPower(double _power){power=_power;}
  
  static void setConst(double _const){c=_const;}

  SizeType operator()(SizeType n){
    SizeType ret = c * ceil(pow(log(n),power));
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

typedef T_Pair<Point_d,Sym_type> Pair;


template <class SizeType>
double K_C_power_of_log_of_N<SizeType>::power;   

template <class SizeType>
double K_C_power_of_log_of_N<SizeType>::c;   

#include "SVM_PFS.h"

typedef Constant_PFS<Sym_type, Point_d, WP, P0Dist_T,Sym_iterator, Ctxt_iterator> ConstantPFS;

//default sqDistance
typedef Distance<Kernel_d, Pair> DistanceT;

//typedef MinkowskiDistance<Kernel_d, Pair > DistanceT;

typedef CADS::T_ANN_metric_space_proximity_tree<DistanceT >    ANN_proximity_tree;
//#define PROXTREES 
#ifdef PROXTREES
typedef CADS::T_ANN_meta<ANN_proximity_tree, Is_lower_point<Pair> > KNN;
#else
typedef SBL::CADS::T_ANN_FLANN_wrapper<DistanceT, Get_point<Pair> >       KNN;
#endif

typedef Point_cloud::CountVec CountVec;

typedef LabeledKNN<CountVec, KNN> LKNN;

//typedef K_C_power_of_log_of_N<size_type> Kofn; 
typedef K_power_of_N<size_type> Kofn; 

typedef KNN_PFS<LKNN, Sym_type, Point_d, WP, Kofn,Sym_iterator, Ctxt_iterator> KNNPFS;

//typedef K_power_of_N<size_type> KPowofn; 
//typedef KNN_PFS<LKNN, Sym_type, Point_d, WP, KPowofn> KNNPOWPFS;



typedef SVM_PFS< Sym_type, Point_d, WP,Sym_iterator, Ctxt_iterator> SVMPFS;

typedef BMA < Sym_type, Point_d, WP,Sym_iterator, Ctxt_iterator> BMAPFS;

typedef SwitchDefault< Sym_type, Point_d, WP ,Sym_iterator, Ctxt_iterator> SWITCHPFS;

typedef SimpleSwitch< Sym_type, Point_d, WP,Sym_iterator, Ctxt_iterator > SSWITCH;


typedef PFS<Sym_type, Point_d, WP,Sym_iterator, Ctxt_iterator> BasePFS; 

typedef typename BasePFS::PFSResult PFSResult;

#endif
