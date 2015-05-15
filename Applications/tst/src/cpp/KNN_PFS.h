#ifndef _KNN_PFS_H_
#define _KNN_PFS_H_

#include "PFS.h"
#include "Dim_d_tools.h"
#include<assert.h>

///Sym_type must be an unsigned type
///valid symbols: 0..alphaCard-1
template<class LabeledKNN, class Sym_type, class Point_d, class WP, class Kofn,class Sym_iterator, class Ctxt_iterator,
        class P0Dist_T>
//class KNN_PFS : public PFS<typename LabeledKNN::Sym_type,typename LabeledKNN::Point_d, WP>{
class KNN_PFS : public PFS<Sym_type,Point_d, WP,Sym_iterator, Ctxt_iterator>{
public:  
//  typedef typename LabeledKNN::Point_d Point_d;
//  typedef typename LabeledKNN::Sym_type Sym_type;
  typedef typename LabeledKNN::CountVec CountVec; 
  typedef typename CountVec::value_type size_type;
  typedef KNN_PFS Self;
  typedef PFS<Sym_type,Point_d, WP,Sym_iterator, Ctxt_iterator> Parent;
  typedef Constant_PFS<Sym_type, Point_d, WP, P0Dist_T,Sym_iterator, Ctxt_iterator> ConstPFS;
protected:
  LabeledKNN knn; // not a reference because cloning would be broken
  size_type n; //seen samples
  WP lambda; //lambda mixture as in Algoet 92 but here with p0pfs
  ConstPFS p0pfs;
  bool kt;//if true use KT estimator otherwise ML
  Kofn k_of_n;//functor object
public:

  //be careful: knn structure is kept
  void reset_n(){
    //std::cout<<"reseting n in KNN_PFS"<<std::endl;
    n=0;
  }
  
  void set_cache(bool _use_cache){
    knn.set_cache(_use_cache);
  }
  
  KNN_PFS(){}
  
  KNN_PFS(LabeledKNN & _knn,Sym_type _alphaCard,WP _lambda, ConstPFS & _p0pfs,Kofn & _kofn,bool _kt=false):Parent(_alphaCard),
  knn(_knn),n(0),lambda(_lambda),p0pfs(_p0pfs), kt(_kt),k_of_n(_kofn){}
  
  bool isValid(const Sym_type & x){
    return (x<this->alphaCard) && (x>=0);
  }
  
  WP predict (const Sym_type & x, const Point_d & c){
    assert(isValid(x));
    
    CountVec counts(this->alphaCard);
    
    size_type k=k_of_n(n);
    //std::cerr<<k<<std::endl;
   
    
    
    if(kt){
      knn.get_knn_counts(counts, &c,k);
      return seqKTEstimator<WP>( counts , x);
    }else
      if(n>0){
        knn.get_knn_counts(counts, &c,k);
        return (WP(1)-lambda)*p0pfs.predict(x,c) + lambda*MLEstimator<WP>( counts , x);
      }else
        return p0pfs.predict(x,c);
  }

  void process (const Sym_type & x, const Point_d & c){
    assert(isValid(x));

    knn.insert(&x,&c);
    n++;
  }

  std::string toString(){

    std::stringstream ss;
    ss<<"KNN PFS k(n)="<<k_of_n.toString()<<" "<<knn.toString()<<" kt="<<kt<<" lambda="<<lambda ;
    return ss.str(); 
  }

    std::string toSString(){
      return "KNN";
    }
  
  template<class Archive>
void serialize(Archive & ar, const unsigned int version)
{
    //boost::serialization::void_cast_register<Self, Parent>();
    ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(Parent);
    std::string aux(toString());
    ar & boost::serialization::make_nvp("KNN_PFS",aux);
}


  Self * clone(){
    return new Self(*this); //this should copy the knn structure
  }

  
};

#endif