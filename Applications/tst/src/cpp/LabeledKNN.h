#ifndef _LABELEDKNN_H_
#define _LABELEDKNN_H_
#include <boost/concept_check.hpp>


#include "Dim_d_tools.h"

//KNN must be instantiated with pairs (Point_d*,Sym_type*)
//builds a cache structure that starts to be reused when use_cache is set to true
//the exact same queries in the same order need to be performed (a check is done anyway to avoid inconsistencies)
//since we use pointers to sym_type, the current labels are seen, 
//which is what we need to recompute the statistic for permutations
template<class Count_Vec, class KNN>
class LabeledKNN{
public:
  typedef typename KNN::Point Pair;
  typedef typename Pair::first_type_noptr Point_d;
  typedef typename Pair::second_type_noptr  Sym_type;
  typedef Count_Vec CountVec;
  typedef typename CountVec::value_type size_type;
private:

struct qpoint_k_knn{
    Point_d * qpoint_ptr; //query point ptr
    size_type k; // k of the query //not needed but just for sanity check
    std::vector<Pair> res; // knn (pointd ptr,sym_type ptr)
};


KNN knn;

typedef std::list<qpoint_k_knn> cacheType; 
typedef typename cacheType::iterator cacheIterator;
cacheType cache;
cacheIterator cachePtr;
//bool training;

bool use_cache;//use_cache=false: means cache not filled yet

public:

  static std::string knnParams;
  
  void set_cache(bool _use_cache){
    use_cache=_use_cache;
  }
  
  LabeledKNN():use_cache(false){}//needed for boost serialization...
  
  LabeledKNN(KNN & _knn):knn(_knn),use_cache(false){
    //training = true;
    cachePtr = cache.end();
    //Iterators are not invalidated after inserts. http://stackoverflow.com/questions/13080013/does-the-value-of-stdlisttend-change-after-modifying-list
    //but in fact end() iterator seems to change...
    
    knn.set_query_type(KNN::ANN_BY_K);
  }
  
  ///be careful: pointers to Point_d and Sym_type are inserted
  void insert(Sym_type * x, Point_d* c){
    if(!use_cache)//else: already trained, nothing to insert
      knn.insert(Pair(c,x));
  }

  ///be careful: pointers to Point_d and Sym_type are inserted
  template <class Sym_iterator, class Ctxt_iterator>
  void insert(Sym_iterator sym_begin, Sym_iterator sym_end, Ctxt_iterator ctxt_begin, Ctxt_iterator ctxt_end){
    if(!use_cache){//else: already trained, nothing to insert
        Sym_iterator sym_it=sym_begin;
        Ctxt_iterator ctxt_it=ctxt_begin;
        for(;sym_it!=sym_end;sym_it++,ctxt_it++){
          knn.insert(Pair(&*ctxt_it,&*sym_it));
        }
    }
  }
  
  void get_knn_counts(CountVec & counts, Point_d* c, size_type k){
    knn.set_number_of_neighbors(k);

    //instead of using a local variable, use the res structure in cache
    std::vector<Pair> * res;
    
    if(!use_cache){ //==we are training it
      Sym_type* dummy=0;//query point's label doesn't matter
      
      //create new element in the list with cachePtr
      qpoint_k_knn newNode;
      newNode.qpoint_ptr = c;
      newNode.k = k;
      
      cache.push_back(newNode);
      cachePtr = cache.end();//shouldn't be necessary to do it each time but in fact it is (iterators shouldn't be affected by inserts but  http://stackoverflow.com/questions/6230350/keeping-stdlist-iterators-valid-through-insertion)
      
      res = &(cache.back().res);
      
      knn(Pair(c,dummy), std::back_inserter(*res));
      
      
      
    }else{
      // //if cachePtr is pointing to end: i need to set it to the first element (training has just finished or a complete round of cache use was done)
      if(cachePtr==cache.end() ){ 
         cachePtr=cache.begin();
      }
      
      if((*c!=*(cachePtr->qpoint_ptr))|| (k!=cachePtr->k)){
        std::cerr<<"error: bad cache. exit."<<endl;
        exit(1);
      }
      
      //"return" the res element pointed by cachePtr
      res=&(cachePtr->res);
      
      cachePtr++;//set it for the next query
      
      
    }

    //finally count labels of each type// assume counts is of proper size.
    for(typename std::vector<Pair>::iterator i=res->begin();i!=res->end();i++)
      counts[*(i->second)]++;
  }
  
  
  template <class FT>
  FT predict1_without_querysample (const Point_d & c, const Sym_type & x,  size_type k, Sym_type alphaCard){

    CountVec counts(alphaCard);
    
    knn.set_number_of_neighbors(k+1);//x is going to come in the query, I need to remove it
    std::vector<Pair> res;
    Sym_type* dummy=0;//query point's label doesn't matter
   
    //query
    knn(Pair(&c,dummy), std::back_inserter(res));
    

    //finally count labels of each type
    // assume counts is of proper size.
    bool removed=false;
    for(typename std::vector<Pair>::iterator i=res.begin();i!=res.end();i++){
      //cout<<*(i->first)<< "-------" << c<<endl;
      if( (*(i->first)==c)&& (*(i->second)==x) && ! removed){      //remove the query sample (only once: might be repeated)
          removed=true;
        //cout<< "removed" << endl;
      }else
        counts[*(i->second)]++;
      }
    return MLEstimator<FT>( counts , 1);
    
  }

  
  std::string toString(){
    std::stringstream ss;
    ss<<"use_cache="<<use_cache<<" "<<knnParams;
    return ss.str();
  }
};

//template<class Count_Vec, class KNN> 
//bool LabeledKNN<Count_Vec, KNN>::use_cache = false;

template<class Count_Vec, class KNN> 
std::string LabeledKNN<Count_Vec, KNN>::knnParams;


#endif