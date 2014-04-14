#ifndef _LABELEDKNN_H_
#define _LABELEDKNN_H_
#include <boost/concept_check.hpp>




//KNN must be instantiated with pairs (Point_d*,Sym_type)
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


public:

  static bool use_cache;//use_cache=false: means cache not filled yet
  
   
  
  LabeledKNN(KNN & _knn):knn(_knn){
    cachePtr = cache.end();//insert will be equiv to push_back
    knn.set_query_type(KNN::ANN_BY_K);
  }
  
  ///be careful: pointers to Point_d are inserted
  void insert(const Sym_type * x, const Point_d* c){
    if(!use_cache)//else: already trained, nothing to insert
      knn.insert(Pair(c,x));
  }
  
  void get_knn_counts(CountVec & counts, const Point_d* c, size_type k){
    knn.set_number_of_neighbors(k);

    //instead of using a local variable, use the res structure in cache
    std::vector<Pair> * res;
    
    if(!use_cache){ //==we are training it
      Sym_type* dummy=0;//query point's label doesn't matter
      
      //create new element in the list with cachePtr
      qpoint_k_knn newNode;
      newNode.qpoint_ptr = c;
      newNode.k = k;
      
      cacheIterator newItem = cache.insert(cachePtr,newNode);//equiv to pushback
      
      res = &(cachePtr->res);
      
      knn(Pair(c,dummy), std::back_inserter(*res));
      
      
      
    }else{
      //if cachePtr is pointing to end: i need to set it to the first element (training has just finished)
      if(cachePtr==cache.end())
        cachePtr=cache.begin();
      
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
  
};

template<class Count_Vec, class KNN> 
bool LabeledKNN<Count_Vec, KNN>::use_cache = true;

#endif