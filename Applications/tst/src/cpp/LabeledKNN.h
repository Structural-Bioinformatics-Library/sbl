#ifndef _LABELEDKNN_H_
#define _LABELEDKNN_H_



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


KNN knn;

public:
  
  static bool use_cache;
  
  LabeledKNN(KNN & _knn):knn(_knn){
        knn.set_query_type(KNN::ANN_BY_K);
  }
  
  ///be careful: pointers to Point_d are inserted
  void insert(const Sym_type * x, const Point_d* c){
        knn.insert(Pair(c,x));
  }
  
  void get_knn_counts(CountVec & counts, const Point_d* c, size_type k){
    knn.set_number_of_neighbors(k);
    std::vector<Pair> res;
    Sym_type* dummy=0;//query point's label doesn't matter
    knn(Pair(c,dummy), std::back_inserter(res));
    //finally count labels of each type// assume counts is of proper size.
    for(typename std::vector<Pair>::iterator i=res.begin();i!=res.end();i++)
      counts[*(i->second)]++;
  }
  
};

template<class Count_Vec, class KNN> 
bool LabeledKNN<Count_Vec, KNN>::use_cache = true;

#endif