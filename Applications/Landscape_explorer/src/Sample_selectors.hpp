#include "BLN_cfortran/MC_toolbox.hpp"
#include "BLN_cfortran/BLN_toolbox.hpp"
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
//#include <BLN_sample_generator.hpp>




template <class ExplorerTraits>
class Sample_selector_for_RRT{

  typedef typename ExplorerTraits::NNQuery                   NN_query;
  typedef typename ExplorerTraits::SampleGenerator           Sample_generator;
  typedef typename ExplorerTraits::SampleRep                 Sample_rep; 

  typedef double                                            NT;
             

protected: 

  Sample_generator& m_sample_gen;
  //the query for nearest neighbour
  NN_query&  m_nn_query;
  //delta displace parameter
  NT m_delta_displace;
  

public:

  
  ~Sample_selector(Sample_generator& sample_gen)
  {
  }

  inline Sample_rep operator(){
  }


};
template <class ExplorerTraits, class SampleGenerator>
class Sample_selector_for_Stratified_RRT{

  typedef typename ExplorerTraits::NNQuery                   NN_query;
  typedef typename ExplorerTraits::SampleGenerator           Sample_generator;
  typedef typename ExplorerTraits::SampleRep                 Sample_rep; 
             
  typedef double                                            NT;

  enum Bucket{"P","Q"}

protected: 
  //an instance of sample generator: provides the next random sample and the
  Sample_generator& m_sample_gen;
  //the query representing the bucket of point that are on the "outskirts"
  NN_query&  m_nn_query_P;
  //query representing the bucket of points that are local minima
  NN_query&  m_nn_query_Q;
  //delta displace parameter used to displace points in P
  NT m_delta_displace_P;
  //delta displace parameter used to displace points in Q
  NT m_delta_displace_Q;
  //the current bucket of point from which we select : P or Q
  Bucket bucket;
  
  


public:

  
  ~Sample_generator()
  {
  }

  inline void update(Sample_rep* p){
    m_nn_query.add_point(p);
    q = sample_generator.quench(p)
     
  }

  inline Sample_rep operator(){
  }
};

template <class ExplorerTraits>
class Sample_selector_for_BH{

  typedef typename ExplorerTraits::SampleGenerator           Sample_generator;
  typedef typename ExplorerTraits::SampleRep                 Sample_rep; 
             
  typedef double                                            NT;

protected: 

  


public:

  
  ~Sample_generator()
  {
  }

  inline void update(Sample_rep*){
  }

  inline Sample_rep operator(){

    if (bucket == Bucket::P) 
  }
};
