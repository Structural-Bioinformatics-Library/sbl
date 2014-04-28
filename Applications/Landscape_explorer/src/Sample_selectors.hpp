#include "BLN_cfortran/MC_toolbox.hpp"
#include "BLN_cfortran/BLN_toolbox.hpp"
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
//#include <BLN_sample_generator.hpp>

//List of classes

template <class ExplorerTraits> class Sample_selector_for_RRT;
template <class ExplorerTraits> class Sample_selector_for_Stratified_RRT;
template <class ExplorerTraits> class Sample_selector_for_BH;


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

  
  ~Sample_selector_for_RRT(Sample_generator& sample_gen): m_sample_gen(sample_gen)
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

  //the two buckets of points 
  enum Bucket{"P","Q"};

protected: 
  //an instance of sample generator: provides the next random sample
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
  Bucket current_bucket;
  
  


public:

  Sample_selector_for_Stratified_RRT(Sample_generator& sample_gen): m_sample_gen(sample_gen)
  {
  }
  ~Sample_selector_for_Stratified_RRT()
  {
  }

  inline void update(Sample_rep* p, Bucket& bucket){
    switch (bucket)
      {
	//if we are processing point in the "higher" bucket

      case Bucket::P : 
	{
	  m_nn_query_P.insert(p); break;
	}	

	//if we are processing point in the "quenched" bucket

      case Bucket::Q : 
	{	  
	  m_nn_query_Q.insert(p);

	}

      }
  }
  
  inline Sample_rep get_nearest_neighbour(Sample_rep* p_rand, Bucket& bucket, bool dist_ok){
    
    Sample_rep* nn; 
    switch (bucket)
      {
      case Bucket::P : 
	{
	nn = m_nn_query_P(p_rand);
	dist_ok = nn_query_engine.get_distance(p_rand, nn) > m_displace_delta_P; 
	}

      case Bucket::Q : 
	{
	  nn = m_nn_query_Q(p_rand);
	  dist_ok = nn_query_engine.get_distance(p_rand, nn) > m_displace_delta_Q; 
	}

      }
   
    return nn;

  }

  inline Sample_rep operator(){

    bool dist_ok = false;
    Sample_rep p_select;

    //return the nearest neighbour restricted to the current bucket of a random sample only if the distance btw the latter two is superior to the stepsize of the bucket
    while (!dist_ok){

    Sample_rep p_rand = m_sample_gen.get_next_sample();
    p_select = get_nearest_neighbour(p_rand, current_bucket, dist_ok);
    
    }
    return p_select;
  }

};

  //The selector for BH

template <class ExplorerTraits>
class Sample_selector_for_BH{

  typedef typename ExplorerTraits::SampleGenerator           Sample_generator;
  typedef typename ExplorerTraits::SampleRep                 Sample_rep; 
             
  typedef double                                            NT;

protected: 

  Sample_rep* m_last_sample;
  Sample_generator& m_sample_gen;


public:
  
  
  Sample_generator_for_BH():last_sample(NULL)
  {
  }
  ~Sample_generator_for_BH():
  {
    delete last_sample;
  }

  inline void update(Sample_rep* p){
    last_sample = p;
  }

  inline Sample_rep operator(){
    if (last_sample == NULL){
      m_last_sample = m_sample_gen.get_next_random_sample();
    }
    return m_last_sample;
  }
 
};
