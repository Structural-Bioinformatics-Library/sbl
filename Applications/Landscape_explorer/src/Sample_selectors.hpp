#include "BLN_cfortran/MC_toolbox.hpp"
#include "BLN_cfortran/BLN_toolbox.hpp"
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
//#include <BLN_sample_generator.hpp>

//List of classes

template <class Sample_generator, class NN_query> class T_Sample_selector_for_RRT;
template <class Sample_generator, class NN_query> class T_Sample_selector_for_Stratified_RRT;
template <class Sample_generator> class T_Sample_selector_for_BH;



template <class SampleGenerator, class NNQuery>
class T_Sample_selector_for_RRT{

  typedef NNQuery                                           NN_query;
  typedef SampleGenerator                                   Sample_generator;
  typedef typename Sample_generator::Sample_rep        Sample_rep;
  typedef double                                            NT;
  typedef std::pair<Sample_rep, NT>                    Sample_rep_with_energy;

             

protected: 
  
  Sample_generator& m_sample_gen;
  //the query for nearest neighbour
  NN_query*  m_nn_query;
  //delta displace parameter
  NT m_displace_delta;
  

public:

  
  T_Sample_selector_for_RRT()
  {
  }

  ~T_Sample_selector_for_RRT()
  {
  }

  inline void update(Sample_rep& p){
    m_nn_query.insert(p);
  }
  inline void set_query(NN_query& nn_query){
    m_nn_query = nn_query;
  }
  inline void init_query(NN_query& nn_query){
    m_nn_query = new NN_query();
  }
  inline void set_delta(NT delta){
    m_displace_delta = delta;
  }  
  inline NT get_delta(){
    return m_displace_delta;
  }

  inline void set_sample_gen(Sample_generator& sample_gen){
    m_sample_gen = sample_gen;
  }

  inline Sample_rep get_nearest_neighbour(Sample_rep& p_rand, bool dist_ok){
    
    Sample_rep nn; 
    
    nn = m_nn_query(p_rand);
    dist_ok = m_nn_query.get_distance(p_rand, nn) > m_displace_delta; 
   
    return nn;

  }
 

inline Sample_rep operator()(){

  bool dist_ok = false;
  Sample_rep p_select;

  //return the nearest neighbour restricted to the current bucket of a random sample only if the distance btw the latter two is superior to the stepsize of the bucket
  while (!dist_ok){

    Sample_rep_with_energy p_rand = m_sample_gen.get_next_sample();
    p_select = get_nearest_neighbour(p_rand.first, dist_ok);
    
  }
  return p_select;
}



};
template <class SampleGenerator, class NNQuery>
class T_Sample_selector_for_stratified_RRT{
public:
  typedef NNQuery                                           NN_query;
  typedef SampleGenerator                                   Sample_generator;
  typedef typename Sample_generator::Sample_rep        Sample_rep;
  typedef T_Sample_selector_for_RRT<Sample_generator, NN_query>            Sample_selector_for_RRT;
             
  typedef double                                             NT;

protected: 

  std::vector<Sample_selector_for_RRT> m_sample_selectors;

  unsigned int m_current_layer;
  
  unsigned int m_nb_layers;

  Sample_generator m_sample_gen;
  


public:

  T_Sample_selector_for_stratified_RRT()
  { 
    m_current_layer = 0;
    
  }
  ~T_Sample_selector_for_stratified_RRT()
  {
  }

  inline NT get_delta(){
    return m_sample_selectors[m_current_layer].get_delta();
  }
  inline void init_query(){
    for (unsigned i = 0; i < m_sample_selectors.size(); i++)  
      m_sample_selectors[i].init_query();
  }
  inline void set_sample_gen(Sample_generator& sample_gen){
    m_sample_gen = sample_gen;
    for (unsigned i = 0; i < m_sample_selectors.size(); i++) m_sample_selectors[i].set_sample_gen(m_sample_gen);
  }

  inline void update(Sample_rep& p_quenched, Sample_rep& p){
    m_sample_selectors[m_current_layer].update(p);
    m_sample_selectors[0].update(p_quenched);
    if (m_current_layer < m_nb_layers-1) m_current_layer ++;
    else m_current_layer = 0;
  }
  inline Sample_selector_for_RRT& operator[](unsigned i){
    m_sample_selectors[i];
  }

  inline Sample_rep operator()(){

    return m_sample_selectors[m_current_layer]();
  }

};

  //The selector for BH

template <class ExplorerTraits>
class T_Sample_selector_for_BH{

  typedef typename ExplorerTraits::SampleGenerator           Sample_generator;
  typedef typename ExplorerTraits::SampleRep                 Sample_rep; 
             
  typedef double                                            NT;

protected: 

  Sample_rep  m_last_sample;
  Sample_generator& m_sample_gen;
  bool initialized;


public:
  
  
  T_Sample_selector_for_BH()
  {
    initialized = false;
  }
  ~T_Sample_selector_for_BH()
  {
  }

  inline void update(Sample_rep& p){
    m_last_sample = p;
  }

  inline Sample_rep operator()(){
    if (!initialized){
      m_last_sample = m_sample_gen.get_next_sample();
      initialized = true;
    }
    return m_last_sample;
  }
 
};
