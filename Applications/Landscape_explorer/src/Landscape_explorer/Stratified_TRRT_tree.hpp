#ifndef _STRATIFIED_TRRT_TREE_HPP_
#define _STRATIFIED_TRRT_TREE_HPP_

#include<boost/graph/adjacency_list.hpp>
#include<boost/graph/subgraph.hpp>
#include <boost/progress.hpp>
#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>
#include <boost/graph/adj_list_serialize.hpp>
#include "TRRT_tree_with_quench.hpp"
#include <limits>
#include <SBL/Models/Sample_manipulators.hpp>

#include <CGAL/Timer.h> 


template <class RRTGraphTraits, class HeightEvaluator, class Quencher>
class T_Stratified_TRRT_tree{

  // Types used in the sequel
public:

  typedef T_TRRT_tree_with_quench<RRTGraphTraits, HeightEvaluator, Quencher>                                TRRT_tree;
  typedef typename RRTGraphTraits::EL_sample                      EL_sample;
  typedef typename RRTGraphTraits::Vertex                          Vertex;
  typedef typename RRTGraphTraits::Tree                            Tree;

  typedef typename RRTGraphTraits::Edge                            Edge;
  typedef HeightEvaluator                                 Height_evaluator;

  typedef typename HeightEvaluator::FT                    FT;

public:

  std::vector<TRRT_tree*> m_trees;             // trees grown

  std::vector<bool>     m_is_initialized;

  EL_sample             m_last_sample;

  unsigned int m_current_layer;

  unsigned int m_nb_layers;

  Height_evaluator m_eval_h;
  
  Quencher quench;

  CGAL::Timer m_timer;

  unsigned m_failed_quenches;

  unsigned m_redundant_quenches;

  unsigned m_change_layer_after_n_samples;

  //number of times the layer changed
  unsigned m_change_layer_count;


  std::map<FT, unsigned int> m_energy_thresholds; 

  bool m_verbose;

  std::ostream* m_log;

protected:
  

public:

  inline T_Stratified_TRRT_tree(void)
  {
    //m_change_layer_after_n_samples = 100;
    m_change_layer_after_n_samples = 10;
    m_change_layer_count = 0;
    m_failed_quenches = 0;
    m_redundant_quenches = 0 ;

    m_current_layer = 1;
    m_nb_layers = 2;
    m_trees.reserve(m_nb_layers);
    m_trees.resize(m_nb_layers);
    for(unsigned i = 0; i < m_trees.size(); i++)
      m_trees[i] = new TRRT_tree();
    m_is_initialized.reserve(m_nb_layers);
    m_is_initialized.resize(m_nb_layers, false);
    FT thresh_mins = 0.0;
    m_energy_thresholds.insert(std::make_pair(thresh_mins, 0)) ;
    m_energy_thresholds.insert(std::make_pair(std::numeric_limits<double>::max( ), 1)) ;

    m_timer.reset();
  }
  inline ~T_Stratified_TRRT_tree(void)
  {
    for(unsigned i = 0; i < m_trees.size(); i++)
      {
	delete m_trees[i];
      }
    m_trees.clear();
  }
  friend class access;
  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("trees", m_trees);
    ar & boost::serialization::make_nvp("failed_quenches", m_failed_quenches);
    ar & boost::serialization::make_nvp("redundant_quenches", m_redundant_quenches);
    double time = m_timer.time();
    ar & boost::serialization::make_nvp("quenched_time", time);


  }

  inline void set_log(unsigned verbose, std::ostream& log)
  {
    m_verbose = verbose;
    m_log = &log;
    for(unsigned i = 0; i < m_trees.size(); i++)
      m_trees[i]->set_log(verbose, log);
  }

  inline void set_prefix(const std::string& prefix)
  {
    m_trees[0]->set_prefix(prefix + "_lower_");
    m_trees[1]->set_prefix(prefix + "_upper_");
  }

  inline unsigned number_of_samples(void)const
  {
    unsigned n = 0;
    for(unsigned i = 0; i < m_trees.size(); i++)
      n += m_trees[i]->number_of_samples();
    return n;
  }

  inline void set_energy(EL_sample& p){
    if(!SBL::Models::get_sample(p).has_height())
      SBL::Models::get_sample(p).set_height(m_eval_h(SBL::Models::get_sample(p)));
    assert(SBL::Models::get_sample(p).has_height());
  }
  inline const FT& get_energy(EL_sample& p){
    this->set_energy(p);
    return SBL::Models::get_sample(p).get_height();
  }
  // template<class SampleSelector, class SampleExtender, class AcceptTest, class StopCriterion>
  // inline void update_params(SampleSelector& select, SampleExtender& extend, AcceptTest& accept, StopCriterion& stop){
  //   unsigned l = change_layer();
    
  //   select.update_layer(l);
  //   accept.update(l);
    

  //   // (*this->m_log) << "update extend" << std::endl;

  //   extend.update(select[l].get_delta());

  //   // (*this->m_log) << "update stop" << std::endl;
    
  //   stop.update(this->number_of_samples());
    
  // }

  inline bool init(){
    return (m_trees[1]->nb_of_samples() == 0);
  }
  inline bool init(unsigned nb_layer){
    return (m_trees[nb_layer]->nb_of_samples() == 0);
  }

  inline unsigned change_layer(void){
    if(number_of_samples() > (m_change_layer_count + 1)*m_change_layer_after_n_samples)
      {
	m_change_layer_count++;
	if(m_current_layer + 1 == m_nb_layers)
	  m_current_layer = 0;
	else
	  m_current_layer++;
      }
    return m_current_layer;
  }

  template<class SampleSelector, class SampleExtender, class AcceptTest, class StopCriterion>
  inline bool record_samples_and_update_params(EL_sample& p, EL_sample& q, SampleSelector& select, AcceptTest& accept, SampleExtender& extend, StopCriterion& stop){
    assert(SBL::Models::get_sample(p).has_height());
    assert(SBL::Models::get_sample(q).has_height());

    
    if(select.is_existing(q, get_layer(q)))
      return false;

    // if (init(m_current_layer) && !select.is_existing(p, get_layer(p)))
    //   {
    // 	  this->set_energy(select.get_init_point());

	
    // 	record_sample(p);

    // }

      unsigned layer_q = record_sample(q);

      //(*this->m_log)<<"Layer of q "<< layer_q<<" "<<SBL::Models::get_sample(q).get_point()<<std::endl;
      // (*this->m_log)<<"Layer of q"<< layer_q;
      select.update_query(q, layer_q);
     
      
      std::pair<unsigned, std::pair<bool, EL_sample> > q_quenched_with_info = record_quenched_sample(p, select);
      
    bool quench_ok =  q_quenched_with_info.second.first;
    // if(quench_ok)
    //   (*this->m_log)<<"quenched extended : "<< SBL::Models::get_sample(q_quenched_with_info.second.second) <<std::endl;
    if (quench_ok) 
      select.update_query(q_quenched_with_info.second.second, q_quenched_with_info.first);

    unsigned l_old = m_current_layer;
    unsigned l = change_layer();
    
    if(l_old != l)
      {
	select.update_layer(l);    
	accept.update(l);
	if (init(m_current_layer))
	  {
	    this->set_energy(select[m_current_layer].get_init_point());
	    	    
	    record_sample(select[m_current_layer].get_init_point());
	    
	  }
      }
    // (*this->m_log)<<" current delta: " << select[m_current_layer].get_delta();
    // (*this->m_log)<<" current delta: " <<m_current_layer<<" " << select[m_current_layer].get_delta();

    // (*this->m_log) << "update extend" << std::endl;
    extend.update(select[l].get_delta());
    extend.set_last_generated_sample(select.get_last_generated_sample());

    // (*this->m_log) << "update stop" << std::endl;
    
    stop.update(*this);

    return true;
  }


  template <class SampleSelector>
  inline std::pair<unsigned int,  std::pair<bool, EL_sample> > record_quenched_sample(EL_sample& p, SampleSelector& select){

    unsigned layer ;

    m_timer.start();
    std::pair<bool, EL_sample> p_quenched = quench(p);
    m_timer.stop();
    
    if (p_quenched.first ){
      
      this->set_energy(p_quenched.second);

      if (!select.is_existing(p_quenched.second, get_layer(p_quenched.second))){

	
	layer = record_sample(p_quenched.second);
	assert(layer == get_layer(p_quenched.second));
	m_trees[layer]->insert_quenched_sample(p_quenched.second);
      }
      else 
	{
	  p_quenched.first = false;
	  m_redundant_quenches++;
	}
    }
    else{
      p_quenched.first = false;
      m_failed_quenches++;
    }

    return std::make_pair(layer, p_quenched);
  }
  inline unsigned get_layer(EL_sample& p){
    typename std::map<FT, unsigned int>::iterator 
      it = m_energy_thresholds.lower_bound(get_energy(p));
    if (it == m_energy_thresholds.end())
      return m_energy_thresholds.rbegin()->second;
    else
      return it->second;      
  }
  inline unsigned record_sample(EL_sample& p){
      unsigned layer = get_layer(p);
      m_last_sample = p;
      m_trees[layer]->record_sample(p);
      return layer;
      
  }
  inline EL_sample get_last_sample(void){
    return this->m_last_sample;
    // assert(m_current_layer < m_trees.size());
    // return m_trees[m_current_layer].get_last_sample();
  }
  // inline bool record(EL_sample& p, EL_sample& q, unsigned layer){
      
  //   m_trees[layer].record(p, q);
  //   return record_quenched_sample(q);
  // }
  

  
  template <class OutputArchive>
  inline void dump_xml(OutputArchive& ar)
  {    
    ar << boost::serialization::make_nvp("tree_sampler",  *this);
  }

  
  inline void dump_mins(std::ostream& out)
  {
    m_trees[0]->dump_mins(out);
    m_trees[1]->dump_mins(out);

  }



};
#endif
