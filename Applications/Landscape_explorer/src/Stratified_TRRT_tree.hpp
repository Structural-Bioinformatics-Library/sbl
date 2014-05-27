#ifndef _STRATIFIED_TRRT_TREE_HPP_
#define _STRATIFIED_TRRT_TREE_HPP_

#include<boost/graph/adjacency_list.hpp>
#include<boost/graph/subgraph.hpp>
#include <boost/progress.hpp>
#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>
#include <boost/graph/adj_list_serialize.hpp>
#include "TRRT_tree.hpp"
#include <limits>
#include "Energy_landscape_sample.hpp"


template <class RRTGraphTraits, class HeightEvaluator, class Quencher>
class T_Stratified_TRRT_tree{

  // Types used in the sequel
public:

  typedef T_TRRT_tree<RRTGraphTraits, HeightEvaluator, Quencher>                                TRRT_tree;
  typedef typename RRTGraphTraits::EL_sample                      EL_sample;
  typedef typename RRTGraphTraits::Vertex                          Vertex;
  typedef typename RRTGraphTraits::Tree                            Tree;

  typedef typename RRTGraphTraits::Edge                            Edge;
  typedef HeightEvaluator                                 Height_evaluator;

  typedef double                                             NT;

public:

  std::vector<TRRT_tree> m_trees;             // trees grown

  unsigned int m_current_layer;

  unsigned int m_nb_layers;

  Height_evaluator m_eval_h;
  
  Quencher quench;

  unsigned m_failed_quenches;

  unsigned m_redundant_quenches;


  std::map<double, unsigned int> m_energy_thresholds; 

protected:
  

public:

  inline T_Stratified_TRRT_tree(void)
  {
    m_failed_quenches = 0;
    m_redundant_quenches = 0 ;

    m_current_layer = 1;
    m_nb_layers = 2;
    m_trees.reserve(m_nb_layers);
    m_trees.resize(m_nb_layers);
    double thresh_mins = -90.0;
    m_energy_thresholds.insert(std::make_pair(thresh_mins, 0)) ;
    m_energy_thresholds.insert(std::make_pair(std::numeric_limits<double>::max( ), 1)) ;


  }
  inline ~T_Stratified_TRRT_tree(void)
  {
  }
  friend class access;
  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("trees", m_trees);
    ar & boost::serialization::make_nvp("failed_quenches", m_failed_quenches);
    ar & boost::serialization::make_nvp("redundant_quenches", m_redundant_quenches);


  }

  inline unsigned number_of_samples(void)const
  {
    unsigned n = 0;
    for(unsigned i = 0; i < m_trees.size(); i++)
      n += m_trees[i].number_of_samples();
    return n;
  }

  inline void set_energy(EL_sample& p){
    if(!ELSampleConcept::get_sample(p).has_energy())
      ELSampleConcept::get_sample(p).set_energy(m_eval_h(p));
    assert(ELSampleConcept::get_sample(p).has_energy());
  }
  inline const NT& get_energy(EL_sample& p){
    this->set_energy(p);
    return ELSampleConcept::get_sample(p).get_energy();
  }
  template<class SampleSelector, class SampleExtender, class AcceptTest, class StopCriterion>
  inline void update_params(SampleSelector& select, SampleExtender& extend, AcceptTest& accept, StopCriterion& stop){
    if(m_current_layer + 1 == m_nb_layers)
      m_current_layer = 0;
    else
      m_current_layer++;
    
    select.update_layer(m_current_layer);
    accept.update(m_current_layer);
    

    // std::cout << "update extend" << std::endl;

    extend.update(select[m_current_layer].get_delta());

    // std::cout << "update stop" << std::endl;
    
    stop.update(this->number_of_samples());
    
  }

  inline bool init(){
    return (m_trees[1].nb_of_samples() == 0);
  }

  template<class SampleSelector, class SampleExtender, class AcceptTest, class StopCriterion>
  inline bool record_samples_and_update_params(EL_sample& p, EL_sample& q, SampleSelector& select, AcceptTest& accept, SampleExtender& extend, StopCriterion& stop){
    assert(ELSampleConcept::get_sample(p).has_energy());
    assert(ELSampleConcept::get_sample(q).has_energy());

    
    if(select.is_existing(q, get_layer(q)))
      return false;

    if (init() && !select.is_existing(p, get_layer(p)))
      {
      unsigned layer_p = record_sample(p);

      select.update_query(p, m_current_layer);
      // std::cout<<"Layer of p "<< layer_p<<" "<<p.get_energy()<<std::endl;


    }

      unsigned layer_q = record_sample(q);

      //std::cout<<"Layer of q "<< layer_q<<" "<<ELSampleConcept::get_sample(q).get_point()<<std::endl;
      // std::cout<<"Layer of q"<< layer_q;
      select.update_query(q, layer_q);
     
      
      std::pair<unsigned, std::pair<bool, EL_sample> > q_quenched_with_info = record_quenched_sample(p, select);

    bool quench_ok =  q_quenched_with_info.second.first;
    if (quench_ok) 
      select.update_query(q_quenched_with_info.second.second, q_quenched_with_info.first);

    if (m_current_layer + 1 == m_nb_layers)
      m_current_layer = 0;
    else 
      m_current_layer++;
    
    select.update_layer(m_current_layer);
    accept.update(m_current_layer);
    
    // std::cout<<" current delta: " << select[m_current_layer].get_delta();
    // std::cout<<" current delta: " <<m_current_layer<<" " << select[m_current_layer].get_delta();

    // std::cout << "update extend" << std::endl;
    extend.update(select[m_current_layer].get_delta());

    // std::cout << "update stop" << std::endl;
    
    stop.update(this->number_of_samples());

    return true;
  }


  template <class SampleSelector>
  inline std::pair<unsigned int,  std::pair<bool, EL_sample> > record_quenched_sample(EL_sample& p, SampleSelector& select){

    unsigned layer ;


    std::pair<bool, EL_sample> p_quenched = quench(p);
    
    if (p_quenched.first ){

      if (!select.is_existing(p_quenched.second, get_layer(p_quenched.second))){

	this->set_energy(p_quenched.second);
	
	layer = record_sample(p_quenched.second);
	assert(layer == get_layer(p_quenched.second));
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
    typename std::map<double, unsigned int>::iterator 
      it = m_energy_thresholds.lower_bound(get_energy(p));
    if (it == m_energy_thresholds.end())
      return m_energy_thresholds.rbegin()->second;
    else
      return it->second;      
  }
  inline unsigned record_sample(EL_sample& p){
    unsigned layer;
    std::map<double, unsigned int>::iterator it = m_energy_thresholds.lower_bound(get_energy(p));


    // std::cout<<"Recording in layer  "<<it->second<<std::endl;

    // std::cout<<"Energy "<<p.get_energy()<<" " <<it->second<<std::endl;
    if (it == m_energy_thresholds.begin()){
      //std::cout<<"Recording in layer 0 "<<m_trees[0].nb_of_samples()<<std::endl;
      layer = 0;
      m_trees[0].record_sample(p);
    }
    else{
	layer =  it->second;
	//	std::cout<<"Recording in layer 1 "<<m_trees[1].nb_of_samples()<<std::endl;

	m_trees[it->second].record_sample(p);
    }  
      return layer;
      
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

  
  
  template <class OutputArchive>
  inline void dump_mins_to_binary(OutputArchive& ar)
  {    
    m_trees[0].dump_mins_to_binary(ar);
  }



};
#endif
