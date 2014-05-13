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


template <class RRTGraphTraits, class HeightEvaluator, class Quencher>
class T_Stratified_TRRT_tree{

  // Types used in the sequel
public:

  typedef T_TRRT_tree<RRTGraphTraits>                                TRRT_tree;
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

  std::map<double, unsigned int> m_energy_thresholds; 

protected:
  

public:

  inline T_Stratified_TRRT_tree(void)
  {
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
  }

  inline NT get_energy(EL_sample& p){
    if (p.has_energy()) return p.get_energy();
    else return m_eval_h(p);
  }
  template<class SampleSelector, class SampleExtender, class StopCriterion>
  inline void update_params(SampleSelector& select, SampleExtender& extend, StopCriterion& stop, bool quench_ok){

    std::cout << "current layer for update params: " << m_current_layer << std::endl;
    //update the selector of the current_layer
    if (m_current_layer == 0){
      unsigned last = m_trees[0].nb_of_samples() - 1;
      unsigned before_last = last - 1;
      select.update(m_trees[0].get_sample(last), m_trees[0].get_sample(before_last));
    }
    else{
      unsigned last_quenched = m_trees[0].nb_of_samples() - 1;
      unsigned last = m_trees[m_current_layer].nb_of_samples() - 1;

      select.update(m_trees[0].get_sample(last_quenched),  m_trees[m_current_layer].get_sample(last));	
    }

    std::cout << "update extend" << std::endl;
    extend.update(select[m_current_layer].get_delta());

    std::cout << "update stop" << std::endl;
    stop.update();
  }

  inline bool init(){
    return (m_trees[1].nb_of_samples() == 0);
  }

  template<class SampleSelector, class SampleExtender, class StopCriterion>
  inline void record_samples_and_update_params(EL_sample& p, EL_sample& q, SampleSelector& select, SampleExtender& extend, StopCriterion& stop){


    if (init()){
      unsigned layer_p = record_sample(p);
    }
    
    unsigned layer_q = record_sample(q);
    select.update_query(q, layer_q);
     
      
    std::pair<unsigned, std::pair<bool, EL_sample> > q_quenched_with_info = record_quenched_sample(p);

    bool quench_ok =  q_quenched_with_info.second.first;
    if (quench_ok) select.update_query(q_quenched_with_info.second.second, q_quenched_with_info.first);

    m_current_layer = layer_q + 1;
    
    select.update_layer(m_current_layer);

    std::cout << "update extend" << std::endl;
    extend.update(select[m_current_layer].get_delta());

     std::cout << "update stop" << std::endl;
     stop.update();
  }


  inline std::pair<unsigned int,  std::pair<bool, EL_sample> > record_quenched_sample(EL_sample& p){

    unsigned layer ;

    std::cout << "about to quench"<< std::endl;

    std::pair<bool, EL_sample> p_quenched = quench(p);

    if (p_quenched.first){

      std::cout << "quenched"<< std::endl;

      double energy = get_energy(p_quenched.second);

      p_quenched.second.set_energy(energy);

      layer = record_sample(p_quenched.second);
    }

    return std::make_pair(layer, p_quenched);
  }
  inline unsigned record_sample(EL_sample& p){
    unsigned layer;
    std::map<double, unsigned int>::iterator it = m_energy_thresholds.lower_bound(p.get_energy());

    if (it == m_energy_thresholds.begin()){
      layer = 0;
      m_trees[0].record_sample(p);
    }
    else{
	it--;
	layer =  it->second;
	m_trees[it->second].record_sample(p);
    }  
      return layer;
      
  }
  inline bool record(EL_sample& p, EL_sample& q, unsigned layer){
      
    m_trees[layer].record(p, q);
    return record_quenched_sample(q);
  }
  

  
  template <class OutputArchive>
  inline void dump_xml(OutputArchive& ar)
  {
    
    for (unsigned i = 0; i < m_trees.size(); i++)
      for (unsigned j = 0; j < m_trees[i].nb_of_samples(); j++)
	ar.store_data(m_trees[i].get_sample(j));
    
    ar << boost::serialization::make_nvp("tree_sampler",  *this);
    
  
}



};
#endif
