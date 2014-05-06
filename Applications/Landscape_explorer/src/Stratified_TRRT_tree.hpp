#ifndef _STRATIFIED_TRRT_TREE_HPP_
#define _STRATIFIED_TRRT_TREE_HPP_

#include<boost/graph/adjacency_list.hpp>
#include<boost/graph/subgraph.hpp>
#include <boost/progress.hpp>
#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>
#include <boost/graph/adj_list_serialize.hpp>
#include "TRRT_tree.hpp"


template <class RRTGraphTraits, class HeightEvaluator>
class T_Stratified_TRRT_tree{

  // Types used in the sequel
public:

  typedef T_TRRT_tree<RRTGraphTraits>                                TRRT_tree;
  typedef typename RRTGraphTraits::Sample_rep                      Sample_rep;
  typedef typename RRTGraphTraits::Vertex                          Vertex;
  typedef typename RRTGraphTraits::Tree                            Tree;

  typedef typename RRTGraphTraits::Edge                            Edge;


public:

  std::vector<TRRT_tree> m_trees;             // trees grown

  unsigned int m_current_layer;

  unsigned int m_nb_layers;

  Height_evaluator m_eval_h;

protected:
  

public:

  inline T_Stratified_TRRT_tree(void)
  {
    m_current_layer = 1;
    m_nb_layers = 2;
    m_trees.reserve(m_nb_layers);
    m_trees.resize(m_nb_layers);
  }
  inline ~T_Stratified_TRRT_tree(void)
  {
  }
  friend class access;
  template <class Archive>
  inline void serialize(Archive& ar, unsigned version)
  {
    ar & boost::serialization::make_nvp("trees", m_trees);
  }
  template<class SampleSelector, class SampleExtender, class StopCriterion>
  inline void update_params(SampleSelector& select, SampleExtender& extend, StopCriterion& stop){

    //update the selector of the current_layer
    if (m_current_layer == 0){
      unsigned last = m_trees[0].nb_of_samples();
	select.update(m_trees[0].get_sample(last), m_trees[0].get_sample(last-1));
    }
    else{
      unsigned last_quenched = m_trees[0].nb_of_samples();
      unsigned last = m_trees[m_current_layer].nb_of_samples();

      select.update(m_trees[0].get_sample(last_quenched),  m_trees[m_current_layer].get_sample(last));
    }

    extend.update(select[m_current_layer].get_delta());

    stop.update();
  }

  inline void record_quenched_sample(Sample_rep& p){
    // q = extender.quench(p);
    m_trees[0].record_sample(p);
  }
  inline void record(Sample_rep& p, Sample_rep& q){
    
    m_trees[m_current_layer].record(p, q);
    record_quenched_sample(q);
    
    
  }

};
#endif
