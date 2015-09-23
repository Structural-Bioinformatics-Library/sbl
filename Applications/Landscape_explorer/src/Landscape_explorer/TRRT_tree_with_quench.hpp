
#ifndef _TRRT_TREE_WITH_QUENCH_HPP_
#define _TRRT_TREE_WITH_QUENCH_HPP_

#include<boost/graph/adjacency_list.hpp>
#include<boost/graph/subgraph.hpp>
#include <boost/graph/connected_components.hpp>
#include <boost/progress.hpp>
#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>
#include <boost/graph/adj_list_serialize.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include "TRRT_tree.hpp"
#include <limits>



template <class RRTGraphTraits, class HeightEvaluator, class Quencher>
class T_TRRT_tree_with_quench{

  // Types used in the sequel
public:

  typedef T_TRRT_tree<RRTGraphTraits, HeightEvaluator>             TRRT_tree;
  typedef typename RRTGraphTraits::EL_sample                      EL_sample;
  typedef typename RRTGraphTraits::Vertex                          Vertex;
  typedef typename RRTGraphTraits::Tree                            Tree;
  typedef typename RRTGraphTraits::Vertex_iterator                 Vertex_iterator;

  typedef typename RRTGraphTraits::Edge                            Edge;
  typedef HeightEvaluator                                 Height_evaluator;

  struct Energy_cmp{
  public:
    bool operator()(EL_sample s, EL_sample t){
      return SBL::Models::get_sample(s).get_height() - SBL::Models::get_sample(s).get_delta_height_threshold() >

	SBL::Models::get_sample(t).get_height() ;
      
    }
  };
  typedef std::set<EL_sample, Energy_cmp>                 EL_sample_set_with_energy_cmp;
  typedef typename HeightEvaluator::FT                    FT;

public:

  Tree tree;             // tree grown

  unsigned m_nb_quench_fails;

  Height_evaluator m_eval_h;
  
  bool m_multi_tree;

  Quencher quench;

  unsigned m_failed_quenches;

  unsigned m_redundant_quenches;

  EL_sample_set_with_energy_cmp m_ref_minima;

  EL_sample_set_with_energy_cmp m_quenched_samples;

  unsigned m_nb_fails_exploration;
  
  bool          m_verbose;

  std::ostream* m_log;

  std::string   m_prefix;

  std::ofstream* m_samples_file;

  std::ofstream* m_quenches_file;

protected:
  

public:
  inline T_TRRT_tree_with_quench(void):m_nb_quench_fails(0), m_multi_tree(false),m_nb_fails_exploration(0), m_samples_file(NULL), m_quenches_file(NULL), m_prefix("trrt_with_quench_")
  {
    m_failed_quenches = 0;
    m_redundant_quenches = 0 ;
  }
  inline ~T_TRRT_tree_with_quench(void)
  {
    for (Vertex_iterator it = boost::vertices(tree).first; it != boost::vertices(tree).second; it++)
      {
	SBL::Models::delete_sample(tree[*it].sample);
      }
    tree.clear();
    if(m_samples_file != NULL)
      delete m_samples_file;
    if(m_quenches_file != NULL)
      delete m_quenches_file;
  }

  inline void set_log(unsigned verbose, std::ostream& log){m_verbose = verbose; m_log = &log;}

  inline void set_prefix(const std::string& prefix){m_prefix = prefix;}

  friend class access;
  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("tree", tree);
 
  }

  inline int nb_cc(){
    std::vector<int> component(num_vertices(tree));
    int num = connected_components(tree, &component[0]);
    return num;
  }

  inline bool init(){
    return boost::num_vertices(tree) == 0;
  }
  

  inline void set_energy(EL_sample& p){
    if(!SBL::Models::get_sample(p).has_height())
      SBL::Models::get_sample(p).set_height(this->m_eval_h(SBL::Models::get_sample(p)));
    assert(SBL::Models::get_sample(p).has_height());
  }
  inline const FT& get_energy(EL_sample& p){
    this->set_energy(p);
    return SBL::Models::get_sample(p).get_height();
  }
  // inline bool record_samples_and_update_params(EL_sample& p, EL_sample& q){
  //   Vertex u,v;
  //   //if first node add p to the tree as well
  //   if (init()){
  //     u = boost::add_vertex(tree);
  //     p.set_secondary_index(u);
  //     tree[u].sample = p;
  //   }

  //   //add the q node in the tree
  //   v = boost::add_vertex(tree);
  //   // (*this->m_log) << "nb recorded samples: " << boost::num_vertices(tree) << std::endl;
  //   q.set_secondary_index(v);
  //   tree[v].sample = q;
	
  //   //  add the edge
  //   u = p.get_secondary_index();
  //   Edge e = boost::add_edge(v,u, tree).first;

  //   // add the delta energy weight to the edge
  //   if(tree[v].sample.get_height() > tree[u].sample.get_height())
  //     tree[e].delta_energy = tree[v].sample.get_height() - tree[u].sample.get_height();
  //   else
  //     tree[e].delta_energy = tree[u].sample.get_height() - tree[v].sample.get_height(); 

  //   return true;
  // }

   
  inline bool record(EL_sample& p, EL_sample& q){
    Vertex u,v;
    //if first node add p to the tree as well
    if (init()){
      u = record_sample(p);
    }

    //add the q node in the tree
    v = record_sample(q);
	
    //add the edge
    u = SBL::Models::get_sample(p).get_secondary_index();
    Edge e = boost::add_edge(v,u, tree).first;

    // add the delta energy weight to the edge
    if(get_energy(tree[v].sample) > get_energy(tree[u].sample))
      tree[e].delta_energy = get_energy(tree[v].sample) - get_energy(tree[u].sample);
    else
      tree[e].delta_energy = get_energy(tree[u].sample) - get_energy(tree[v].sample); 

    return true;
  }
  template < class SampleSelector, class SampleExtender,class AcceptTest, class StopCriterion>
  inline bool record_samples_and_update_params(EL_sample& p, EL_sample& q, SampleSelector& select, AcceptTest& accept, SampleExtender& extend, StopCriterion& stop){
    //if already added sample then return 
    if(select.is_existing(q)){
      //  (*this->m_log)<<"exists already "<<std::endl;
      return false;

      
    }
    //if the point p hasnt been added to the tree than add it now
    if (!SBL::Models::get_sample(p).has_secondary_index())  record_sample(p);

    Vertex u,v;
    //if first node add p to the tree as well
    if (init() && !select.is_existing(p)){
      // u = record_sample(p);
      select.update_query(p);

    }

    //add the q node in the tree
    v = record_sample(q);
	
    //add the edge
    u = SBL::Models::get_sample(p).get_secondary_index();
    Edge e = boost::add_edge(v,u, tree).first;


    //check if p might connect two trees
    bool dist_ok = true;
    EL_sample nn = select.get_nearest_neighbour(q, dist_ok);

    Vertex t =  SBL::Models::get_sample(nn).get_secondary_index();

    if (t != u){
      Edge e = boost::add_edge(v,t, tree).first;
      //  (*this->m_log)<<"Merging trees"<<std::endl;
      if (m_multi_tree){
	int nb_ccs = nb_cc();
	//	(*this->m_log)<<"Merging trees; nb cc: "<<nb_ccs<<std::endl;
	if (nb_ccs == 1 && m_multi_tree) stop.force_stop();
	

      }

    }

    //update the selector
    select.update_query(q);

    // add the delta energy weight to the edge
    if(get_energy(tree[v].sample) > get_energy(tree[u].sample))
      tree[e].delta_energy = get_energy(tree[v].sample) - get_energy(tree[u].sample);
    else
      tree[e].delta_energy = get_energy(tree[u].sample) - get_energy(tree[v].sample); 

    unsigned nb_fails_refinement = 100;
    unsigned nb_fails_exploration = 10;
    stop.update(*this);

    if (m_nb_fails_exploration != 0){
      if ( m_nb_fails_exploration < 300) m_nb_fails_exploration++;
      //      else accept.update(nb_fails_exploration);
      
    } 

    //this variable was not declared: what to do ????
    assert(false);
    bool check_point_reached = false;
    if (check_point_reached) {
      //accept.update(nb_fails_refinement);
      m_nb_fails_exploration++;
    }
    return true;
  }
 

  void insert_quenched_sample(EL_sample& p){
    unsigned n = this->m_quenched_samples.size();
    this->m_quenched_samples.insert(p);
    if(n == this->m_quenched_samples.size())
      return;

    if(m_quenches_file == NULL)
      m_quenches_file = new std::ofstream((m_prefix + "_minima.txt").c_str());
    (*m_quenches_file) << SBL::Models::get_sample(p);
  }
  bool check_quenched_sample(EL_sample& p){

    unsigned layer ;


    std::pair<bool, EL_sample> p_quenched = quench(p);
    
    if (p_quenched.first ){
      // (*this->m_log)<<"Minimized sample of energy "<< SBL::Models::get_sample(p).get_height() << std::endl;
      this->set_energy(p_quenched.second);
      this->insert_quenched_sample(p_quenched.second);
      typename EL_sample_set_with_energy_cmp::iterator it = m_ref_minima.find(p_quenched.second);
      if (it != m_ref_minima.end())
	{
	  m_ref_minima.erase(it);
	  return true;
	}
    }
   
      else{
      p_quenched.first = false;
      m_failed_quenches++;
    }
    return false;
	 
 }

  unsigned get_number_of_check_points(void)const
  { 
    return m_ref_minima.size();
  }
  template<class InputIterator>
  void set_check_points(InputIterator begin, InputIterator end){
    InputIterator it = begin;
    for (; it!= end; it++){
      this->set_energy(*it);
      m_ref_minima.insert(*it);
    }
    // (*this->m_log) <<  "reference minima recorded: " << m_ref_minima.size() << std::endl;
 }
    inline Vertex record_sample(EL_sample& p){
      Vertex u;
      u = boost::add_vertex(tree);
      SBL::Models::get_sample(p).set_secondary_index(u);
      tree[u].sample = p;

      if(m_samples_file == NULL)
	m_samples_file = new std::ofstream((m_prefix + "_samples.txt").c_str());
      (*m_samples_file) << SBL::Models::get_sample(p);

      //   (*this->m_log) << "nb recorded samples in record_sample: " << boost::num_vertices(tree) << std::endl;

      check_quenched_sample(p);
      return u;
      
    }

  inline EL_sample& get_sample(unsigned i){
    assert(i < nb_of_samples());
    return tree[i].sample;

    }
  inline EL_sample& get_last_sample(void){
    assert(nb_of_samples() > 0);
    return tree[nb_of_samples() - 1].sample;

    }
  inline unsigned number_of_samples(void)const{

    return boost::num_vertices(tree);

    }
  inline unsigned nb_of_samples(void){

    return boost::num_vertices(tree);
    }

  template <class OutputArchive>
  inline void dump_xml(OutputArchive& ar)
  {    
    ar << boost::serialization::make_nvp("tree_sampler",  *this);
    
  }

  
  inline void dump_mins(std::ostream& out)
  {
    for(typename EL_sample_set_with_energy_cmp::const_iterator it = this->m_quenched_samples.begin(); it != this->m_quenched_samples.end(); it++)
      out << SBL::Models::get_sample(*it).get_point() << std::endl;
  }

};
#endif
