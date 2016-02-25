
#ifndef _BASIN_HOPPING_POOL_HPP_
#define _BASIN_HOPPING_POOL_HPP_

#include<boost/graph/adjacency_list.hpp>
#include<boost/graph/subgraph.hpp>
#include <boost/progress.hpp>
#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>
#include <boost/graph/adj_list_serialize.hpp>
#include <limits>
#include <SBL/Models/Sample_manipulators.hpp>

template <class ELSample, class NumberType = double>
class T_BHGraphTraits{

public:
  typedef ELSample                      EL_sample;
  typedef NumberType                    FT;

  struct VertexProperties{                                
    EL_sample sample;

    inline VertexProperties(){}
    
    inline VertexProperties(const VertexProperties& vp):sample(vp.sample){}
      
  public:

    friend class access;
    template<class Archive> 
    inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("sample", sample);
    }

  };

  // Adding a supplemental index for graph boost library
  struct Edge_property{
    FT delta_energy;
    inline Edge_property():delta_energy(0){}
    inline Edge_property(const Edge_property& ep):
      delta_energy(ep.delta_energy)
    {}

    friend class access;
    template<class Archive> 
    inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("delta_energy", delta_energy);
    }
  };
  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, VertexProperties, Edge_property>   Graph;
  
  typedef boost::graph_traits<Graph>                                                                             Traits;

  typedef typename Traits::vertex_descriptor                                                                     Vertex;
  typedef typename Traits::edge_descriptor                                                                       Edge;
  typedef typename Traits::vertex_iterator                                                                       Vertex_iterator;
  typedef typename Traits::edge_iterator                                                                         Edge_iterator;
  typedef typename Traits::adjacency_iterator                                                                    Adjacency_iterator;
   
};


template <class BHGraphTraits, class HeightEvaluator, class Quencher>
class T_Basin_hopping_pool{

  // Types used in the sequel
public:

  typedef typename BHGraphTraits::EL_sample                      EL_sample;
  typedef typename BHGraphTraits::Vertex                          Vertex;
  typedef typename BHGraphTraits::Vertex_iterator                 Vertex_iterator;
  typedef typename BHGraphTraits::Graph                           Basin_hopping_graph;

  typedef typename BHGraphTraits::Edge                            Edge;
  typedef HeightEvaluator                                 Height_evaluator;

  typedef typename HeightEvaluator::FT                     FT;

  struct Energy_cmp{
  public:
    bool operator()(EL_sample s, EL_sample t){
      return SBL::Models::get_sample(s).get_energy() - SBL::Models::get_sample(s).get_delta_height_threshold() >

	SBL::Models::get_sample(t).get_energy() ;
      
    }
  };



public:

  Basin_hopping_graph m_minima_graph ;         //the graph of minima

  Height_evaluator m_eval_h;
  
  Quencher quench;

  bool m_verbose;

  std::ostream* m_log;

  std::string   m_prefix;

  std::ofstream* m_minima_file;

protected:
  

public:

  inline T_Basin_hopping_pool(void) : m_minima_file(NULL), m_prefix("bh_")
  {
  }
  inline ~T_Basin_hopping_pool(void)
  {
    for (Vertex_iterator it = boost::vertices(m_minima_graph).first; it != boost::vertices(m_minima_graph).second; it++)
      SBL::Models::delete_sample(m_minima_graph[*it].sample);
    if(m_minima_file != NULL)
      delete m_minima_file;
  }

  inline void set_log(unsigned verbose, std::ostream& log){m_verbose = verbose; m_log = &log;}

  inline void set_prefix(const std::string& prefix){m_prefix = prefix;}

  friend class access;
  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("minima_graph", m_minima_graph);

  }
  inline unsigned nb_of_samples()const
  {
    return boost::num_vertices(m_minima_graph);
  }
  inline unsigned number_of_samples(void)const
  {
    return boost::num_vertices(m_minima_graph);    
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

  template<class SampleSelector, class SampleExtender, class AcceptTest, class StopCriterion>
  inline void update_params(SampleSelector& select, SampleExtender& extend, AcceptTest& accept, StopCriterion& stop){
    
    accept.update();

    

    (*this->m_log) << "update extend" << select.get_delta()<< std::endl;

    extend.update(select.get_delta());

    // (*this->m_log) << "update stop" << std::endl;
    
    stop.update(nb_of_samples());
    
  }

  inline bool init(){
    return (nb_of_samples() == 0);
  }
  template < class SampleSelector, class SampleExtender,class AcceptTest, class StopCriterion>
  inline bool record_samples_and_update_params(EL_sample& p, EL_sample& q, SampleSelector& select, AcceptTest& accept, SampleExtender& extend, StopCriterion& stop){
 
    if(select.is_existing(q))
      return false; 

    // (*this->m_log)<<"recording sample with energy : "<<get_energy(p) << " " << get_energy(q)<<std::endl;
    Vertex u,v;
    //if first node add p to the minima graph as well
    if (SBL::Models::get_sample(p).get_secondary_index() < 0){
      assert(SBL::Models::get_sample(p).get_index() == 0);
      u = record_sample(p);
    }
    assert(select.is_existing(p));
    assert(SBL::Models::get_sample(p).get_index() != 0 || SBL::Models::get_sample(p).get_secondary_index() >= 0);

    //add the q node in the minima graph
    v = record_sample(q);
	
    //add the edge
    assert(SBL::Models::get_sample(p).get_secondary_index() >= 0);
    u = SBL::Models::get_sample(p).get_secondary_index();
    Edge e = boost::add_edge(v,u, m_minima_graph).first;

    // add the delta energy weight to the edge
    if(get_energy(m_minima_graph[v].sample) > get_energy(m_minima_graph[u].sample))
      m_minima_graph[e].delta_energy = get_energy(m_minima_graph[v].sample) - get_energy(m_minima_graph[u].sample);
    else
      m_minima_graph[e].delta_energy = get_energy(m_minima_graph[u].sample) - get_energy(m_minima_graph[v].sample); 
    
    select.update(q);
    //AR temporary function call for hybrid testing
    reset_params(select, accept, extend);
    stop.update(*this);
    

    return true;
  }
  template < class SampleSelector, class SampleExtender,class AcceptTest>
  inline void reset_params(SampleSelector& select, AcceptTest& accept, SampleExtender& extend)
  {  
      accept.reinitialize_parameters(select.is_in_RRT_mode());
      extend.reinitialize_parameters(select.is_in_RRT_mode());

  }
  inline Vertex record_sample(EL_sample& p){
    
    
    Vertex u = boost::add_vertex(m_minima_graph);
    std::cout<<"Setting index: "<<u<<std::endl;
    SBL::Models::get_sample(p).set_secondary_index(u);
      
    if(m_minima_file == NULL)
      m_minima_file = new std::ofstream((m_prefix + "_minima.txt").c_str());
    (*m_minima_file) << SBL::Models::get_sample(p);

    m_minima_graph[u].sample = p;
    return u;
  }
  inline EL_sample& get_sample(Vertex u){
    assert(u < nb_of_samples());
    return m_minima_graph[u].sample;

  }
  inline EL_sample& get_last_sample(void){
    assert(nb_of_samples() > 0);
    return m_minima_graph[nb_of_samples() - 1].sample;

  }
  inline unsigned nb_of_samples(void){

    return boost::num_vertices(m_minima_graph);
  }
  template <class OutputArchive>
  inline void dump_xml(OutputArchive& ar)
  {    
    ar << boost::serialization::make_nvp("landscape_sampler",  *this);
  } 
  
  
  
  inline void dump_mins(std::ostream& out)
  {
    for (Vertex_iterator it = boost::vertices(m_minima_graph).first; it != boost::vertices(m_minima_graph).second; it++)
      out << SBL::Models::get_sample(this->get_sample(*it)).get_point() << std::endl;
  }



};
#endif
