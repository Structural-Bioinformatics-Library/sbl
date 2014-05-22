#ifndef _TRRT_TREE_HPP_
#define _TRRT_TREE_HPP_

#include<boost/graph/adjacency_list.hpp>
#include<boost/graph/subgraph.hpp>
#include <boost/progress.hpp>
#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>
#include <boost/graph/adj_list_serialize.hpp>

template <class ELSample>
class T_RRTGraphTraits{
public:
  typedef ELSample                      EL_sample;
 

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
    double delta_energy;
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
  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, VertexProperties, Edge_property>   Tree;
  
  typedef boost::graph_traits<Tree>                                                                              Traits;

  typedef typename Traits::vertex_descriptor                                                                     Vertex;
  typedef typename Traits::edge_descriptor                                                                       Edge;
  typedef typename Traits::vertex_iterator                                                                       Vertex_iterator;
  typedef typename Traits::edge_iterator                                                                         Edge_iterator;
  typedef typename Traits::adjacency_iterator                                                                    Adjacency_iterator;
   
 };

template <class RRTGraphTraits, class HeightEvaluator, class Quencher>
class T_TRRT_tree{

  // Types used in the sequel
public:
  typedef typename RRTGraphTraits::EL_sample                      EL_sample;
  typedef typename RRTGraphTraits::Vertex                          Vertex;
  typedef typename RRTGraphTraits::Vertex_iterator                 Vertex_iterator;
  
  typedef typename RRTGraphTraits::Edge                            Edge;
  typedef typename RRTGraphTraits::Tree                            Tree;
  typedef HeightEvaluator                                 Height_evaluator;
  typedef double                                             NT;

public:

  Tree tree;             // tree grown

  unsigned m_nb_quench_fails;

  Height_evaluator m_eval_h;



protected:
  

public:
  inline T_TRRT_tree(void):m_nb_quench_fails(0)
  {
    
  }
  inline ~T_TRRT_tree(void)
  {
  }

  friend class access;
  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("tree", tree);
 
  }

  inline bool init(){
    return boost::num_vertices(tree) == 0;
  }
  inline NT get_energy(EL_sample& p){
    if (p.has_energy()) return p.get_energy();
    else return m_eval_h(p);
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
  //   // std::cout << "nb recorded samples: " << boost::num_vertices(tree) << std::endl;
  //   q.set_secondary_index(v);
  //   tree[v].sample = q;
	
  //   //  add the edge
  //   u = p.get_secondary_index();
  //   Edge e = boost::add_edge(v,u, tree).first;

  //   // add the delta energy weight to the edge
  //   if(tree[v].sample.get_energy() > tree[u].sample.get_energy())
  //     tree[e].delta_energy = tree[v].sample.get_energy() - tree[u].sample.get_energy();
  //   else
  //     tree[e].delta_energy = tree[u].sample.get_energy() - tree[v].sample.get_energy(); 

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
    u = p.get_secondary_index();
    Edge e = boost::add_edge(v,u, tree).first;

    // add the delta energy weight to the edge
    if(tree[v].sample.get_energy() > tree[u].sample.get_energy())
      tree[e].delta_energy = tree[v].sample.get_energy() - tree[u].sample.get_energy();
    else
      tree[e].delta_energy = tree[u].sample.get_energy() - tree[v].sample.get_energy(); 

    return true;
  }
  template < class SampleSelector, class SampleExtender,class AcceptTest, class StopCriterion>
  inline bool record_samples_and_update_params(EL_sample& p, EL_sample& q, SampleSelector& select, AcceptTest& accept, SampleExtender& extend, StopCriterion& stop){
   
    Vertex u,v;
    //if first node add p to the tree as well
    if (init()){
      u = record_sample(p);
      select.update_query(p);

    }

    //add the q node in the tree
    v = record_sample(q);
    select.update_query(q);
	
    //add the edge
    u = p.get_secondary_index();
    Edge e = boost::add_edge(v,u, tree).first;

    // add the delta energy weight to the edge
    if(tree[v].sample.get_energy() > tree[u].sample.get_energy())
      tree[e].delta_energy = tree[v].sample.get_energy() - tree[u].sample.get_energy();
    else
      tree[e].delta_energy = tree[u].sample.get_energy() - tree[v].sample.get_energy(); 


    stop.update(nb_of_samples());

    return true;
  }


    inline Vertex record_sample(EL_sample& p){
      Vertex u;
      u = boost::add_vertex(tree);
      p.set_secondary_index(u);
      tree[u].sample = p;
      //   std::cout << "nb recorded samples in record_sample: " << boost::num_vertices(tree) << std::endl;
      return u;
    }

  inline EL_sample& get_sample(unsigned i){
    assert(i < nb_of_samples());
    return tree[i].sample;

    }
  inline unsigned nb_of_samples(void){

    return boost::num_vertices(tree);

    }

  template <class OutputArchive>
  inline void dump_xml(OutputArchive& ar)
  {
    
    for (unsigned j = 0; j < nb_of_samples(); j++)
	ar.store_data(get_sample(j));
    
    ar << boost::serialization::make_nvp("tree_sampler",  *this);
    
  }

  
  template <class OutputArchive>
  inline void dump_mins_to_binary(OutputArchive& ar)
  {
    std::list<EL_sample> samples;
    for (Vertex_iterator it = boost::vertices(tree).first; it != boost::vertices(tree).second; it++)
      samples.push_back(get_sample(*it));
    ar & samples;
  }

};
#endif
