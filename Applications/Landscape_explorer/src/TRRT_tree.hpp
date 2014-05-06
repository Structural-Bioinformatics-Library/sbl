#ifndef _TRRT_TREE_HPP_
#define _TRRT_TREE_HPP_

#include<boost/graph/adjacency_list.hpp>
#include<boost/graph/subgraph.hpp>
#include <boost/progress.hpp>
#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>
#include <boost/graph/adj_list_serialize.hpp>

template <class SampleRep>
class T_RRTGraphTraits{
public:
  typedef SampleRep                      Sample_rep;
 

  struct VertexProperties{                                
    Sample_rep sample;
    double energy;
    inline VertexProperties(){}
    
    inline VertexProperties(const VertexProperties& vp):sample(vp.sample), energy(vp.energy){}
      
  public:

    friend class access;
    template<class Archive> 
    inline void serialize(Archive& ar, unsigned version)
    {
      ar & boost::serialization::make_nvp("energy", energy);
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
    inline void serialize(Archive& ar, unsigned version)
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

template <class RRTGraphTraits>
class T_TRRT_tree{

  // Types used in the sequel
public:
  typedef typename RRTGraphTraits::Sample_rep                      Sample_rep;
  typedef typename RRTGraphTraits::Vertex                          Vertex;
  
  typedef typename RRTGraphTraits::Edge                            Edge;
  typedef typename RRTGraphTraits::Tree                            Tree;


public:

  Tree tree;             // tree grown

protected:
  

public:
  inline T_TRRT_tree(void)
  {
  }
  inline ~T_TRRT_tree(void)
  {
  }

  friend class access;
  template <class Archive>
  inline void serialize(Archive& ar, unsigned version)
  {
    ar & boost::serialization::make_nvp("tree", tree);
  }
  inline bool init(){
    return boost::num_vertices(tree) == 0;
  }
  
  inline void record(Sample_rep& p, Sample_rep& q){
    Vertex u,v;
    //if first node add p to the tree as well
    if (init()){
      u = boost::add_vertex(tree);
      p->set_secondary_index(v);
      tree[u].sample = p.first;
      tree[u].energy = p.second;
    }

    //add the q node in the tree
    v = boost::add_vertex(tree);
    q->set_secondary_index(v);
    tree[v].sample = q.first;
    tree[v].energy = q.second;
	
    //  add the edge
    u = p->get_secondary_index();
    Edge e = boost::add_edge(v,u, tree).first;

    // add the delta energy weight to the edge
    if(tree[v].energy > tree[u].energy)
      tree[e].delta_energy = tree[v].energy - tree[u].energy;
    else
      tree[e].delta_energy = tree[u].energy - tree[v].energy;
    
    
  }

    inline void record_sample(Sample_rep& p){
      Vertex u;
      u = boost::add_vertex(tree);
      p->set_secondary_index(u);
      tree[u].sample = p.first;
      tree[u].energy = p.second;
    }

  inline Sample_rep& get_sample(unsigned i){

      return tree[i-1].sample;

    }
  inline unsigned nb_of_samples(void){

    return boost::num_vertices(tree);

    }
  

};
#endif
