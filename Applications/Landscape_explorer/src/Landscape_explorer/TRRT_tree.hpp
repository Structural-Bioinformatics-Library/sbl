
#ifndef _TRRT_TREE_HPP_
#define _TRRT_TREE_HPP_

#include<boost/graph/adjacency_list.hpp>
#include<boost/graph/subgraph.hpp>
#include <boost/graph/connected_components.hpp>
#include <boost/progress.hpp>
#include <boost/format.hpp>
#include <boost/serialization/nvp.hpp>
#include <boost/graph/adj_list_serialize.hpp>
#include <SBL/Models/Sample_manipulators.hpp>

template <class ELSample, class NumberType = double>
class T_RRTGraphTraits{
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
  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, VertexProperties, Edge_property>   Tree;
  
  typedef boost::graph_traits<Tree>                                                                              Traits;

  typedef typename Traits::vertex_descriptor                                                                     Vertex;
  typedef typename Traits::edge_descriptor                                                                       Edge;
  typedef typename Traits::vertex_iterator                                                                       Vertex_iterator;
  typedef typename Traits::edge_iterator                                                                         Edge_iterator;
  typedef typename Traits::adjacency_iterator                                                                    Adjacency_iterator;
   
 };

template <class RRTGraphTraits, class HeightEvaluator>
class T_TRRT_tree{

  // Types used in the sequel
public:
  typedef typename RRTGraphTraits::EL_sample                      EL_sample;
  typedef typename RRTGraphTraits::Vertex                          Vertex;
  typedef typename RRTGraphTraits::Vertex_iterator                 Vertex_iterator;
  
  typedef typename RRTGraphTraits::Edge                            Edge;
  typedef typename RRTGraphTraits::Tree                            Tree;
  typedef HeightEvaluator                                 Height_evaluator;
  typedef typename RRTGraphTraits::FT                         FT;

public:

  Tree tree;             // tree grown

  unsigned m_nb_quench_fails;

  Height_evaluator m_eval_h;
  
  bool m_multi_tree;

  bool m_verbose;

  std::ostream* m_log;

  std::string   m_prefix;

  std::ofstream* m_samples_file;

protected:
  

public:
  inline T_TRRT_tree(void):m_nb_quench_fails(0), m_multi_tree(true), m_samples_file(NULL), m_prefix("trrt_")
  {
    
  }
  inline ~T_TRRT_tree(void)
  {
    for (Vertex_iterator it = boost::vertices(tree).first; it != boost::vertices(tree).second; it++)
      SBL::Models::delete_sample(tree[*it].sample);
    if(m_samples_file != NULL)
      delete m_samples_file;
  }

  inline void set_log(bool verbose, std::ostream& log){m_verbose = verbose; m_log = &log;}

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
      SBL::Models::get_sample(p).set_height(m_eval_h(SBL::Models::get_sample(p)));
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
    if (!SBL::Models::get_sample(p).has_secondary_index()){
      record_sample(p);
      if(!select.is_existing(p))
	select.update_query(p);
      //	(*this->m_log)<<"updating with secondary index"<<std::endl;
      stop.update(*this);
    }

    Vertex u,v;
    //if first node add p to the tree as well
    if (init() && !select.is_existing(p)){
      //u = record_sample(p);
      select.update_query(p);
      stop.update(*this);
      //      (*this->m_log)<<"updating with init"<<std::endl;


    }

    //add the q node in the tree
    v = record_sample(q);
	
    //add the edge
    assert(SBL::Models::get_sample(p).has_secondary_index());
    u = SBL::Models::get_sample(p).get_secondary_index();
    Edge e = boost::add_edge(v,u, tree).first;


    //check if p might connect two trees
    bool dist_ok = true;
    EL_sample nn = select.get_nearest_neighbour(q, dist_ok);

    Vertex t =  SBL::Models::get_sample(nn).get_secondary_index();
    //  (*this->m_log)<<"Index t: "<<t<<" and u"<<u<<std::endl;

    // (*this->m_log)<<"Number of ccs: "<<nb_cc()<<std::endl;


    if (t != u){
      Edge e = boost::add_edge(v,t, tree).first;
      //  (*this->m_log)<<"Merging trees"<<std::endl;
     //  if (m_multi_tree){
    // 	int nb_ccs = nb_cc();
    // 	//	(*this->m_log)<<"Merging trees; nb cc: "<<nb_ccs<<std::endl;
    // 	if (nb_ccs == 1 && m_multi_tree) stop.force_stop();


    //   }

    }

    //update the selector
    select.update_query(q);

    // add the delta energy weight to the edge
    if(get_energy(tree[v].sample) > get_energy(tree[u].sample))
      tree[e].delta_energy = get_energy(tree[v].sample) - get_energy(tree[u].sample);
    else
      tree[e].delta_energy = get_energy(tree[u].sample) - get_energy(tree[v].sample); 

    stop.update(*this);

    return true;
  }


    inline Vertex record_sample(EL_sample& p){
      Vertex u;
      u = boost::add_vertex(tree);
      SBL::Models::get_sample(p).set_secondary_index(u);
      tree[u].sample = p;

      if(m_samples_file == NULL)
	m_samples_file = new std::ofstream((m_prefix + "_samples.txt").c_str());
      (*m_samples_file) << SBL::Models::get_sample(p) << std::endl;

      //  (*this->m_log) << "nb recorded samples in record_sample: " << boost::num_vertices(tree) << std::endl;
      return u;
    }

  inline EL_sample& get_sample(unsigned i){
    assert(i < nb_of_samples());
    return tree[i].sample;

    }
  inline EL_sample& get_last_sample(void){
    return get_sample(nb_of_samples() - 1);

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
    for (Vertex_iterator it = boost::vertices(tree).first; it != boost::vertices(tree).second; it++)
      out << SBL::Models::get_sample(this->get_sample(*it)).get_point() << std::endl;
  }

};
#endif
