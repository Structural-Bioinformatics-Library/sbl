#ifndef _DISCRETE_MORSE_VECTOR_FIELD_HPP_
#define _DISCRETE_MORSE_VECTOR_FIELD_HPP_

#include <algorithm>//sort

#ifndef BOOST_NO_HASH
#define BOOST_NO_HASH
#endif

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/subgraph.hpp> 
#include <boost/graph/edge_list.hpp>
#include <boost/graph/properties.hpp>
#include <boost/format.hpp>
/*****************************************************************************//**
\file Discrete_Morse_vector_field.hpp

\brief Defines the classes T_MorseSample, T_MorseVectorFieldGraphTraits and 
T_Discrete_Morse_vector_field_data_structure

\details blablabla

**********************************************************************************/
#include <limits>   


/*****************************************************************************//**
\class T_Morse_sample

\brief The class T_Morse_sample specialises the class ELSample

\details The specialization consists of adding a morse index and the limit points under the action of the flow
**********************************************************************************/


template <class ELSample>
class T_MorseSample: public ELSample{

//for the serialization: el_graph has to build a default morse_sample for the load
template <class ELSampleB ,class NNGTraits>
friend class T_Energy_landscape_graph_data_structure;

public:

typedef T_MorseSample<ELSample>                         Morse_sample;

typedef Morse_sample*                                   Morse_sample_ptr;

typedef ELSample                                        Base;

typedef Base*                                           Base_ptr;

typedef typename Base::Base                             Sample_representation;
  

protected:

  //!The + limit point(attractor)
  Morse_sample_ptr m_omega_plus;
  
  //!The - limit point(repeller)
  Morse_sample_ptr m_omega_minus;

  //!The morse index: set to max() numeric limits if a point is regular, and otherwise if its critical
  unsigned m_morse_index;

// Construction
protected:
T_MorseSample(): Base(),
		 m_morse_index(std::numeric_limits<unsigned int>::max()), 
		 m_omega_minus(NULL), 
		 m_omega_plus(NULL){}
public:
T_MorseSample(const Sample_representation& sample, const double& energy)
  : Base(sample, energy), 
    m_morse_index(std::numeric_limits<unsigned int>::max()), 
    m_omega_minus(NULL), 
    m_omega_plus(NULL)
{
}

  T_MorseSample(const Base& sample)
    : Base(sample),
      m_morse_index(std::numeric_limits<unsigned int>::max()), 
      m_omega_minus(NULL), 
      m_omega_plus(NULL) 
  {
}
    T_MorseSample(const Base& sample, Morse_sample_ptr omega_plus, Morse_sample_ptr omega_minus): 
      Base(sample),
      m_morse_index(std::numeric_limits<unsigned int>::max()),
      m_omega_plus(&omega_plus), m_omega_minus(&omega_minus)
    {}
      
      void set_morse_index(unsigned morse_index){ m_morse_index = morse_index;}  
	void set_omega_plus(Morse_sample_ptr omega_plus ){ m_omega_plus = omega_plus;}
	  void set_omega_minus(Morse_sample_ptr omega_minus ){ m_omega_minus = omega_minus;}
	    unsigned get_morse_index() const {return this->m_morse_index;}
	      Morse_sample_ptr get_omega_plus(){return m_omega_plus;}
		Morse_sample_ptr get_omega_minus(){return m_omega_minus;}


  friend bool operator<(const Morse_sample& s_1, const Morse_sample& s_2){
    return s_1.get_ii() < s_2.get_ii();
  }
  friend bool operator==(const Morse_sample& s_1, const Morse_sample& s_2){
    return s_1.get_ii() == s_2.get_ii();
  }

  //IO

    friend std::ostream& operator<<(std::ostream& out, const Morse_sample& s)
    {
out << s.get_morse_index() << " " << (Base)s;
return out;
    }

  
		                     //Serialization
      
public:

  friend class access;
      
  template<class Archive>
  void save(Archive& ar, const unsigned version)const
  {
    Base::save(ar, version);
      
  }
      
  template<class Archive> 
  void load(Archive& ar, const unsigned version)
  {
    Base::load(ar, version);

  }
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();
 

};
 

/*****************************************************************************//**

\class T_MorseVectorFieldGraphTraits
\brief A traits class defining a directed BGL graph, whose vertex property 
is a pointer to an instance of MorseSample

**********************************************************************************/
using namespace boost;
template <class MorseSample>
class T_MorseVectorFieldGraphTraits{
public:

  typedef MorseSample                                                                 Morse_sample;

  struct  VertexProperties
  {
    Morse_sample* m_sample;
  };

  typedef boost::property<edge_index_t, int, boost::property<edge_weight_t, double> >                                          EdgeProperty;

  //!the graph is directed
  typedef adjacency_list<vecS, vecS, directedS, VertexProperties, EdgeProperty>       Graph_base;

  typedef subgraph<Graph_base>                                                        Graph;

  typedef typename graph_traits<Graph>::vertex_descriptor                             Vertex;

  typedef typename graph_traits<Graph>::edge_descriptor                               Edge;

  //ascending egde->G^+ 
  typedef typename property_map<Graph, edge_weight_t>::type                           Ascending_edge_property_map;
  //descending edge->G^-
  typedef typename property_map<Graph, edge_weight_t>::type                           Descending_edge_property_map;

  typedef typename boost::graph_traits<Graph>::vertex_iterator                        Vertex_iterator;

  typedef typename std::list<Vertex>                                                  Vertex_list;

  typedef typename Vertex_list::const_iterator                                        Vertex_list_const_iterator;
  
  typedef typename boost::graph_traits<Graph>::adjacency_iterator                     Adjacency_iterator;
  
  typedef typename boost::graph_traits<Graph>::edge_iterator                          Edge_iterator;

  typedef typename boost::graph_traits<Graph>::out_edge_iterator                      Out_edge_iterator;

  typedef typename boost::graph_traits<Graph>::in_edge_iterator                       In_edge_iterator;

};
/*****************************************************************************//**
\class T_Morse_vector_field_data_structure
\brief short version for any of the above 
\tparam MorseVectorFieldGraphTraits a traits class defining a directed graph. The information on the node is a pointer to a Morse sample.

**********************************************************************************/

template<class MorseSample>
class T_Morse_vector_field_data_structure{

public:
  typedef T_Morse_vector_field_data_structure<MorseSample>                                      Self;

  typedef T_MorseVectorFieldGraphTraits<MorseSample>                                            MVF_traits;


  typedef MorseSample                                                                           Morse_sample;

  typedef Morse_sample*                                                                         Morse_sample_ptr;

  typedef typename MVF_traits::Graph                                                            MVF_graph;    

  typedef typename MVF_traits::Vertex                                                           MVF_vertex;
  
  typedef typename MVF_traits::Edge                                                             MVF_edge;
  
  typedef std::set<MVF_vertex>                                                                  MVF_vertex_set;

  typedef typename MVF_traits::Vertex_iterator                                                  MVF_vertex_iterator;

  typedef typename MVF_traits::Edge_iterator                                                    MVF_edge_iterator;

  typedef typename MVF_traits::Out_edge_iterator                                                Descending_edge_iterator;

  typedef typename MVF_traits::In_edge_iterator                                                 Ascending_edge_iterator;

 struct Is_in_stable_manifold_of{
   
  protected:
    MVF_vertex m_critpk;

    const MVF_graph* m_graph; 
    
  public:
   Is_in_stable_manifold_of(const MVF_graph& graph, MVF_vertex critpk):m_graph(&graph), m_critpk(critpk){}
    
    //Functor
  public:
    
    bool operator()(MVF_vertex v)const{

      return ((*m_graph)[v].m_sample->get_omega_plus()->get_ii()== m_critpk);
    }
    
    bool operator()(MVF_edge e)const{
 
      return  *m_graph[boost::source(e, *m_graph)].m_sample->get_omega_plus() 
		       == *m_graph[boost::target(e, *m_graph)].m_sample->get_omega_plus();
    }
  };
  typedef boost::filter_iterator<Is_in_stable_manifold_of,MVF_vertex_iterator> Stable_manifold_vertex_iterator;
  
  typedef boost::filter_iterator<Is_in_stable_manifold_of,MVF_edge_iterator> Stable_manifold_edge_iterator;

  
protected:

  MVF_graph morse_vector_field;
  
  char m_gradient_opt;

public:

  //!Constructors
  T_Morse_vector_field_data_structure(){}

  template<class InputIterator>
  T_Morse_vector_field_data_structure(InputIterator begin, InputIterator end, char grad){
    //add the vertices
    for (InputIterator it = begin; it != end; it++){
        MVF_vertex u =  boost::add_vertex(morse_vector_field);
	morse_vector_field[u].m_sample = *it; 
      }
    m_gradient_opt = grad;
  }

 void set_gradient_opt(char grad){m_gradient_opt = grad;}

  template<class InputIterator>
  void initialize_vertices(InputIterator begin, InputIterator end){
    for (InputIterator it = begin; it != end; it++){
        MVF_vertex u =  boost::add_vertex(morse_vector_field);
	morse_vector_field[u].m_sample = *it; 
      }
  }
  //! Iterators

  MVF_vertex_iterator vertices_begin()const{
    return boost::vertices(morse_vector_field).first;
  }
  MVF_vertex_iterator vertices_end()const{
    return boost::vertices(morse_vector_field).second;
  }
  MVF_edge_iterator edges_begin()const{
    return boost::edges(morse_vector_field).first;
  }
  MVF_edge_iterator edges_end()const{
    return boost::edges(morse_vector_field).second;
  }
  
  Descending_edge_iterator out_edges_begin(MVF_vertex v)const{
    return boost::out_edges(v,morse_vector_field).first;
  }
  Descending_edge_iterator out_edges_end(MVF_vertex v)const{
    return boost::out_edges(v,morse_vector_field).second;
  }
  Ascending_edge_iterator in_edges_begin(MVF_vertex v)const{
    return boost::in_edges(v,morse_vector_field).first;
  }
  Ascending_edge_iterator in_edges_end(MVF_vertex v)const{
    return boost::in_edges(v,morse_vector_field).second;
  }
  Stable_manifold_vertex_iterator stable_manifold_vertices_begin(MVF_vertex v)const{
   return  Stable_manifold_vertex_iterator
     (Is_in_stable_manifold_of(morse_vector_field, v), vertices_begin(), vertices_end());
  }
  Stable_manifold_vertex_iterator stable_manifold_vertices_end(MVF_vertex v)const{
    return  Stable_manifold_vertex_iterator
       (Is_in_stable_manifold_of(morse_vector_field, v), vertices_end(), vertices_end());
  }
  Stable_manifold_edge_iterator stable_manifold_edges_begin(MVF_vertex v)const{
    return  Stable_manifold_edge_iterator
       (Is_in_stable_manifold_of(morse_vector_field, v), edges_begin(), edges_end());
  }
  Stable_manifold_edge_iterator stable_manifold_edges_end(MVF_vertex v)const{
    return  Stable_manifold_edge_iterator
       (Is_in_stable_manifold_of(morse_vector_field, v), edges_end(), edges_end());
  }

  
  //!Accessors
  int num_vertices()const{
    return boost::num_vertices(morse_vector_field);
  }
    
  int num_edges()const{
    return boost::num_edges(morse_vector_field);
  }

  unsigned in_degree(MVF_vertex u)const{
    return boost::in_degree(u, morse_vector_field);
  }
  
  unsigned out_degree(MVF_vertex u)const{
    return boost::out_degree(u, morse_vector_field);
  }

  //!Queries
  bool is_edge(MVF_vertex u, MVF_vertex v)const{
    return edge(u, v, morse_vector_field).second;
  }


  //!Modifiers
  
  MVF_vertex add_vertex(Morse_sample_ptr ms){
    MVF_vertex v =  boost::add_vertex(morse_vector_field);
    morse_vector_field[v].m_sample = ms;
    return v;
  }
   MVF_edge add_edge(MVF_vertex u, MVF_vertex v){
     std::pair<MVF_edge,bool> p = boost::add_edge(u, v, morse_vector_field);
     assert (p.second);
     return p.first;
  }
  void remove_edge(MVF_vertex u, MVF_vertex v){

    boost::remove_edge(u, v, morse_vector_field);
  }

  void remove_edge_from_source(MVF_vertex u){
    Descending_edge_iterator it = boost::out_edges(u, morse_vector_field).first;

    // if (boost::out_degree(u, morse_vector_field) != 1) std::cout<<"NB of gradient : "<<boost::out_degree(u, morse_vector_field)<<std::endl ;

    
    assert(boost::out_degree(u, morse_vector_field) == 1);
    
    boost::remove_edge(*it, morse_vector_field);

  }


  template <class InputIterator>
  bool add_edge_for_spurious_fixed_points(InputIterator begin, 
					  InputIterator end,
					  MVF_vertex v){
    for(InputIterator it = begin; it != end; ++it){
      MVF_vertex u = get_omega_plus_of((*it)->get_ii());
      
      if (v != u && 
	  (*it)->get_energy() >= morse_vector_field[u].m_sample->get_energy())
	{
	  if ((*it)->get_energy() == morse_vector_field[u].m_sample->get_energy() 
	      && v < u) 	
	    add_edge(u,v);

	  else add_edge(v,u);
	  return true;
	}
    }
    return false;
  }
    
 

  MVF_vertex get_omega_plus_of(MVF_vertex u)const{
    MVF_vertex omega_plus = u;

    // walk down the integral curve
    while (!is_fixed_point(omega_plus))
      omega_plus = target(*out_edges_begin(omega_plus),morse_vector_field);
    
    return omega_plus;
  }

  void set_omega_plus_of(MVF_vertex u)
  {
    morse_vector_field[u].m_sample->set_omega_plus
      (morse_vector_field[get_omega_plus_of(u)].m_sample);
  }
  void set_omega_plus_of(Morse_sample_ptr sample)
  {
    //because get_ii is vertex index
    set_omega_plus_of(sample->get_ii());
  }

  void set_omega_plus_of_all(void)
  {
    for(MVF_vertex_iterator it = vertices_begin(); it != vertices_end(); it++)
      set_omega_plus_of(*it);
  }

  
  template<class InputIterator>
  void set_omega_plus_of_all(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      set_omega_plus_of(*it);
  }  template<class InputIterator>
  void reset_morse_index_for_all(InputIterator begin, InputIterator end, unsigned m_k)
  {
    std::vector<Morse_sample_ptr>      cpts ;
    get_fixed_points(back_inserter(cpts),m_k);
    std::vector<Morse_sample_ptr>      result ;

    std::set_difference(begin, end, cpts.begin(), cpts.end(), back_inserter(result));
    
    for(unsigned i = 0; i < result.size(); i++ )
      result[i]->set_morse_index(std::numeric_limits<unsigned int>::max()) ;
  }


  template <class OutputIterator>
  void get_path_omega_plus_of(MVF_vertex u, OutputIterator out){
    MVF_vertex omega_minus = u;

    Descending_edge_iterator it = out_edges_begin(omega_minus);

    while(!is_fixed_point(omega_minus)){

      MVF_vertex source = omega_minus;

      omega_minus = boost::target(*it, morse_vector_field);
      
      MVF_vertex target = omega_minus;

      *out = boost::edge(source, target, morse_vector_field).first; out++;

      it = out_edges_begin(omega_minus);
    }
    
  }
  
  template <class OutputIterator>
  OutputIterator get_fixed_points(OutputIterator out, unsigned index){

    MVF_vertex_iterator ib = vertices_begin();
    for( ; ib != vertices_end(); ++ib)
      if (out_degree(*ib) == 0)
	{ 
	  if (morse_vector_field[*ib].m_sample->get_morse_index() == index) 
	    {
	      *out = morse_vector_field[*ib].m_sample;
	      out++;
	    }
	}
    return out;
  }

  bool is_fixed_point(MVF_vertex u)const{

    return out_degree(u) == 0;
 
  }

  void dump_basins(std::ostream& out, unsigned index){

    std::vector<Morse_sample_ptr> cpts;

    get_fixed_points(back_inserter(cpts), index);

    typename  std::vector<Morse_sample_ptr>::iterator ib = cpts.begin();
    
    for ( ; ib != cpts.end(); ++ib){
      out << "# cpt index "<<index<<": "<<*(*ib)<<std::endl;

      Stable_manifold_vertex_iterator smib = stable_manifold_vertices_begin((*ib)->get_ii());
      
      for(; smib != stable_manifold_vertices_end((*ib)->get_ii()); smib++) 
	out << *(morse_vector_field[*smib].m_sample) <<std::endl;
    }
  }

  
  
  
  

};


#endif
