#ifndef _MORSE_DECOMPOSITION_DATA_STRUCTURE_HPP_
#define _MORSE_DECOMPOSITION_DATA_STRUCTURE_HPP_


#include "ABS-core/CADS/Directed_acyclic_graph.hpp"
#include <Misc_algos/mutable_priority_queue.h>
#include <boost/iterator/filter_iterator.hpp>
#include <boost/iterator/transform_iterator.hpp>

#include "ABS-core/GT/Energy_landscape_graph.hpp"

#include <boost/graph/adjacency_list.hpp>
#include <assert.h>
////////////////////////////////
//! \file Morse_decomposition_data_structure.hpp
//!
//!
//!/////////////////////////////////



template <class MonotonicSection>            struct T_Incidence_graph_traits;
template <class Container>                   class  T_Anchor;
template <class MorseSample, class Anchor>   class  T_Monotonic_section;
template <class MorseSample, 
	  class MorseVectorField,
	  class MorseComplex>                class T_Morse_decomposition_data_structure;

template <class MonotonicSection>
struct T_Incidence_graph_traits{

  struct Vertex_properties
  {
    MonotonicSection monsec;
    Vertex_properties(){}
    Vertex_properties(const MonotonicSection& imonsec):monsec(imonsec){}
  };

  enum Edge_tag
    {
      I_NON_H = 4,//for testing
      H_NON_I = 3,//for testing
      NON_HIERARCHICAL = 2, //non I, non H
      COMPOSITE = 1,// I, rev H
      CANONICAL = 0,//I ,H
      NOT_DEF = -1
    };

  struct  Edge_properties
  {
    Edge_tag tag;
    Edge_properties():tag(NOT_DEF){}
  };

  typedef boost::adjacency_list<boost::vecS, 
				boost::vecS, 
				boost::undirectedS, 
				Vertex_properties, 
				Edge_properties>         Graph;

  typedef boost::graph_traits<Graph>                     Graph_traits;

  typedef typename Graph_traits::vertex_descriptor       Vertex;
  typedef typename Graph_traits::edge_descriptor         Edge;

  typedef typename Graph_traits::vertex_iterator         Vertex_iterator;
  typedef typename Graph_traits::adjacency_iterator      Adjacency_iterator;
  typedef typename Graph_traits::edge_iterator           Edge_iterator;
  typedef typename Graph_traits::out_edge_iterator       Out_edge_iterator;

};//end struct Incidence_graph_traits

  
///////////////////////////////////////////////////////////////////////////////
//! \class T_Anchor
//!
//! \brief Data type representing an anchor 
//! Main attributes: a set of psg vertices (anchor), the set of minima of the thick associated to the anchor and a tag
template<class Container>
class T_Anchor{

  //Template Parameters

public:

  typedef T_Anchor<Container>                 Self;

  //Types

public:

  typedef typename Container::const_iterator  const_iterator;
  
  typedef typename Container::iterator        iterator;
  
  typedef typename Container::value_type      value_type;
  
  typedef typename Container::reference       reference;
  
  typedef typename Container::const_reference const_reference;

  struct Is_included_anchor
  {
    bool operator()(const Self& A1, const Self& A2)const
    {
      return std::includes(A2.begin(), A2.end(), A1.begin(), A1.end());
    }
  };


  //Attributes

protected:

  Container anchor_vertices;
  
  Container critical_points;
  
  Container max_points;
  
  int nb_monsec ;

  //Constructors

public:

  T_Anchor(void):nb_monsec(0)
  {
  }

  template <class InputIterator>
  T_Anchor(InputIterator begin, InputIterator end)
  :anchor_vertices(begin, end),nb_monsec(0)
  {
    //     std::sort(this->begin(),this->end());
  }
    
  //Accessors

public:

  const Container& get_cpts()const{
    return critical_points;
  }

  Container& get_cpts(){
    return critical_points;
  }
  const Container& get_max_pts()const{
    return max_points;
  }

  Container& get_max_pts(){
    return max_points;
  }
  unsigned size()const{
    return anchor_vertices.size();
  }
  const Container& get_anchor_set()const{
    return anchor_vertices;
  }
  void increment_nb_monsec(){
    nb_monsec++;
  }
  int get_nb_monsec()const{
    return nb_monsec;
  }
  void print(){
    std::ostream_iterator<int> out_it (std::cout,", ");
    copy(anchor_vertices.begin(),anchor_vertices.end(),out_it);
  }

  //Modifiers

public:

  
  void insert(const_reference v){
    anchor_vertices.insert(v);
  }

  void insert(iterator begin, iterator end){
    for (iterator it= begin ; it != end ; it++)
      anchor_vertices.insert(*it);
  }
  void erase(const_reference v){
    anchor_vertices.erase(v);
  }

  void erase(iterator it){
    anchor_vertices.erase(it);
  }

  void erase_cp(const_reference v){
    critical_points.erase(v);
      
  }


  void erase_cp(iterator it){
    critical_points.erase(it);
  }
  void insert_cp(const_reference v){
    critical_points.insert(v);
      
  }


  void insert_cp(iterator it){
    critical_points.insert(it);
  }

  void set_cpts(Container& cpts){
    critical_points.clear();
    critical_points = cpts;
  }
  void set_max_pts(Container& max){
    max_points.clear();
    max_points = max;
  }

  //Traversal

public:

  iterator begin(){
    return anchor_vertices.begin();
  }
  const_iterator begin()const{
    return anchor_vertices.begin();
  }

  iterator end(){
    return anchor_vertices.end();
  }
  const_iterator end()const{
    return anchor_vertices.end();
  }
  iterator cp_begin(){
    return critical_points.begin();
  }
  const_iterator cp_begin()const{
    return critical_points.begin();
  }

  iterator cp_end(){
    return critical_points.end();
  }
  const_iterator cp_end()const{
    return critical_points.end();
  }
  iterator max_begin(){
    return max_points.begin();
  }
  const_iterator max_begin()const{
    return max_points.begin();
  }

  iterator max_end(){
    return max_points.end();
  }
  const_iterator max_end()const{
    return max_points.end();
  }

  bool is_included_in(const Self& A2){
    iterator ib_u,ib_v;
    unsigned match = 0;
    for(ib_v= begin();ib_v != end();ib_v++){
      for(ib_u= A2.begin();ib_u != A2.end();ib_u++){
	if (*ib_u == *ib_v) match++;
      }
    }
    return (match == size() && A2.size() != size());
  }

  //Ordering

public:

  friend bool operator<(const Self& A1, const Self& A2){
    if(A1.size() < A2.size())
      return true;
    if(A1.size() > A2.size())
      return false;

    for(const_iterator it1 = A1.begin(), it2 = A2.begin(); 
	it1 != A1.end() && it2 != A2.end(); 
	it1++, it2++)
      if(*it1 < *it2) return true;
      else if(*it2 < *it1) return false;
    return false;
  }
    
  friend bool operator==(const Self& A1, const Self& A2){
    return !(A1 < A2) && !(A2 < A1);
  }

  friend bool operator!=(const Self& A1, const Self& A2){
    return !(A1 == A2);
  }

  //IO

  // friend std::ostream& operator<<(std::ostream& out, const Self& A){
  //   if(A.begin() == A.end())
  //     return out;

  //   const_iterator it = A.begin();
  //   out << (*it)->get_ii();
  //   it++;
  //   assert(*it != NULL);
  //   for(; it != A.end(); it++){
  //     assert(*it != NULL);
  //     out << " " << (*it)->get_ii();
  //   }
  //   return out;
  // }
friend std::ostream& operator<<(std::ostream& out, const Self& A){
    if(A.begin() == A.end())
      return out;

    const_iterator it = A.begin();
    assert(*it != NULL);
    out << (*it)->get_ii();
    it++;
    for(; it != A.end(); it++){
      assert(*it != NULL);
      out << " " << (*it)->get_ii();
    }
    return out;
  }
  
};

///////////////////////////////////////////////////////////////////////////////
//! \class T_Monotonic_section
//!
//! \brief Data type representing a monotonic section
//! Main attributes: a subgraph s_nng of nng , the anchor associated , a pair alpha and omega, a tag (CRITICAL, FORK ,STICK,LINKER)and information on incident monotonic sections.
//! \tparam NNGraphTraits, AnchorType
template<class EnergyLandscapeGraph, class Anchor>
class T_Monotonic_section{

  //Template parameters
    
public:

  typedef T_Monotonic_section<EnergyLandscapeGraph, Anchor> Self;

  //Types

public:


  typedef  EnergyLandscapeGraph                             Energy_landscape_graph;
  typedef typename Energy_landscape_graph::NN_graph_traits  NN_graph_traits;
  
  typedef typename NN_graph_traits::Graph                 NN_graph;
  
  typedef typename NN_graph_traits::Vertex                Vertex;
    
  typedef typename NN_graph_traits::Edge                  Edge;

  typedef typename NN_graph_traits::Vertex_iterator       Vertex_iterator;

  typedef typename NN_graph_traits::Edge_iterator         Edge_iterator;

  typedef typename NN_graph_traits::Out_edge_iterator     Out_edge_iterator;
   
  typedef std::pair<Vertex, Vertex>                 Vertex_pair;
  
  typedef std::pair<const Self*, Edge>                 Monsec_edge_pair;

  typedef typename std::multimap<const Self*, Edge>    MM_monsec_to_edge;

  typedef typename MM_monsec_to_edge::iterator            MM_monsec_to_edge_iterator;

  typedef typename MM_monsec_to_edge::const_iterator      MM_monsec_to_edge_const_iterator;

  //Attributes
  enum Monotonic_section_tag
    {
      NOT_TREATED, 
      CRITICAL, 
      FORK, 
      STICK, 
      LINKER
    };

  struct Has_same_anchor
  {

  private:

    const Self* _M;

  public:

    Has_same_anchor(const Self& M):_M(&M){}

    Has_same_anchor():_M(NULL){}

    bool operator()(const  Monsec_edge_pair& P)const
    {
      assert(_M != NULL);
      assert(P.first != NULL);
      return  (P.first->get_anchor() == _M->get_anchor());
    }
    
  };

  struct Has_different_anchor: public Has_same_anchor
  {    
    Has_different_anchor(const Self& M) : Has_same_anchor(M){}
   
    Has_different_anchor(): Has_same_anchor(){}

    bool operator()(const Monsec_edge_pair& P)const
    {
      return !Has_same_anchor::operator()(P);
    }
  };
    
  typedef boost::filter_iterator<Has_same_anchor,
				 MM_monsec_to_edge_const_iterator>             Interior_boundary_const_iterator;

  typedef boost::filter_iterator<Has_different_anchor,
				 MM_monsec_to_edge_const_iterator>             Exterior_boundary_const_iterator;

protected:
    
  //The monotonic section graph
  NN_graph*             m_mon_sec_graph;

  Monotonic_section_tag m_tag;

  // pairs (min, max) for this monotonic section
  Vertex_pair        m_alpha_omega;

  //Anchor associated to this monotonic section
  Anchor*               m_anchor;

  //Boundary of a the monotonic section
  MM_monsec_to_edge     m_incident_monsec_to_edges;
  
  int                   m_nb_of_incident_monsec;

  Energy_landscape_graph* m_el_graph;

  //Constructors
       
public:

  T_Monotonic_section(void) :
    m_mon_sec_graph(NULL), m_nb_of_incident_monsec(0), m_tag(NOT_TREATED), m_el_graph(NULL)
  {}

  T_Monotonic_section(const Self& ms) :
  m_mon_sec_graph(ms.m_mon_sec_graph),
  m_tag(ms.m_tag),
  m_alpha_omega(ms.m_alpha_omega),
  m_anchor(ms.m_anchor),
  m_incident_monsec_to_edges(ms.m_incident_monsec_to_edges),
  m_nb_of_incident_monsec(ms.get_nb_of_incident_monsec()), m_el_graph(ms.m_el_graph)
  {
  }

  T_Monotonic_section(Energy_landscape_graph& el_graph, Anchor& anchor) :
    m_anchor(&anchor),
    m_mon_sec_graph(NULL),
    m_nb_of_incident_monsec(0),
    m_tag(NOT_TREATED),
    m_el_graph(&el_graph)
  {
    set_graph();
  }

  template <class InputIterator>
  T_Monotonic_section(InputIterator begin, InputIterator end, const Vertex_pair& alpha_omega,
		      Energy_landscape_graph& el_graph, Anchor& anchor) :
    m_anchor(&anchor),
    m_mon_sec_graph(NULL),
    m_nb_of_incident_monsec(0),
    m_tag(NOT_TREATED),
    m_el_graph(&el_graph)
  {
    assert(begin != end);

    this->set_graph();
    this->set_alpha_omega(alpha_omega);
    for(InputIterator it = begin; it != end; it++)
      this->add_vertex((*it).second); 
    
    if(!this->is_vertex(this->get_alpha()))
      this->add_vertex(this->get_alpha());
      
    if(!this->is_vertex(this->get_omega()))
      this->add_vertex(this->get_omega());
  }

  template <class Container>
  T_Monotonic_section(const Container& vertices, Energy_landscape_graph& el_graph) :
  m_mon_sec_graph(NULL),
  m_nb_of_incident_monsec(0),
  m_tag(NOT_TREATED), m_el_graph(NULL)
  {
    set_graph(vertices);
  }

  template <class InputIterator>
  T_Monotonic_section(InputIterator begin,InputIterator end) :
  m_nb_of_incident_monsec(0),
  m_tag(NOT_TREATED), m_el_graph(NULL)
  {
    set_graph(begin,end);
  }

  template <class Container>
  T_Monotonic_section(const Container& vertices,
		      Anchor& anchor, 
		      Monotonic_section_tag tag) :
    m_anchor(&anchor), 
    m_mon_sec_graph(NULL),
    m_nb_of_incident_monsec(0),
    m_tag(NOT_TREATED), m_el_graph(NULL)
  {
    set_graph(vertices); 
    m_tag = tag;
  }

  //Accessors

public:

  NN_graph& get_graph(){
    assert(m_mon_sec_graph != NULL);
    return *m_mon_sec_graph;
  }

  const NN_graph& get_graph()const{
    assert(m_mon_sec_graph != NULL);
    return *m_mon_sec_graph;
  }
  const MM_monsec_to_edge& get_incident_monsec_to_edges_mmap()const{
    return m_incident_monsec_to_edges;
  }

  unsigned size()const{
    return boost::num_vertices(get_graph());
  }  

  const Anchor& get_anchor()const{
    assert(this->m_anchor != NULL);
    return *m_anchor;
  }

  Anchor& get_anchor(){
    assert(this->m_anchor != NULL);
    return *m_anchor;
  }

  const Vertex_pair& get_alpha_omega(){
    return m_alpha_omega;

  }

  const Vertex get_alpha()const{
    return m_alpha_omega.first;

  }
  
  Vertex get_alpha(){
    return m_alpha_omega.first;

  }
  
  const Vertex get_omega()const{
    return m_alpha_omega.second;

  }

  const Monotonic_section_tag get_tag()const{
    return m_tag ;
    
  }

  std::string get_tag_as_string()const{
    switch(get_tag()){
    case NOT_TREATED : return "not treated";
    case CRITICAL :return "critical";
    case FORK   :return "fork";
    case STICK  :return "stick";
    case LINKER :return "linker";
    }
    return "" ;
    
  }

  bool is_vertex(Vertex u_global)const
  {
    return this->get_graph().find_vertex(u_global).second;
  }
  
  //Modifiers
  
public:
  
  void set_anchor(Anchor& a){
    m_anchor = &a;
  }

  void set_alpha_omega(Vertex alpha, Vertex omega){
    m_alpha_omega = std::make_pair(alpha,omega);
  }

  void set_alpha_omega(Vertex_pair alpha_omega){
    m_alpha_omega = alpha_omega;
  }

  void set_tag(Monotonic_section_tag tag){
    m_tag = tag;
  }

  void add_vertex(Vertex v){
    boost::add_vertex(v, get_graph());
  }

  void add_vertices(const Self& monsec){
    for(Vertex_iterator it = monsec.begin(); it != monsec.end(); it++)
      {
	Vertex u =  monsec.get_graph().local_to_global(*it);
	if (get_graph().find_vertex(u).second) continue;
	add_vertex(monsec.get_graph(), u);
      }
  }

  template <class InputIterator>
  void add_vertices(InputIterator begin, InputIterator end){
  assert(begin != end);
  for(InputIterator it = begin; it != end; it++)
    this->add_vertex(*it); 
  }

  template <class Container>
  void set_graph(const Container& vertices){
    m_mon_sec_graph = m_el_graph->fill_nng_subgraph(vertices.begin(),vertices.end());
  } 

  template <class InputIterator>
  void set_graph(InputIterator begin, InputIterator end)
  {
    NN_graph& mon_sec_graph_ref = m_el_graph->fill_nng_subgraph(begin,end);
    m_mon_sec_graph = &m_el_graph->fill_nng_subgraph(begin,end);
  }

  void set_graph(){
    m_mon_sec_graph = &m_el_graph->create_nng_subgraph();
  }

  void set_graph(NN_graph& a_ms_graph){
    m_mon_sec_graph = NULL;
    m_mon_sec_graph = &a_ms_graph;
  } 


  /////////////////////////////////////////////////////////////////

  template <class Edge>
  void add_edge_to_boundary(const Self& monsec, Edge e){
    m_incident_monsec_to_edges.insert
      (std::make_pair(&monsec, e));
  }

  /////////////////////////////////////////////////////////////////

  template <class InputIterator>
  unsigned add_boundary_edges_from_incident_monsec
  (InputIterator begin,
   InputIterator end,
   Self& monsec,
   const NN_graph& nng, Vertex v){
    assert (boost::num_vertices(monsec.get_graph())!= 0);
    
    unsigned nb = 0;
    for(InputIterator it = begin; it != end; it++)
      if(monsec.is_vertex(*it,nng)){
	add_edge_to_boundary(monsec,  boost::edge(v,*it, nng).first);
	nb++;
	monsec.add_edge_to_boundary
	  (*this, 
	   boost::edge(*it,v, nng).first);
      }
    //  if (nb  > 0) nb_of_incident_monsec++;
    return nb;
  }

  unsigned construct_boundary_edges_with_monsec
  (Self& monsec){
    assert (monsec.size()!= 0 && size()!=0);
    unsigned nb = 0;
    const NN_graph& nng = m_el_graph->get_nn_graph();

    for(Vertex_iterator it = vertices_begin(); it != vertices_end(); it++){
      Vertex u = get_graph().local_to_global(*it);

      Out_edge_iterator eit  = out_edges(u, nng).first;
      Out_edge_iterator eend = out_edges(u, nng).second;
      //iterate over out edges of the current vertex
      for(; eit != eend; eit++)
	if(monsec.get_graph().find_vertex(target(*eit, nng)).second){
	  Vertex v = target(*eit, nng);
	  add_edge_to_boundary(monsec,  boost::edge(u, v, nng).first);
    	  nb++;
    	  monsec.add_edge_to_boundary(*this, 
				      boost::edge(v,u, nng).first);
	}

    }
    if (nb  > 0) m_nb_of_incident_monsec++;
    return nb;
  }
  /////////////////////////////////////////////////////////////////


  /////////////////////////////////////////////////////////////////
  unsigned add_boundary_edges_from_incident_monsec(Self& incident_monsec){

    unsigned nb = 0;
    const NN_graph& nng = m_el_graph->get_nng();
    for(Vertex_iterator it = vertices_begin(); it != vertices_end(); it++){
      nb += add_boundary_edges_from_incident_monsec
	(boost::adjacent_vertices(get_graph().local_to_global(*it), nng).first,
	 boost::adjacent_vertices(get_graph().local_to_global(*it), nng).second,
	 incident_monsec,local_to_global(*it));
 
    }
    return nb;
  }

 
  //Traversals

public:

  Vertex_iterator vertices_begin()const{
    return boost::vertices(get_graph()).first;
  }  
  Vertex_iterator vertices_end()const{
    return boost::vertices(get_graph()).second;

  }
  
  Edge_iterator edges_begin()const{
    return boost::edges(get_graph()).first;
  }  
  Edge_iterator edges_end()const{
    return boost::edges(get_graph()).second;

  }   

  MM_monsec_to_edge_iterator boundary_begin(){
    return m_incident_monsec_to_edges.begin();
  }
  MM_monsec_to_edge_iterator boundary_end(){
    return m_incident_monsec_to_edges.end();
  }
  MM_monsec_to_edge_const_iterator boundary_begin()const{
    return m_incident_monsec_to_edges.begin();
  }
  MM_monsec_to_edge_const_iterator boundary_end()const{
    return m_incident_monsec_to_edges.end();
  }

  MM_monsec_to_edge_iterator boundary_begin(const Self& incident_monsec){
    return m_incident_monsec_to_edges.lower_bound(&incident_monsec);
  }
  MM_monsec_to_edge_iterator boundary_end(const Self& incident_monsec){
    return m_incident_monsec_to_edges.upper_bound(&incident_monsec);
  }

  MM_monsec_to_edge_const_iterator boundary_begin(const Self& incident_monsec)const{
    return m_incident_monsec_to_edges.lower_bound(&incident_monsec);
  }
  MM_monsec_to_edge_const_iterator boundary_end(const Self& incident_monsec)const{
    return m_incident_monsec_to_edges.upper_bound(&incident_monsec);
  }

  Interior_boundary_const_iterator interior_boundary_begin()const{
    return  
      Interior_boundary_const_iterator
      (Has_same_anchor(*this),boundary_begin(),boundary_end());
 
  }
  Interior_boundary_const_iterator interior_boundary_end()const{
    return  
      Interior_boundary_const_iterator
      (Has_same_anchor(*this),boundary_end(),boundary_end());
 
  }
  Exterior_boundary_const_iterator exterior_boundary_begin()const{
    return  
      Exterior_boundary_const_iterator
      (Has_different_anchor(*this),boundary_begin(),boundary_end());
 
  }
  Exterior_boundary_const_iterator exterior_boundary_end()const{
    return  
      Exterior_boundary_const_iterator
      (Has_different_anchor(*this),boundary_end(),boundary_end());
 
  }



  /////////////////////////////////////


  
  //Queries

public:

  bool is_incident_monsec(const Self& monsec)const{
    return std::distance(boundary_begin(monsec),
			 boundary_end(monsec)) > 0;
  }

  
  bool is_vertex_in_boundary(Vertex u, bool upper)const{
    if (boundary_begin() != boundary_end() && m_mon_sec_graph != NULL) {
      // std::cout<<" isolated "<<std::endl;
      return true;
    }

    
    MM_monsec_to_edge_const_iterator it = boundary_begin();
    //iterate over the boundary edges
    for (; it != boundary_end(); it++){
      
      Vertex u_nng = boost::source((*it).second,m_el_graph->get_nn_graph());

      assert(is_vertex(u_nng));

      Vertex v_nng = boost::target((*it).second,m_el_graph->get_nn_graph());
      
      if (u_nng != u) continue;

      //if there exists one node higher, then the node is in the upper boundary
      if (upper && m_el_graph->get_energy_of(u_nng) < m_el_graph->get_energy_of(v_nng))	  return true; 

      //if there exists one node higher than the node is not in the lower boundary
      if (!upper && m_el_graph->get_energy_of(u_nng) > m_el_graph->get_energy_of(v_nng)) return true;

    }
    //if (upper) return false;
    //else return true;
    return false;
  }
 

  bool is_vertex_in_boundary(Vertex u)const{
    assert(size()!=0 );
    if (boundary_begin() == boundary_end() ) {
      // std::cout<<" isolated "<<std::endl;
      return true;
    }

    
    MM_monsec_to_edge_const_iterator it = boundary_begin();
    //iterate over the boundary edges
    for (; it != boundary_end(); it++){
      
      Vertex u_nng = boost::source((*it).second,m_el_graph->get_nng());

      assert(is_vertex(u_nng));

      Vertex v_nng = boost::target((*it).second,m_el_graph->get_nng());
      
      if (u_nng == u) return true;
    }
    return false;
     
  }


  bool is_vertex_in_upper_boundary(Vertex v)const{
    assert(is_vertex(v));
    return is_vertex_in_boundary(v,true);
  }
  bool is_vertex_in_lower_boundary(Vertex v)const{
    assert(is_vertex(v));
    return is_vertex_in_boundary(v,false);
  }  
  //////////////////////////////////////////////////////////////////
  bool has_alpha_on_boundary_with_exterior_edge()const{
    Exterior_boundary_const_iterator it = exterior_boundary_begin();
    //iterate over the boundary edges s.t. there is an exterior edge btw curr monsec and incident monsec
    for (; it != exterior_boundary_end(); it++){
      
      Vertex u_nng = boost::source((*it).second,m_el_graph->get_nn_graph());

      assert(is_vertex(u_nng));

      Vertex v_nng = boost::target((*it).second,m_el_graph->get_nn_graph());
      
      if (u_nng == m_alpha_omega.first){
	const Self& incident_monsec = *(it->first);


	return true;}
      const Self& incident_monsec = *(it->first);

    }
    return false;
 
  }
  
  unsigned has_vertex_on_boundary_with(Vertex u,const Self & incident_monsec)const{
    bool on_boundary_with_monsec = false;

    MM_monsec_to_edge_const_iterator it = boundary_begin(incident_monsec);
    for (; it != boundary_end(incident_monsec); it++){
      
      Vertex u_nng = boost::source((*it).second,m_el_graph->get_nn_graph());

      assert(is_vertex(u_nng));

      Vertex v_nng = boost::target((*it).second,m_el_graph->get_nn_graph());
      
      if (u_nng != u) continue;
      
      on_boundary_with_monsec = true;
      
      if  (m_el_graph->get_energy_of(u_nng) > m_el_graph->get_energy_of(v_nng)) return 1;
      
      
    }

    if  (on_boundary_with_monsec) return 2;
    else return 0;
  }

  unsigned has_alpha_on_boundary_with(const Self & incident_monsec, unsigned range)const{
    unsigned is_on_boundary = has_vertex_on_boundary_with(m_alpha_omega.first,incident_monsec);
    if (is_on_boundary == 1) return 1;
    if (is_on_boundary == 2) return 2;
    if (is_on_boundary == 0) return 0; 
      

  }
  

  int get_nb_of_incident_monsec()const{
    return m_nb_of_incident_monsec;
  }

  void remove_edges_with_incident_monsec()const{

    MM_monsec_to_edge_const_iterator  itb = boundary_begin() , ite = boundary_end(*itb->first);
    while(itb != ite){
      Self& incident_monsec  = const_cast<Self&> (*(*itb).first);
      incident_monsec.erase_incident_monotonic_section(*this);

      itb = ite;

      if(itb != boundary_end()) 
	ite = boundary_end(*itb->first);
    }

  }
  void erase_incident_monotonic_section (const Self& incident_monsec){
    MM_monsec_to_edge_iterator  itb = boundary_begin(incident_monsec) , ite = boundary_end(incident_monsec);
    m_incident_monsec_to_edges.erase(itb,ite);
    assert(m_incident_monsec_to_edges.count(&incident_monsec) == 0);
    
  }


};


/////////////////////////////////////////////////////////////////////////
//! \class T_Morse_decomposition_data_structure
//!
//! \brief Data structure containing the main definitions for our algo
//!
//! \tparam MorseSample
//! \brief Model for ...
//!
//! \tparam MorseVectorField
//! \brief Model for ...
//!
//!  \tparam MorseComplex
//! \brief Model for ...
////////////////////////////////////////////////////////////////////////
template <class MorseSample, class MorseVectorField, class MorseComplex>          
class T_Morse_decomposition_data_structure
{

  /////////////////////
  //Template parameters
  /////////////////////

public:

  typedef T_Morse_decomposition_data_structure
  <MorseSample, MorseVectorField, MorseComplex> Self;

  /////////////////////
  //! \name Types
  //! @{
  /////////////////////

public:

  typedef MorseSample                                         Morse_sample;
  typedef Morse_sample*                                       Morse_sample_ptr;
  
  typedef std::set<Morse_sample_ptr>                          Morse_sample_ptr_set;
  //! \typedef Anchor
  //!
  //! \brief
  typedef T_Anchor<Morse_sample_ptr_set>                      Anchor;

  typedef T_NN_graph_traits<Morse_sample>                     NN_graph_traits;      
 
  typedef typename NN_graph_traits::Vertex                    NNG_vertex;

  typedef typename NN_graph_traits::Edge                      NNG_edge;

  typedef typename NN_graph_traits::Vertex_iterator           NNG_vertex_iterator;
  
  typedef typename NN_graph_traits::Graph                     NN_graph;

  typedef typename NN_graph_traits::Adjacency_iterator        NNG_adjacency_iterator;

  typedef std::set<NNG_vertex>                                NNG_vertex_set;
  typedef std::vector<NNG_vertex>                             NNG_vertex_vector;
  typedef T_Energy_landscape_graph_data_structure
  <Morse_sample, NN_graph_traits>                             Energy_landscape_graph; 

  //! \typedef Monotonic_section
  //!
  //! \brief 
  typedef T_Monotonic_section<Energy_landscape_graph, 
			      Anchor>                        Monotonic_section;
  
  typedef typename Monotonic_section::NN_graph               Monotonic_section_graph;


  //! \typedef Incidence_graph_traits
  typedef T_Incidence_graph_traits<Monotonic_section>        Incidence_graph_traits;

  typedef typename Incidence_graph_traits::Graph             Incidence_graph;
  typedef typename Incidence_graph_traits::Vertex            IG_vertex;
  typedef typename Incidence_graph_traits::Vertex_iterator   IG_Vertex_iterator;
  typedef typename Incidence_graph_traits::Out_edge_iterator IG_Out_edge_iterator;
  typedef typename Incidence_graph_traits::Edge_iterator     IG_Edge_iterator;
  typedef typename Incidence_graph_traits::Edge              IG_edge;
  typedef typename Incidence_graph_traits::Edge_tag          IG_edge_tag;

  //TODO: predicate sorting also by height function ????
  typedef mutable_priority_queue<IG_edge_tag, IG_edge>       IG_priority_queue;

  typedef std::vector<Incidence_graph*>                      Incidence_graph_vector;
  //! \brief Functor returning an anchor from the vertex of the incidence graph.
  struct Get_monsec_from_vertex_of_incidence_graph{
  private:    
    const Incidence_graph* m_ig;
  public:
    typedef const Monotonic_section& result_type;
    Get_monsec_from_vertex_of_incidence_graph():m_ig(NULL){}
    Get_monsec_from_vertex_of_incidence_graph(const Incidence_graph* ig):m_ig(ig){}
    result_type operator()(IG_vertex v)const{assert(m_ig != NULL);return ((*m_ig)[v].monsec);}
  };
  typedef MorseVectorField                                              Morse_vector_field;
  
  typedef typename Morse_vector_field::MVF_vertex                       MVF_vertex;
  
  typedef typename Morse_vector_field::MVF_vertex_set                   MVF_vertex_set;

  typedef typename Morse_vector_field::MVF_vertex_iterator              MVF_vertex_iterator;
  
  typedef boost::transform_iterator
  <Get_monsec_from_vertex_of_incidence_graph, 
   IG_Vertex_iterator>                                                  Monsec_in_IG_iterator;

  typedef std::multimap<Anchor, Morse_sample_ptr>                            MMap_anchor_to_sample;
  
  typedef std::multimap<Anchor, Anchor>                                  MMap_anchor_to_anchors; 

  typedef std::map<Morse_sample_ptr, Anchor >                                Map_sample_to_anchor;
  //iterators
  typedef typename MMap_anchor_to_anchors::iterator                     MMap_anchor_to_anchors_iterator;
  
  typedef typename MMap_anchor_to_sample::iterator                       MMap_anchor_to_sample_iterator;
  
  typedef typename MMap_anchor_to_sample::const_iterator                MMap_anchor_to_sample_const_iterator;

  enum Bifurcation_tag{BIF, CONF, NOT_DEF};

  /////////////////////
  //! }@
  /////////////////////

  /////////////
  //Misc Types
  /////////////

protected:
   
  /////////////////////
  //Attributes
  /////////////////////

protected:

  MMap_anchor_to_sample         m_anchor2sample;

  Map_sample_to_anchor          m_sample2anchor;

  Incidence_graph_vector        m_incidence_graph_vector;

  Energy_landscape_graph&       m_el_graph;

  std::vector<Bifurcation_tag>  m_bif_tags;

  /////////////////////
  //! \name Constructors
  //! {@
  /////////////////////

public:

  //! \fn  T_Morse_decomposition_data_structure(Energy_landscape_graph& el_graph)
  //! \brief Constructor initializing with the el_graph

  T_Morse_decomposition_data_structure(Energy_landscape_graph& el_graph) : m_el_graph(el_graph){
}

  /////////////////////
  //! }@
  /////////////////////

  /////////////////////
  //! \name Accessors
  //! @{
  /////////////////////

public:

  const Energy_landscape_graph& get_energy_landscape_graph(void)const
  {
    return m_el_graph;
  }

  Energy_landscape_graph& get_energy_landscape_graph(void)
  {
    return m_el_graph;
  }
  
  Incidence_graph& get_incidence_graph(unsigned k){
    return *(m_incidence_graph_vector[k-1]); 
  }
  const Incidence_graph& get_incidence_graph(unsigned k)const{
    return *(m_incidence_graph_vector[k-1]); 
  }
 
 
  void initialize_IG_k(){
    Incidence_graph* ig = new Incidence_graph();
    m_incidence_graph_vector.push_back(ig);
  }

  
  void initialize_bifurcation_tags(){

    m_bif_tags.resize(m_el_graph.size());
    m_bif_tags.assign(m_el_graph.size(), NOT_DEF);

  }

  void reinitialize(){
    initialize_IG_k(); 
    initialize_bifurcation_tags();
    m_anchor2sample.clear();
    m_sample2anchor.clear();

  }
 
  //accesor for maps
  MMap_anchor_to_sample_const_iterator anchor2sample_begin()const{
    return m_anchor2sample.begin();
  }
  MMap_anchor_to_sample_const_iterator anchor2sample_end()const{
    return m_anchor2sample.end();
  } 
  typename MMap_anchor_to_sample::iterator anchor2sample_begin(){
    return m_anchor2sample.begin();
  }
  typename MMap_anchor_to_sample::iterator anchor2sample_end(){
    return m_anchor2sample.end();
  } 
  const MMap_anchor_to_sample& get_anchor2sample()const{
    return m_anchor2sample;
  } 
  MMap_anchor_to_sample& get_anchor2sample(){
    return m_anchor2sample;
  }

  typename Map_sample_to_anchor::const_iterator sample2anchor_begin()const{
    return m_sample2anchor.begin();
  }
  typename  Map_sample_to_anchor::const_iterator sample2anchor_end()const{
    return m_sample2anchor.end();
  } 

  typename Map_sample_to_anchor::iterator sample2anchor_begin(){
    return m_sample2anchor.begin();
  }
  typename  Map_sample_to_anchor::iterator sample2anchor_end(){
    return m_sample2anchor.end();
  } 
  const Map_sample_to_anchor& get_sample2anchor()const{
    return m_sample2anchor;
  } 
  Map_sample_to_anchor& get_sample2anchor(){
    return m_sample2anchor;
  }
 
  Bifurcation_tag get_bifurcation_tag_of(NNG_vertex u)const{ return m_bif_tags[u];}
  
  void set_bifurcation_tag_of(NNG_vertex u, Bifurcation_tag tag){ m_bif_tags[u] = tag ;}


  IG_Vertex_iterator vertices_IG_k_begin(unsigned k)const
  {return boost::vertices(get_incidence_graph(k)).first;}
  IG_Vertex_iterator vertices_IG_k_end(unsigned k)const
  {return boost::vertices(get_incidence_graph(k)).second;}

  IG_Edge_iterator edges_IG_k_begin(unsigned k)const
  {return boost::edges(get_incidence_graph(k)).first;}
  IG_Edge_iterator edges_IG_k_end(unsigned k)const
  {return boost::edges(get_incidence_graph(k)).second;}
  
  Monsec_in_IG_iterator monsec_IG_k_begin(unsigned k)const
  {return Monsec_in_IG_iterator(boost::vertices(get_incidence_graph(k)).first, 
				Get_monsec_from_vertex_of_incidence_graph(&get_incidence_graph(k)));}
  Monsec_in_IG_iterator monsec_IG_k_end(unsigned k)const
  { return Monsec_in_IG_iterator(boost::vertices(get_incidence_graph(k)).second, 
				 Get_monsec_from_vertex_of_incidence_graph(&get_incidence_graph(k)));}
    
  Monsec_in_IG_iterator monsec_IG_k_begin(unsigned k)
  {return Monsec_in_IG_iterator(boost::vertices(get_incidence_graph(k)).first, 
				Get_monsec_from_vertex_of_incidence_graph(&get_incidence_graph(k)));}
  Monsec_in_IG_iterator monsec_IG_k_end(unsigned k)
  { return Monsec_in_IG_iterator(boost::vertices(get_incidence_graph(k)).second, 
				 Get_monsec_from_vertex_of_incidence_graph(&get_incidence_graph(k)));}
  
  Monotonic_section& get_monotonic_section_from_node(IG_vertex u, unsigned k){
    return (get_incidence_graph(k)[u].monsec);
  }
  const Monotonic_section& get_monotonic_section_from_node(IG_vertex u, unsigned k)const{
    return get_incidence_graph(k)[u].monsec;
  }
  
  void get_global_thickening(unsigned k, NN_graph& global_thickening, bool from_edges)const{

    IG_Vertex_iterator  vit = vertices_IG_k_begin(k);
    for(; vit != vertices_IG_k_end(k); vit++){

      add_vertices_to_global_thickening(global_thickening,*vit,k);

      if (from_edges)
	set_tag_of_interior_edges_of_global_thickening(global_thickening, *vit, k);
    }
    
    IG_Edge_iterator  eit = edges_IG_k_begin(k);

      if (from_edges)

	for(; eit != edges_IG_k_end(k); eit++)
	  set_tag_of_boundary_edges_of_global_thickening(global_thickening, *eit, k);
    
  }
  unsigned get_maximal_index()const{
    return m_incidence_graph_vector.size();}
  /////////////////////
  //! }@
  /////////////////////

  /////////////////////
  //! \name Modifiers
  //! @{
  /////////////////////

public:
  void link_sample_to_anchor(Morse_sample_ptr s, Anchor& a){

    assert(m_anchor2sample.size() == m_sample2anchor.size());

    m_anchor2sample.insert(make_pair(a, s));    

    if(m_sample2anchor.find(s) == m_sample2anchor.end()){

    m_sample2anchor.insert(make_pair(s, a));
    
    assert(m_anchor2sample.size() == m_sample2anchor.size());
    
    }
    
    else 
      m_sample2anchor[s] = a;

  } 


void change_anchor_of_sample(Morse_sample_ptr s, const Anchor& source, Anchor& destination){

  bool found = false;

  for(typename MMap_anchor_to_sample::iterator 
	mmit = m_anchor2sample.lower_bound(source);
      mmit != m_anchor2sample.upper_bound(source); mmit++){
    // vertices.push_back(mmit->second);
    // if (mmit->second != v) continue;
    found = true;
    if (mmit->second == s) { m_anchor2sample.erase(mmit); break;}
    // else mmit++;
}  
  if (found) 
    {m_anchor2sample.insert(make_pair(destination,s));
      m_sample2anchor[s] = destination;}
 
}
void swap_vertices_btw_anchors(Anchor& a , Anchor& b){

  int nb_a = m_anchor2sample.count(a);
  // std::cout << "Size of a: " << nb_a << std::endl;

  unsigned size = m_anchor2sample.size();
  
  std::vector<Morse_sample_ptr> samples;
  for(typename MMap_anchor_to_sample::iterator 
	mmit = m_anchor2sample.lower_bound(a);
      mmit != m_anchor2sample.upper_bound(a); mmit++)
    samples.push_back(mmit->second);

  m_anchor2sample.erase(a);

  for(unsigned i = 0; i < samples.size(); i++)
    m_anchor2sample.insert(make_pair(b,samples[i]));

  for(unsigned i = 0; i < samples.size(); i++)
    m_sample2anchor[samples[i]] = b;

  
  // std::cout<<"Swaping done"<<std::endl;

}
bool is_open_anchor(const Anchor& a, const NN_graph& thickening){

  typename MMap_anchor_to_sample::const_iterator mmib = m_anchor2sample.lower_bound(a), mmie = m_anchor2sample.upper_bound(a); 
  assert(mmib != mmie);

  // std::cout<<"Nb of vertices associated to anchor a"<<distance(mmib, mmie)<<std::endl;

  if  (m_anchor2sample.count(a) < 3) return true;

  for (; mmib != mmie ; mmib++){   

    NNG_vertex_vector adjacent_nodes;

    NNG_vertex u_global = (mmib->second)->get_ii();

    NNG_vertex u_local = thickening.global_to_local(u_global);

    m_el_graph.get_neighbours_of(u_local, thickening, std::back_inserter(adjacent_nodes));
    
    assert (adjacent_nodes.size() !=0);

    unsigned same_anchor_neighbours = 0;
    unsigned bifurcating_neighbours = 0;

      typename NNG_vertex_vector::const_iterator aib = adjacent_nodes.begin() ,aie = adjacent_nodes.end();

      for (; aib != aie ; aib++){
	
	NNG_vertex v_global = thickening.local_to_global(*aib);

	Morse_sample_ptr sample_v = m_el_graph.get_sample_of(v_global);

	typename Map_sample_to_anchor::iterator mib = m_sample2anchor.find(sample_v);

	if( mib == m_sample2anchor.end()){ 
	  continue;
	}
        bifurcating_neighbours++;
	if( mib->second == a) same_anchor_neighbours++;
      }
      if (same_anchor_neighbours == bifurcating_neighbours ) return false;

  }
  return true;

}  
  IG_vertex add_vertex_in_IG_k(Monotonic_section& monsec, unsigned k){
      
    assert(k <= m_incidence_graph_vector.size());
    IG_vertex u = boost::add_vertex(get_incidence_graph(k)); 
    monsec.set_tag(Monotonic_section::NOT_TREATED);
    get_incidence_graph(k)[u].monsec = monsec;
      
    return u;
  }
  IG_edge add_edge_in_IG_k(IG_vertex u, IG_vertex v, unsigned k){
    return boost::add_edge(u, v, get_incidence_graph(k)).first;
  } 
  void erase_vertex_in_IG_k(IG_vertex u, unsigned k){
    boost::remove_vertex(u, get_incidence_graph(k));
  }
  void erase_edge_in_IG_k(IG_vertex u, IG_vertex v, unsigned k){
    boost::remove_edge(u, v, get_incidence_graph(k));
  }
  bool is_isolated_in_incidence_graph_k(IG_vertex u,unsigned k)const{
    return (boost::out_edges(u,get_incidence_graph(k)).first == boost::out_edges(u,get_incidence_graph(k)).second);
  }
  void add_vertices_to_global_thickening(NN_graph& global_thickening, IG_vertex u, unsigned k)const{
    //  if (is_isolated_in_incidence_graph_k(u,k)) return;
    const Monotonic_section& monsec = get_monotonic_section_from_node(u,k);

    for(typename Monotonic_section::Vertex_iterator it = monsec.vertices_begin(); it != monsec.vertices_end(); it++){
      NNG_vertex u_global =  monsec.get_graph().local_to_global(*it);
      // std::cout<<"Vertex in global: "<<u_global<<std::endl;
      if (global_thickening.find_vertex(u_global).second) continue;
      NNG_vertex v = boost::add_vertex(u_global,global_thickening);
      //std::cout<<"Vertex in global: "<<v<<std::endl;

    }
    // std::cout<<"Global_thick:"<<boost::num_vertices(global_thickening)<<std::endl;
    //  std::cout<<"Global_thick edges:"<<boost::num_edges(global_thickening)<<std::endl;
    //  std::cout<<"Global_thick edges in monsec:"<<boost::num_edges(monsec.get_graph())<<std::endl;
    // std::cout<<"Global_thick vertices in monsec:"<<boost::num_vertices(monsec.get_graph())<<std::endl;

  }
  void set_tag_of_interior_edges_of_global_thickening(NN_graph& global_thickening, IG_vertex u, unsigned k)const{
    // if (is_isolated_in_incidence_graph_k(u,k)) return;

    const Monotonic_section& monsec = get_monotonic_section_from_node(u,k);
    for(typename Monotonic_section::Edge_iterator it = monsec.edges_begin(); it != monsec.edges_end(); it++){
      NNG_edge e =  monsec.get_graph().local_to_global(*it);

      NNG_edge e_gt = global_thickening.global_to_local(e);
      NNG_vertex u = boost::source(e, m_el_graph.get_nn_graph());
      NNG_vertex v = boost::target(e, m_el_graph.get_nn_graph());
      //if(boost::edge(u, v, global_thickening).second)
      //{
      //  e_gt = boost::edge(u, v, global_thickening).first;
      // std::cout <<"Edge: "<<e_gt<<std::endl;
      //+-

      // global_thickening[e_gt].flow_tag = true;
      // _psg_ds.set_flow_tag_of_edge(e, true , &global_thickening);
     

    }

    for(typename Monotonic_section::MM_monsec_to_edge_const_iterator 
	  ibit = monsec.boundary_begin(); 
	ibit != monsec.boundary_end(); ibit++)
      {
	//std::cout<<(ibit->first)->get_anchor()<<"& "<<monsec.get_anchor()<<std::endl;
	if ((ibit->first)->get_anchor() != monsec.get_anchor() ) continue; 
	//  }

    // for(typename Monotonic_section::Interior_boundary_const_iterator 
    // 	  ibit = monsec.interior_boundary_begin(); 
    // 	ibit != monsec.interior_boundary_end(); ibit++){
      
	NNG_edge e = ibit->second;

	NNG_vertex u = boost::source(e, m_el_graph.get_nn_graph());
	NNG_vertex v = boost::target(e, m_el_graph.get_nn_graph());
	NNG_edge e_gt = global_thickening.global_to_local(e);
	std::pair<NNG_vertex, bool> p1 = global_thickening.find_vertex(u);
	std::pair<NNG_vertex, bool> p2 = global_thickening.find_vertex(v);

       if (p2.second && p1.second){
	 NNG_edge e_gt = global_thickening.global_to_local(e);

	 //	 NNG_edge e_gt = boost::edge(u, v, global_thickening).first ;
	 global_thickening[e_gt].flow_tag = true;}
	 // }
      

    }


  }
  void set_tag_of_boundary_edges_of_global_thickening(NN_graph& global_thickening, IG_edge e_ig, unsigned k)const{
    const Monotonic_section& monsec1 = get_monotonic_section_from_node(source(e_ig,get_incidence_graph(k)),k);
    const Monotonic_section& monsec2 = get_monotonic_section_from_node(target(e_ig,get_incidence_graph(k)),k);
    //  if (get_incidence_graph(k)[e_ig].tag == Incidence_graph_traits::NON_HIERARCHICAL|| get_incidence_graph(k)[e_ig].tag == Incidence_graph_traits::H_NON_I ) return;
    //  || get_incidence_graph(k)[e_ig].tag == Incidence_graph_traits::H_NON_I
    //ATTENTION H_NON_I no edge has the flow tag true;
    if (get_incidence_graph(k)[e_ig].tag == Incidence_graph_traits::I_NON_H) 
      set_i_non_h_boundary_edges_tag
	(global_thickening,source(e_ig,get_incidence_graph(k)),target(e_ig,get_incidence_graph(k)),k);
    if (get_incidence_graph(k)[e_ig].tag == Incidence_graph_traits::CANONICAL ) 
      set_exterior_boundary_edges_tag
	(global_thickening,source(e_ig,get_incidence_graph(k)),target(e_ig,get_incidence_graph(k)),k); 
    if (get_incidence_graph(k)[e_ig].tag == Incidence_graph_traits::COMPOSITE) 
      set_exterior_boundary_edges_tag
	(global_thickening,source(e_ig,get_incidence_graph(k)),target(e_ig,get_incidence_graph(k)),k); 
    //  if (get_incidence_graph(k)[e_ig].tag == Incidence_graph_traits::H_NON_I) 
    //set_exterior_boundary_edges_tag
    //	(global_thickening,source(e_ig,get_incidence_graph(k)),target(e_ig,get_incidence_graph(k)),k);
    //   if (get_incidence_graph(k)[e_ig].tag == Incidence_graph_traits::NON_HIERARCHICAL) 
    //   set_exterior_boundary_edges_tag
    //(global_thickening,source(e_ig,get_incidence_graph(k)),target(e_ig,get_incidence_graph(k)),k);

  }
  void set_i_non_h_boundary_edges_tag(NN_graph& global_thickening,IG_vertex u,IG_vertex v,unsigned k)const{
    const Monotonic_section& m1 = get_monotonic_section_from_node(u,k);
    const Monotonic_section& m2 = get_monotonic_section_from_node(v,k);
   	   
    bool m1_inferior_with_inclusion_m2 = (m1.get_anchor().size()<m2.get_anchor().size());
    // set_exterior_boundary_edges_tag(global_thickening,u,v,k);
    IG_vertex inf = m1_inferior_with_inclusion_m2 ? u : v;
    IG_Out_edge_iterator oeib = boost::out_edges(inf,get_incidence_graph(k)).first , 
      oeie  = boost::out_edges(inf,get_incidence_graph(k)).second;
    for (; oeib != oeie; oeib++){
      if (get_incidence_graph(k)[*oeib].tag == Incidence_graph_traits::NON_HIERARCHICAL)
	set_exterior_boundary_edges_tag
	(global_thickening,inf,target(*oeib,get_incidence_graph(k)),k); 	
	//	&& _psg_ds.get_energy_of_nng(u) > _psg_ds.get_energy_of_nng(v))
// 	global_thickening[e_gt].flow_tag = true;
//       else if (!m1_inferior_with_inclusion_m2 && _psg_ds.get_energy_of_nng(u) <_psg_ds.get_energy_of_nng(v))
// 	global_thickening[e_gt].flow_tag = true;
     
    }
}
  void set_exterior_boundary_edges_tag(NN_graph& global_thickening,IG_vertex u,IG_vertex v,unsigned k)const{
    const Monotonic_section& m1 = get_monotonic_section_from_node(u,k);
    const Monotonic_section& m2 = get_monotonic_section_from_node(v,k);
   
    bool m1_inferior_with_inclusion_m2 = (m1.get_anchor().size()<m2.get_anchor().size());
    for(typename Monotonic_section::MM_monsec_to_edge_const_iterator itm = m1.boundary_begin(m2); 
	itm != m1.boundary_end(m2); itm++){
      NNG_edge e = itm->second;
      NNG_edge e_gt = global_thickening.global_to_local(e);
      NNG_vertex u = boost::source(e, m_el_graph.get_nn_graph());
      NNG_vertex v = boost::target(e, m_el_graph.get_nn_graph());
      //      if (m1_inferior_with_inclusion_m2 && _psg_ds.get_energy_of_nng(u) < _psg_ds.get_energy_of_nng(v))
	global_thickening[e_gt].flow_tag = true;
	//else if (!m1_inferior_with_inclusion_m2 && _psg_ds.get_energy_of_nng(u) > _psg_ds.get_energy_of_nng(v))
	//global_thickening[e_gt].flow_tag = true;
     
    }
}
   void set_non_hierarchical_boundary_edges_tag(NN_graph& global_thickening,const Monotonic_section& m1,const Monotonic_section& m2)const{
    bool m1_inferior_with_inclusion_m2 = (m1.get_anchor().size()<m2.get_anchor().size());
    for(typename Monotonic_section::MM_monsec_to_edge_const_iterator itm = m1.boundary_begin(m2); 
	itm != m1.boundary_end(m2); itm++){
      NNG_edge e = itm->second;
      NNG_edge e_gt = global_thickening.global_to_local(e);
      NNG_vertex u = boost::source(e, m_el_graph.get_nn_graph());
      NNG_vertex v = boost::target(e, m_el_graph.get_nn_graph());
      //      if (m1_inferior_with_inclusion_m2 && _psg_ds.get_energy_of_nng(u) < _psg_ds.get_energy_of_nng(v))
	global_thickening[e_gt].flow_tag = true;
	//else if (!m1_inferior_with_inclusion_m2 && _psg_ds.get_energy_of_nng(u) > _psg_ds.get_energy_of_nng(v))
	//global_thickening[e_gt].flow_tag = true;
     
    }
}

  void get_critical_monsec_downstream(IG_vertex u,unsigned k,NNG_vertex_set& alpha_set)const{
    IG_Out_edge_iterator oeib = boost::out_edges(u,get_incidence_graph(k)).first , 
      oeie  = boost::out_edges(u,get_incidence_graph(k)).second;
    for(; oeib != oeib ; oeib++){
      IG_vertex u = boost::target(*oeib, get_incidence_graph(k));
      const Monotonic_section& M2 = get_monotonic_section_from_node(u,k);

      if (get_incidence_graph(k)[*oeib].tag == Incidence_graph_traits::COMPOSITE)
	alpha_set.insert(M2.get_alpha());
    }

  }
  void set_k_omega_minus_of_vertices(IG_vertex u, unsigned k)const{
    const Monotonic_section& M1 = get_monotonic_section_from_node(u,k);

    for(typename Monotonic_section::Vertex_iterator it = M1.vertices_begin(); it != M1.vertices_end(); it++){
      
      NNG_vertex nng_v = M1.get_graph().local_to_global(*it);
      assert(false);
      // if (M1.get_tag() == Monotonic_section::CRITICAL)
      // 	m_el_graph.get_nn_graph()[nng_v].index_to_omega_minus_map.push_back(M1.get_alpha());
      if (M1.get_tag() == Monotonic_section::STICK){
	NNG_vertex_set alpha_set;
	get_critical_monsec_downstream(u,k,alpha_set);
	assert(false);
	// for (typename NNG_vertex_set::iterator it = alpha_set.begin(); it != alpha_set.end(); it++)
	//   m_el_graph.get_nn_graph()[nng_v].index_to_omega_minus_map.push_back(*it);

      }
  
    }
  }
  template <class InputIterator>
  const Monotonic_section*
  get_monotonic_section_containing_nng_vertex(InputIterator begin,
					      InputIterator end,
					      NNG_vertex v,
					      NNG_vertex& u)const{
    
    for(InputIterator it = begin; it != end; it++)
      if((*it).is_vertex(v)){
	u = (*it).get_vertex(v);
	const Monotonic_section& monsec = *it;
	return &monsec;
      }
      

    return NULL;
  }

  
  const Monotonic_section* 
  get_monotonic_section_containing_nng_vertex(NNG_vertex v,int k, NNG_vertex& u)const{


    const Monotonic_section* monsec = get_monotonic_section_containing_nng_vertex
      (monsec_IG_k_begin(k),monsec_IG_k_end(k),
       v, u);
      
    if(monsec != NULL) return monsec;
  

    return NULL;
  }

  //todo: height correct

  bool height_relation_condition(const Monotonic_section& M1, const Monotonic_section& M2)const{
    bool alpha2_on_boundary = M2.has_alpha_on_boundary_with_exterior_edge();

    if (!alpha2_on_boundary) return false;
  
    if (M2.has_alpha_on_boundary_with(M1,0) == 1) return true;
    if (M2.has_alpha_on_boundary_with(M1,0) == 2) return false;
    if (M2.has_alpha_on_boundary_with(M1,0) == 0) return false;
  
  
    typename Monotonic_section::MM_monsec_to_edge::const_iterator mmib = M1.boundary_begin(M2), mmie = M1.boundary_end(M2);
    for (; mmib != mmie; mmib++){

      //  if ()
      NNG_edge e = mmib->second;
      if (!M1.is_vertex_in_upper_boundary(boost::source(e,m_el_graph.get_nn_graph())) &&
	  !M2.is_vertex_in_lower_boundary(boost::target(e,m_el_graph.get_nn_graph())))return false; 
    }
  
    if (M2.has_alpha_on_boundary_with_exterior_edge()) return true;
    else return false;

  }


  

 typename Incidence_graph_traits::Edge_tag 
 classify_edge_of_incidence_graph(IG_vertex u, IG_vertex v, unsigned k){
  
 Monotonic_section& M1 = get_monotonic_section_from_node(u,k);
 Monotonic_section& M2 = get_monotonic_section_from_node(v,k);

 Anchor& a1 = M1.get_anchor();
 Anchor& a2 = M2.get_anchor();

  bool u_inferior_v_with_inclusion = is_included_in(a1, a2);
  bool v_inferior_u_with_inclusion = is_included_in(a2, a1);


  bool u_inferior_v_with_height = height_relation_condition(M1,M2);
  bool v_inferior_u_with_height = height_relation_condition(M2,M1);

  if((u_inferior_v_with_inclusion && u_inferior_v_with_height) ||
     (v_inferior_u_with_inclusion && v_inferior_u_with_height)){
    //std::cout<<"@CANONICAL EDGE: "<<a1<<"@"<<a2;

    return Incidence_graph_traits::CANONICAL;
  }
  else if((u_inferior_v_with_inclusion && v_inferior_u_with_height) ||
	  (v_inferior_u_with_inclusion && u_inferior_v_with_height)){
    if(a1.size() > a2.size()) {
      //   M1.set_tag(Monotonic_section::FORK); 
      M2.set_tag(Monotonic_section::STICK);
    }
    else {
      // M2.set_tag(Monotonic_section::FORK); 
      M1.set_tag(Monotonic_section::STICK);
    }
    //  std::cout<<"@COMPOSITE EDGE: "<<a1<<"@"<<a2;

    return Incidence_graph_traits::COMPOSITE;

    }
   else if(!u_inferior_v_with_inclusion && 
	  !v_inferior_u_with_inclusion && 
	  !u_inferior_v_with_height&&
	  !v_inferior_u_with_height){
     //  std::cout<<"@NON_HIERARCHICAL EDGE: "<<a1<<"@"<<a2;

    return Incidence_graph_traits::NON_HIERARCHICAL;}
  else if( !u_inferior_v_with_inclusion &&
	   !v_inferior_u_with_inclusion &&
	   (u_inferior_v_with_height ||
	    v_inferior_u_with_height )){
    // std::cout<<"H_NON_I EDGE: "<<a1<<"@"<<a2;

    return Incidence_graph_traits::H_NON_I;}
  else if( (u_inferior_v_with_inclusion ||
	   v_inferior_u_with_inclusion) &&
	   !u_inferior_v_with_height &&
	   !v_inferior_u_with_height){
    //  std::cout<<"I_NON_H EDGE: "<<a1<<"@"<<a2;

    return Incidence_graph_traits::I_NON_H;}
  // std::cout<<"#what???:"<< u_inferior_v_with_inclusion<<v_inferior_u_with_inclusion<< u_inferior_v_with_height<<v_inferior_u_with_height<<std::endl;
  return Incidence_graph_traits::NOT_DEF;
}
  ////////////////////////////////////////////////////////////////////////////////

      

void construct_boundary_edges(IG_Vertex_iterator begin,
			      IG_Vertex_iterator end, unsigned k)
{
  for(IG_Vertex_iterator it = begin; it != end; it++)
    {
      Monotonic_section& M1 = get_monotonic_section_from_node(*it, k);
      IG_Vertex_iterator jt  = it; jt++;
      for(jt; jt != end; jt++)
	{
	  Monotonic_section& M2 = get_monotonic_section_from_node(*jt, k);
	  unsigned nb = 
	    M1.construct_boundary_edges_with_monsec(M2);
	  if(nb > 0){
	    if (!is_edge_in_IG_k(*it, *jt, k) && M1.get_anchor()!= M2.get_anchor()){
	      
	      IG_edge e = add_edge_in_IG_k(*it, *jt, k);
	      get_incidence_graph(k)[e].tag = classify_edge_of_incidence_graph(*it, *jt, k);
	      //   std::cout<<"NB of boundary vertices: "<<nb<<" edge tag" <<get_incidence_graph(k)[e].tag<<std::endl;
	    } 
	  }
	}  
    }

}

void process_non_hierarchical_edge(IG_edge e, 
				   IG_priority_queue& pq, unsigned k){
  erase_edge_in_IG_k(e,k);
}
  //todo:revisit the JUNK stuff
void process_I_NON_H_edge(IG_edge e, 
			      IG_priority_queue& pq){ 
  set_edge_tag(Incidence_graph_traits::JUNK);
}

void process_H_NON_I_edge(IG_edge e, 
			      IG_priority_queue& pq){
  set_edge_tag(Incidence_graph_traits::JUNK);
}

void process_composite_edge(IG_edge e, IG_priority_queue& pq, unsigned k){
  //remove node u and incident edges from incidence graph and priority queue
   IG_vertex u = target(e,get_incidence_graph(k));
   IG_Edge_iterator u_itb = out_edges(u, get_incidence_graph(k)).first;
   IG_Edge_iterator u_ite = out_edges(u, get_incidence_graph(k)).second;
  for(; u_itb != u_ite; u_itb++) pq.erase(*u_itb);
  clear_vertex(u, get_incidence_graph(k));
  remove_vertex(u, get_incidence_graph(k));

  //remove node v and incident edges from incidence graph and priority queue
  IG_vertex v = source(e, get_incidence_graph(k));
  IG_Edge_iterator 
    v_itb = out_edges(v, get_incidence_graph(k)).first;
  IG_Edge_iterator 
    v_ite = out_edges(v, get_incidence_graph(k)).second;
  for(; v_itb != v_ite; v_itb++) pq.erase(*v_itb);
  clear_vertex(v,get_incidence_graph(k));
  remove_vertex(v, get_incidence_graph(k));
}


public:


  /////////////////////
  //! }@
  /////////////////////

  /////////////////////s
  //! \name Queries
  //! @{
  /////////////////////

public:

  
  bool is_edge_in_IG_k(IG_vertex u, IG_vertex v, unsigned k){
    return boost::edge(u,v,get_incidence_graph(k)).second;
  } 

  bool is_included_in(const Anchor& u, const Anchor& v)const {
    unsigned match =0;
    typename Anchor::iterator ib_u,ib_v;
    for(ib_v= v.begin();ib_v != v.end();ib_v++){
      for(ib_u= u.begin();ib_u != u.end();ib_u++){
	if (*ib_u == *ib_v) match++;
      }
    }
    return (match == u.size() && u.size() != v.size());
  }


};


#endif
  
