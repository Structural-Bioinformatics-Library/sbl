#ifndef _MORSE_DECOMPOSITION_HPP_
#define _MORSE_DECOMPOSITION_HPP_

#include <iostream>
#include <set>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/subgraph.hpp> 
#include <boost/graph/properties.hpp>
#include <boost/tuple/tuple.hpp>
#include <boost/progress.hpp>
#include "Morse_decomposition_data_structure.hpp"
/*****************************************************************************//**

\file Morse_decomposition.hpp
\brief Contains classes T_Morse_decomposition

**********************************************************************************/


template <class MorseSample, class MorseVectorField, class MorseComplex> class T_Morse_decomposition;
/*****************************************************************************//**

 \class T_Morse_decomposition

 \brief Algo to compute the critical points and the connections btw them.
  Takes as input a Energy landscape Graph data structure and builds the MorseVectorField 

 \tparam
**********************************************************************************/


template <class MorseSample, class MorseVectorField, class MorseComplex>
class T_Morse_decomposition{


public:

  //! Internal machinery types
  typedef T_Morse_decomposition_data_structure<MorseSample, MorseVectorField, MorseComplex>                          
                                                                        MD_DS;

  typedef typename MD_DS::Anchor                                        Anchor;

  typedef typename Anchor::Is_included_anchor                           Is_included_anchor;

  typedef typename MD_DS::Monotonic_section                             Monotonic_section;
 
  typedef std::list< Anchor>                                            Anchors_list;  

  typedef std::set<Anchor>                                              Anchors_set;


  //! Input specific types 


  typedef MorseSample                                                   Morse_sample;
  
  typedef Morse_sample*                                                 Morse_sample_ptr;
  
  typedef typename MD_DS::Energy_landscape_graph                        Energy_landscape_graph;  

  typedef typename MD_DS::NN_graph                                      NN_graph;

  typedef typename MD_DS::NNG_vertex                                    NNG_vertex;

  typedef typename MD_DS::NNG_edge                                      NNG_edge;
                  
  typedef typename MD_DS::NNG_vertex_iterator                           NNG_vertex_iterator;

    
  typedef std::vector<NNG_vertex>                                       NNG_vertex_vector;

  typedef std::vector<Morse_sample*>                                    Morse_sample_ptr_vector;

  typedef std::set<Morse_sample*>                                       Morse_sample_ptr_set;

  typedef NN_graph                                                      NNG_subgraph;

  typedef typename MD_DS::NNG_adjacency_iterator                        NNG_adjacency_iterator;

  typedef typename MD_DS::NN_graph_traits                               NN_graph_traits;

  
  //! Output specific types

  typedef MorseVectorField                                              Morse_vector_field;
  
  typedef typename Morse_vector_field::MVF_vertex                       MVF_vertex;
  
  typedef typename Morse_vector_field::MVF_vertex_set                   MVF_vertex_set;

  typedef typename Morse_vector_field::MVF_vertex_iterator              MVF_vertex_iterator;

  
  typedef MorseComplex                                                  Morse_complex;            

  typedef typename Morse_complex::HD_cp_layer_iterator                  HD_cp_layer_iterator;

  typedef typename Morse_complex::HD_cp_child_iterator                  HD_cp_child_iterator;
  
  

  
  
  /////////////////////
  //Attributes
  /////////////////////

protected:

  //! Input data structure 
  Energy_landscape_graph& m_el_graph;

  //! Output data structure containing the Hasse diagram of critical points
  Morse_complex& m_morse_complex;
  
  //! Output data structure containing the gradient vector field, refined in the cours of the algorithm
  Morse_vector_field& m_morse_vector_field;
  
  //! Internal data structure, used to define internal types like anchors, monotonic section, the graph of incidences
  MD_DS m_md_ds;
  

  //general parameters
  //! The maximal index for which the search of critical points is sought
  unsigned m_maximal_index;
  
  //! The dimension of the considered metric space
  unsigned m_dim;

  char m_gradient_opt;

  //! Parameter that indicates whether a refinement should be performed on the set of critical points detected
  bool m_remove_spurious;

  //current index treated , initialized at 1
  unsigned m_k;

public:

  /////////////////////
  //! \name Constructors
  //! @{
  /////////////////////

  T_Morse_decomposition(Energy_landscape_graph& el_graph, Morse_complex& morse_complex, Morse_vector_field& morse_vector_field, unsigned maximal_index, bool remove_spurious):
    m_el_graph(el_graph), 
    m_morse_complex(morse_complex),
    m_morse_vector_field(morse_vector_field),
    m_maximal_index(maximal_index),
    m_dim(m_el_graph.get_dimension()),
    m_k(1), 
    m_md_ds(el_graph),
    m_gradient_opt('n'),
    m_remove_spurious(remove_spurious)
  {
    initialize_morse_vector_field();
    compute_ms_decomposition();

  }
  // T_Morse_decomposition(){}

  /////////////////////
  //! \name Accessors
  //! @{
  /////////////////////
public:

  const Morse_complex& get_morse_complex()const {return m_morse_complex;}
  Morse_complex& get_morse_complex(){return m_morse_complex;}

  const Morse_vector_field& get_morse_vector_field()const {return m_morse_vector_field;}
  Morse_vector_field& get_morse_vector_field() {return m_morse_vector_field;}

  const MD_DS& get_md_ds()const {return m_md_ds;}

  MD_DS& get_md_ds(){return m_md_ds;}


  

  /////////////////////
  //! \name Modifiers
  //! @{
  /////////////////////
  void set_dim(unsigned i){
    m_dim = i;
  }
  void set_maximal_index(unsigned i){
    m_maximal_index = i;
  }
  void set_remove_spurious(bool r){
    m_remove_spurious= r;
  }
  
  
  /////////////////////
  //! \name Algo -- Upper layer
  //! @{
  /////////////////////
  //! \fn compute_ms_decomposition()
  //! 
  //! \brief main algorithm to compute critical points , thickenings and the  hasse diagram of critical points H_c  
  void compute_ms_decomposition();


  /////////////////////
  //! \name Algo -- Intermediate layer
  //! @{  /////////////////////
  //! \fn   void initialize_morse_vector_field(void)
  //! 
  //! \brief init the morse vectorfield  
  void initialize_morse_vector_field(void);
  template <class InputIterator>
  void initialize_morse_vector_field_edges(InputIterator begin, InputIterator end);
  template <class InputIterator>
  void update_morse_vector_field_edges(InputIterator begin, InputIterator end, NNG_subgraph& global_thick_k);
  template <class InputIterator>
  void refine_morse_vector_field_edges(InputIterator begin, InputIterator end, NNG_subgraph& global_thick_k);

  /////////////////////
  //! \fn identify_saddles_of_index(const NNG_subgraph& global_thick_k_1,NNG_subgraph& global_thick_k)
  //! 
  //! \brief takes as input the k-1 global thickening and computes the k global thickening 
  void identify_saddles_of_index(const NNG_subgraph& global_thick_k_1,NNG_subgraph& global_thick_k);
  /////////////////////
  //! \fn compute_bifurcating_samples_set(const NNG_subgraph& global_thick_k_1)
  //! 
  //! \brief computes the thickenings vertex sets by computing the k-order bifurcations wrt to the flow in the k-1 global thickening
  void compute_bifurcating_samples_set(const NNG_subgraph& global_thick_k_1);

  void  construct_IG();
  void  simplify_IG_and_construct_layer_L_k();
  void  process_IG_edges();

  /////////////////////
  //! \fn construct_and_link_layer_in_HD_cp()
  //! 
  //! \brief iterates over the list of k-local thickenings and stores into the hasse diagram of cpts the local minima of the  //! thickenings having an critical anchor and their connection to k-1 layer
  ///!  Note that for the moment the global_thick_k is passed in order to remove the spurious mins on the global thick. This will be removed uppon fixing a strategy for removing the spurious.

  void construct_and_link_layer_in_HD_cp();

  /////////////////////
  //! \name Algo -- Lower layer
  //! \fn compute_anchor_of(NNG_vertex v,const NNG_subgraph& local_thickening)
  //! 
  //! \brief for a PSG vertex check if it's a bifurcation node wrt to k-1 cpts(attention: bifurcation edge has to have been a bif at k-2 level also) and outputs the anchor
  void compute_anchor_of(NNG_vertex v,const NNG_subgraph& local_thickening);
  void compute_anchor_t_0_of(NNG_vertex v);

  /////////////////////
  //! \fn reassign_vertices_in_open_anchors(const NNG_subgraph& local_thickening)
  //! 
  //! \brief reassign nodes in thickenings of open anchors to closed anchors
  void reassign_vertices_in_open_anchors(const NNG_subgraph& local_thickening);
  /////////////////////
  //! \fn fill_local_thickening(InputIterator ib, InputIterator ie, NNG_subgraph& local_thickening)
  //! 
  //! \brief iterates over the thickening vertex set associated to an anchor and fills in the graph of a thickening (type) 
  template<class InputIterator>
  void fill_local_thickening(InputIterator ib, InputIterator ie, NNG_subgraph& local_thickening);
  /////////////////////
  //! \fn  compute_monotonic_sections_of_local_thickening(const NNG_subgraph& local_thickening, Anchor& a,const NNG_subgraph& global_thickening)
  //! 
  //! \brief  computes the mins of a local thick and sets the (min, max) pairs in the thickening (type); also outputs the set of mins and maxs;
  void compute_monotonic_sections_of_local_thickening(const NNG_subgraph& local_thickening, Anchor& a, const NNG_subgraph& global_thickening);
  /////////////////////
  void compute_mins_of_thickening(NNG_subgraph& global_thickening)
  {
    assert(false);
  }
  bool is_min_of_global_thickening(NNG_vertex u)
  {
    assert(false);
    return false;
  }
  //! \fn is_linker_monotonic_section(const Monotonic_section& ms,const NNG_subgraph& global_thickening); 
  //! 
  //! \brief checks if all samples except the lower boundary ones in a monotonic sections are confluence samples
  bool is_linker_monotonic_section(const Monotonic_section& ms, const NNG_subgraph& global_thickening);    
  //bool is_open_monotonic_section(const Monotonic_section& M);
  void construct_layer_of_minima_in_HD_cp();
  /////////////////////
  //! \name Algo -- Utilitaries & Queries
  //! @{
  /////////////////////		
  bool height_relation_condition(const Monotonic_section& M1, const Monotonic_section& M2)const;

  int get_nb_vertices_associated_to(Anchor& a);	    
  bool is_vertex_in_boundary(const Monotonic_section& ms, NNG_vertex v, const NNG_subgraph& thickening);

};
template <class MorseSample, class MorseVectorField, class MorseComplex>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
compute_ms_decomposition(){
  std::cout<< "++Computing Morse decomposition:"<<std::endl;
  construct_layer_of_minima_in_HD_cp();


  NNG_subgraph global_thick_k_1 = m_el_graph.get_nn_graph();
  //  std::cout<<"k index sought: "<<m_k<<" "<<m_maximal_index<<std::endl;
  for (;m_k < m_maximal_index+1  ;m_k++){
    std::cout<<"++++Looking for index "<<m_k<<" saddles:"<<std::endl;
    // std::cout<<"k index sought: "<<m_k<<" "<<m_maximal_index<<std::endl;
    NNG_subgraph& global_thick_k = m_el_graph.create_nng_subgraph();
    identify_saddles_of_index(global_thick_k_1,global_thick_k);
    update_morse_vector_field_edges(m_el_graph.vertices_begin(global_thick_k),
			      m_el_graph.vertices_end(global_thick_k),
			      global_thick_k);
    construct_and_link_layer_in_HD_cp(); 
    global_thick_k_1 = global_thick_k;

  }
  std::cout<< "--Computed Morse decomposition"<<std::endl;

}
template <class MorseSample, class MorseVectorField, class MorseComplex>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
initialize_morse_vector_field(void){
    
  m_morse_vector_field.initialize_vertices
    (m_el_graph.samples_ptr_begin(),
    m_el_graph.samples_ptr_end());

  initialize_morse_vector_field_edges(m_morse_vector_field.vertices_begin(),
				      m_morse_vector_field.vertices_end());

  m_morse_vector_field.set_omega_plus_of_all();

  

}
template <class MorseSample, class MorseVectorField, class MorseComplex>
template <class InputIterator>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
initialize_morse_vector_field_edges(InputIterator begin, InputIterator end){
    
  for(InputIterator it = begin; it != end; it++){

    NNG_vertex u = m_el_graph.get_approx_gradient(*it, m_el_graph.get_nn_graph(), true, m_gradient_opt);

    if (*it == u) {
      m_el_graph.get_sample_of(u)->set_morse_index(0);
      continue;}
  m_morse_vector_field.add_edge(*it, u);
  }
  std::cout<<"--Initialized Morse vector field, nb of edges: "<<m_morse_vector_field.num_edges()<<std::endl;
  Morse_sample_ptr_vector      minima ;
  m_morse_vector_field.get_fixed_points(back_inserter(minima),0);
  if (m_remove_spurious){
      refine_morse_vector_field_edges(minima.begin(), minima.end(), m_el_graph.get_nn_graph());
      m_morse_vector_field.reset_morse_index_for_all(minima.begin(), minima.end(), 0);
  
    for (unsigned i = 0; i< minima.size(); i++){
      if (!m_morse_vector_field.is_fixed_point(minima[i]->get_ii()))
	m_morse_complex.remove_vertex_in_HD_cp_from_data(minima[i]);
    }
      
  }
}
template <class MorseSample, class MorseVectorField, class MorseComplex>
template <class InputIterator>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
refine_morse_vector_field_edges(InputIterator begin, InputIterator end, NN_graph& graph){
  
  for(InputIterator it = begin; it != end; it++){
    NNG_vertex u_global = (*it)->get_ii();
    NNG_vertex u_local = graph.global_to_local(u_global);
    std::vector<NNG_vertex> adjacent_vertices;

    m_el_graph.get_neighbours_of(u_local, graph, back_inserter(adjacent_vertices)) ;
    
      m_morse_vector_field.add_edge_for_spurious_fixed_points
	  (m_el_graph.samples_ptr_begin(adjacent_vertices.begin(), graph),
	   m_el_graph.samples_ptr_end(adjacent_vertices.end(), graph),
	   (*it)->get_ii());
  }
				        
  std::cout<<"Number of edges in Morse vector field: "<<m_morse_vector_field.num_edges()<<std::endl;
}


template <class MorseSample, class MorseVectorField, class MorseComplex>
template <class InputIterator>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
update_morse_vector_field_edges(InputIterator begin, InputIterator end, NN_graph& graph){

  // std::cout<<"Global thick in update mvf: "<<boost::num_vertices(graph);
    
  for(InputIterator it = begin; it != end; it++){

    m_morse_vector_field.remove_edge_from_source(graph[*it].sample->get_ii());
    NNG_vertex u = m_el_graph.get_approx_gradient(*it, graph, true, m_gradient_opt);

    if (*it == u){
      graph[*it].sample->set_morse_index(m_k);
      continue;}
    m_morse_vector_field.add_edge(graph[*it].sample->get_ii(),graph[u].sample->get_ii());
  }
  Morse_sample_ptr_vector      cpts ;
  m_morse_vector_field.get_fixed_points(back_inserter(cpts),m_k);
  if (m_remove_spurious) {
    refine_morse_vector_field_edges(cpts.begin(), cpts.end(), graph);
    m_morse_vector_field.reset_morse_index_for_all(cpts.begin(), cpts.end(), m_k);
  
    for (unsigned i = 0; i< cpts.size(); i++){
      if (!m_morse_vector_field.is_fixed_point(cpts[i]->get_ii()))
	m_morse_complex.remove_vertex_in_HD_cp_from_data(cpts[i]);
       
    }
  }
  m_morse_vector_field.set_omega_plus_of_all
    (m_el_graph.samples_ptr_begin(m_el_graph.vertices_begin(graph), graph),
     m_el_graph.samples_ptr_begin(m_el_graph.vertices_end(graph), graph));

  Morse_sample_ptr_vector      cpts_final ;
  m_morse_vector_field.get_fixed_points(back_inserter(cpts_final),m_k);
  std::cout<<"----Number of critical points on index "<<m_k<< ": "<<cpts_final.size()<<std::endl;

}

template <class MorseSample, class MorseVectorField, class MorseComplex>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
identify_saddles_of_index(const NNG_subgraph& global_thick_k_1,NNG_subgraph& global_thick_k){
  // std::cout<<"Size of bifurcating samples: "<<m_md_ds.get_anchor2sample().size()<<std::endl<<boost::num_vertices(global_thick_k_1);
  //empty intermediate data structure that stores that maps an anchor to the set of vertices and the incidence graph of monotonic sections
  m_md_ds.reinitialize();
  //compute points that bifurcate
  compute_bifurcating_samples_set(global_thick_k_1);
  //iterate over the mmap
  typename MD_DS::MMap_anchor_to_sample::const_iterator 
    ib = m_md_ds.anchor2sample_begin(),  ie =  m_md_ds.get_anchor2sample().upper_bound((*ib).first);
  //if there are no befurcating samples exit the function
  if (ib ==  m_md_ds.anchor2sample_end()) return;
  while(ib != ie){
      
    NNG_subgraph local_thickening;

    //compute induced graph by the samples in the local thickening
   fill_local_thickening(ib ,ie,local_thickening);

    Anchor& a =const_cast<Anchor&> ((*ib).first);
    
    // compute the monotonic sections and add them to the graph
    compute_monotonic_sections_of_local_thickening(local_thickening, a, global_thick_k_1);
    ib = ie;
    if(ib != m_md_ds.anchor2sample_end())
      ie = m_md_ds.get_anchor2sample().upper_bound((*ib).first);
  }

  // std::cout<<"Size of bifurcating samples: "<<m_md_ds.get_anchor2sample().size()<<std::endl;
  //compute the connections in IG
  // std::cout<<"Constructing IG"<<std::endl;

   construct_IG();

   // std::cout<<"Constructing IG end"<<std::endl;

   // simplify it and find minimal nodes
   simplify_IG_and_construct_layer_L_k();
   //std::cout<<"Simplify IG end"<<std::endl;

   //retrieve the global thickening for the next iteration

   m_md_ds.get_global_thickening(m_k, global_thick_k, true);

   std::cout<<"----Computed the "<<m_k<<"-global thickening"<<", nb of vertices :  "<<boost::num_vertices(global_thick_k)<<std::endl;

   //  compute_mins_of_thickening(global_thick_k);
   //link the cpts nested in the k global thickening to the ones in the k-1 global thickening
}


  
template <class MorseSample, class MorseVectorField, class MorseComplex>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
compute_bifurcating_samples_set(const NNG_subgraph& global_thick_k_1){

  //global thickening of lower index 

  NNG_vertex_vector sorted_vertices;
  m_el_graph.sort_vertices_by_energy(global_thick_k_1, back_inserter(sorted_vertices));
  assert(sorted_vertices.size() !=0);
  
  typename NNG_vertex_vector::iterator vib = sorted_vertices.begin(), vie = sorted_vertices.end();       
 
  boost::progress_display show_progress(distance(vib,vie));

  for (; vib != vie ;vib++){
    ++show_progress;
    if (m_k == 1) compute_anchor_t_0_of(*vib);
    else compute_anchor_of(*vib, global_thick_k_1);
  } //end iterate over the sorted nodes of global thickening
  //  reassign_vertices_in_open_anchors(global_thick_k_1);

}
template <class MorseSample, class MorseVectorField, class MorseComplex>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
construct_and_link_layer_in_HD_cp(){
  //construct the HD with tagged vertices
    
  m_morse_complex.add_layer_in_HD_cp();
 
  typename MD_DS::IG_Vertex_iterator 
    ig_vib = m_md_ds.vertices_IG_k_begin(m_k),
    ig_vie = m_md_ds.vertices_IG_k_end(m_k);
  
  for (; ig_vib != ig_vie ;ig_vib++){
    
    Monotonic_section& monsec = m_md_ds.get_monotonic_section_from_node(*ig_vib,m_k);
    
    if (monsec.get_tag() != Monotonic_section::CRITICAL && m_morse_vector_field.is_fixed_point(monsec.get_alpha())) continue ;
    NNG_vertex u = monsec.get_alpha();
    Morse_sample_ptr s = m_el_graph.get_sample_of(u);
    //   && m_morse_vector_field.is_fixed_point(monsec.get_alpha())
    if(!m_morse_complex.is_vertex_of_data_in_HD_cp(s)){
      // s->set_morse_index(m_k);
      typename Morse_complex::HD_cp_vertex hd_u = m_morse_complex.add_vertex_in_HD_cp(s, m_k);
      m_morse_complex.add_edges_in_HD_cp_from_data
	(s,
	 monsec.get_anchor().begin(), 
	 monsec.get_anchor().end());
      //if (m_k > 1){
	//	if (!m_morse_complex.check_descendants_in_HD_cp_of(hd_u))
	//{m_morse_complex.remove_vertex_in_HD_cp(hd_u) ;
	//    continue;
	//  }
      // }
    }
    

  }
 
}
      

template <class MorseSample, class MorseVectorField, class MorseComplex>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
construct_IG(){

  //construct and tag edges
  m_md_ds.construct_boundary_edges(m_md_ds.vertices_IG_k_begin(m_k), m_md_ds.
vertices_IG_k_end(m_k),m_k);

  
  //  std::cout<<"Number of nodes in IG: "<<boost::num_vertices(m_md_ds.get_incidence_graph(m_k)) <<"at level "<<m_k<<std::endl;
  //std::cout<<"Number of edges in IG: "<<boost::num_edges(m_md_ds.get_incidence_graph(m_k)) <<"at level "<<m_k<<std::endl;

}

template <class MorseSample, class MorseVectorField, class MorseComplex>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
process_IG_edges(){

  //fill the priority queue
  typename MD_DS::IG_priority_queue pq;
  typename MD_DS::IG_Edge_iterator itb = edges(m_md_ds.get_incidence_graph(m_k)).first;
  typename MD_DS::IG_Edge_iterator ite = edges(m_md_ds.get_incidence_graph(m_k)).second;
  for(; itb != ite; itb++)
    pq.push(*itb, m_md_ds.get_incidence_graph(m_k)[*itb].tag);

  //process priority queue
  while(pq.front_key() != MD_DS::Incidence_graph_traits::CANONICAL){
    assert(pq.front_key() != MD_DS::Incidence_graph_traits::NOT_DEF);
    typename MD_DS::IG_edge e = pq.front_value();
    pq.pop();

    switch(m_md_ds.get_incidence_graph(m_k)[e].tag){
    case MD_DS::Incidence_graph_traits::NON_HIERARCHICAL:process_non_hierarchical_edge( e, pq);break;
    case MD_DS::Incidence_graph_traits::COMPOSITE:process_composite_edge(e, pq);break; 
    case MD_DS::Incidence_graph_traits::I_NON_H:process_I_NON_H_edge(e, pq);break;
    case MD_DS::Incidence_graph_traits::H_NON_I:process_H_NON_I_edge(e, pq);break;
    }
  }
}
template <class MorseSample, class MorseVectorField, class MorseComplex>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
simplify_IG_and_construct_layer_L_k(){
  // process_IG_edges();
  typename MD_DS::IG_Vertex_iterator itb = m_md_ds.vertices_IG_k_begin(m_k);
  typename MD_DS::IG_Vertex_iterator ite = m_md_ds.vertices_IG_k_end(m_k);

  //iterate over vertices in the incidence graph
  for(; itb != ite; itb++){
    Monotonic_section& M1 = m_md_ds.get_monotonic_section_from_node(*itb,m_k);

    Anchor& a1 = M1.get_anchor();
    // std::cout<<"Anchor of monsec: "<<a1<<std::endl;
    typename MD_DS::IG_Out_edge_iterator 
      aitb = boost::out_edges(*itb,m_md_ds.get_incidence_graph(m_k)).first, 
      aite = boost::out_edges(*itb,m_md_ds.get_incidence_graph(m_k)).second;
    //critical is true if all adjacent nodes linked to the current node by a canonical edge are >_i,h.
    bool critical = true;
    //all nodes should have at least one canonicale incident edge.
    //  bool one_canonical = false;
    //iterate over incident edges of the current vertex
    for(; aitb != aite; aitb++){

      typename MD_DS::IG_edge e = *aitb;
      // if (m_md_ds.get_incidence_graph(m_k)[e].tag != MD_DS::Incidence_graph_traits::CANONICAL) continue;
      // one_canonical = true;
      typename MD_DS::IG_vertex v = boost::target(e,m_md_ds.get_incidence_graph(m_k));
      

      Monotonic_section& M2 = m_md_ds.get_monotonic_section_from_node(v,m_k);
      Anchor& a2 = M2.get_anchor();

      bool v_inferior_u_with_inclusion = m_md_ds.is_included_in(a2, a1);
      //std::cout<<"neighbouring anchor of monsec: "<<a2<<"included "<<v_inferior_u_with_inclusion<<std::endl;
	 
      if (v_inferior_u_with_inclusion) critical = false;
      
    } //end iterate over incident edges&& M1.get_tag() == Monotonic_section::NOT_TREATED
    
    if (critical){ M1.set_tag(Monotonic_section::CRITICAL);  

    }
  }
    
  
  
}

////////////
//Intermediate Layer
/////////

template <class MorseSample, class MorseVectorField, class MorseComplex>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
compute_anchor_t_0_of(NNG_vertex u){
  //neighbours of u in nng
  
  Morse_sample_ptr sample_u = m_el_graph.get_sample_of(u); 
  Morse_sample_ptr sample_u_omega_plus = sample_u->get_omega_plus();
 
  NNG_vertex_vector adjacent_nodes;

  m_el_graph.get_neighbours_of(u, m_el_graph.get_nn_graph(), std::back_inserter(adjacent_nodes));

  Anchor a,a_null;
  a.insert(sample_u_omega_plus);
  a_null.insert(sample_u_omega_plus);

  bool all_null = true;
  typename NNG_vertex_vector::iterator ib =  adjacent_nodes.begin();
  for (; ib != adjacent_nodes.end();ib++){

    NNG_vertex v = *ib;
    Morse_sample_ptr sample_v = m_el_graph.get_sample_of(v); 

    Morse_sample_ptr sample_v_omega_plus = sample_v->get_omega_plus(); 

    if(m_el_graph.get_energy_of(u) < m_el_graph.get_energy_of(v)) continue;
    

    if (m_md_ds.get_bifurcation_tag_of(v) != MD_DS::BIF) {
      
      all_null = false;

      a.insert(sample_v_omega_plus);
      
    }
    else {
      typename MD_DS::Map_sample_to_anchor::iterator
	it = m_md_ds.get_sample2anchor().find(sample_v);
      if(it == m_md_ds.sample2anchor_end()) continue;
	
      Anchor a = it->second;
     
      a_null.insert(a.begin(),a.end());
    }
    
    

  }//end iterating over neighbours
  if (a.size() > 1) {
    m_md_ds.link_sample_to_anchor(sample_u, a);
    m_md_ds.set_bifurcation_tag_of(u, MD_DS::BIF); 

  }
  else if (all_null && a_null.size()>1) {
    m_md_ds.link_sample_to_anchor(sample_u, a_null);

    m_md_ds.set_bifurcation_tag_of(u, MD_DS::BIF); 

  }
}
template <class MorseSample, class MorseVectorField, class MorseComplex>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
compute_anchor_of(NNG_vertex u, const NNG_subgraph& thickening_graph){
  //retrieve the node in nng corresponding to u
  NNG_vertex u_global = thickening_graph.local_to_global(u);
  //reinitialize its tag as undefined
  m_md_ds.set_bifurcation_tag_of(u_global, MD_DS::NOT_DEF);
  //retrieve the omega
  Morse_sample_ptr sample_u = m_el_graph.get_sample_of(u_global); 
  Morse_sample_ptr sample_u_omega_plus = sample_u->get_omega_plus(); 

  NNG_vertex omega_plus = sample_u_omega_plus->get_ii();

  //local adjacent vertices
  NNG_vertex_vector adjacent_nodes;

  m_el_graph.get_neighbours_of(u, thickening_graph, std::back_inserter(adjacent_nodes));

  
  //if isolated then it s not bifurcating
  if (adjacent_nodes.size() == 0){
    // std::cerr<<"Warning : Isolated node in the global thick : "<<m_k<<std::endl; 
    return;

  }
  //maximal anchor
  Anchor a_top ,a_bif;
  a_top.insert(sample_u_omega_plus);
  bool spurious_min = true;
  int confluence = 0;
  int nb_low_link = 0;  

  assert(sample_u_omega_plus != NULL);

  assert(m_morse_complex.is_vertex_of_data_in_HD_cp(sample_u_omega_plus));

  typename NNG_vertex_vector::iterator ib =  adjacent_nodes.begin();
  for (; ib != adjacent_nodes.end();ib++){
  
    NNG_vertex v_global = thickening_graph.local_to_global(*ib);

    Morse_sample_ptr sample_v = m_el_graph.get_sample_of(v_global); 

    Morse_sample_ptr sample_v_omega_plus = sample_v->get_omega_plus(); 


    // todo check if flow tag is still needed
    // if (!thickening_graph[p.first].flow_tag) continue;
    
    // assert(m_morse_complex.is_vertex_of_data_in_HD_cp(sample_v_omega_plus, m_k-1));
    assert(m_morse_complex.is_vertex_of_data_in_HD_cp(sample_v_omega_plus));
    if(m_el_graph.get_energy_of(u_global) < m_el_graph.get_energy_of(v_global)) continue;

    nb_low_link++;
    spurious_min = false;

    if (m_md_ds.get_bifurcation_tag_of(v_global) == MD_DS::NOT_DEF ){
	
        a_top.insert(sample_v_omega_plus);
      }
      else { 

	//for confluence samples downstream
	confluence++;  
		  
 	typename MD_DS::Map_sample_to_anchor::iterator
	  it = m_md_ds.get_sample2anchor().find(sample_v);
	if(it == m_md_ds.sample2anchor_end()) continue;
	
	Anchor a = it->second;
	
	if (m_md_ds.get_bifurcation_tag_of(v_global) == MD_DS::CONF) {

	  a_top.insert(a.begin(),a.end());

	  if (a_bif.size() == 0) a_bif.insert(a.begin(),a.end());

	}
	else{
	  if (a_bif.size() == 0) a_bif.insert(a.begin(),a.end());

      }
      }	

  }//end iterating over neighbours

  if (nb_low_link == confluence && a_bif.size() > 1){
    
    m_md_ds.link_sample_to_anchor(sample_u, a_bif);

    if (m_k == 1)  m_md_ds.set_bifurcation_tag_of(u_global, MD_DS::BIF); 

    else
      m_md_ds.set_bifurcation_tag_of(u_global, MD_DS::CONF); 
    
  }  

  else if (a_top.size() > 1){ 
    
    m_md_ds.link_sample_to_anchor(sample_u,a_top);

    m_md_ds.set_bifurcation_tag_of(u_global, MD_DS::BIF); 

  }
 
  else if (spurious_min && sample_u_omega_plus!= sample_u)     
    m_md_ds.set_bifurcation_tag_of(u_global, MD_DS::BIF); 
  
}
template <class MorseSample, class MorseVectorField, class MorseComplex> template <class InputIterator>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::

fill_local_thickening(InputIterator ib, InputIterator ie, NNG_subgraph& local_thickening){
  local_thickening = m_el_graph.create_nng_subgraph();
  assert(ib != ie);

  for (; ib != ie ; ++ib ){
    NNG_vertex v  = ((*ib).second)->get_ii();
    boost::add_vertex(v, local_thickening);
  }

}
template <class MorseSample, class MorseVectorField, class MorseComplex>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::

compute_monotonic_sections_of_local_thickening(const NNG_subgraph& local_thickening, Anchor& a,const NNG_subgraph& global_thickening ){
  
  NNG_vertex_iterator vib = boost::vertices(local_thickening).first, vie = boost::vertices(local_thickening).second;
  std::multimap<std::pair<NNG_vertex, NNG_vertex>, NNG_vertex> ao2vertex;
  //std::cout<<"Local thickening has :"<<boost::num_vertices(local_thickening)<<" "<<boost::num_edges(local_thickening);
  for ( ;vib != vie; vib++){
    NNG_vertex omega_plus =  m_el_graph.get_omega_plus_in_graph(*vib, local_thickening,  m_gradient_opt);
    NNG_vertex omega_minus = m_el_graph.get_omega_minus_in_graph(*vib, local_thickening, m_gradient_opt);
    ;

    std::pair<NNG_vertex, NNG_vertex> alpha_omega = std::make_pair(local_thickening.local_to_global(omega_plus),
								   local_thickening.local_to_global(omega_minus));

    ao2vertex.insert(std::make_pair(alpha_omega, local_thickening.local_to_global(*vib)));  
  }

  typename std::multimap<std::pair<NNG_vertex,NNG_vertex>,NNG_vertex>::iterator 
    it = ao2vertex.begin(), ie = ao2vertex.upper_bound(it->first);
  while(it != ie){
   
    Monotonic_section ms(it, ie, (*it).first, m_el_graph, a);  

    if (!is_linker_monotonic_section(ms, global_thickening))
	m_md_ds.add_vertex_in_IG_k(ms,m_k); a.increment_nb_monsec();
    
    it = ie;
    if(it != ao2vertex.end())
      ie = ao2vertex.upper_bound((*it).first);
  }
 
}

template <class MorseSample, class MorseVectorField, class MorseComplex>
bool  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
is_linker_monotonic_section(const Monotonic_section& ms,const NNG_subgraph& thickening){
  // is_linker_monotonic_section(const Monotonic_section& ms,const NN_graph& thickening){
 
  if (m_k == 1) return false;
     typename Monotonic_section::Vertex_iterator vib = ms.vertices_begin(), vie = ms.vertices_end();
  //iterate over the vertices of the monotonic section
     bool open = true;
      for ( ;vib != vie; vib++){

	bool in_boundary_of_thickening = is_vertex_in_boundary(ms,ms.get_graph().local_to_global(*vib), thickening);
	//	bool in_boundary_of_domain = m_el_graph.is_vertex_on_domain_boundary(ms.get_graph().local_to_global(*vib) ;
	if (in_boundary_of_thickening) continue;
       	open = false;
	//	if (in_boundary_of_domain) continue;

       	if (m_md_ds.get_bifurcation_tag_of(ms.get_graph().local_to_global(*vib)) != MD_DS::CONF) return false;
    }
      if (open) return false;
      return true;
}
template <class MorseSample, class MorseVectorField, class MorseComplex>
bool T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
is_vertex_in_boundary(const Monotonic_section& ms, NNG_vertex u_global,const NNG_subgraph& thickening){

  NNG_vertex u_local = thickening.global_to_local(u_global);

  NNG_vertex_vector adjacent_nodes;

  m_el_graph.get_neighbours_of(u_local, thickening, std::back_inserter(adjacent_nodes));

  typename NNG_vertex_vector::iterator ib =  adjacent_nodes.begin();
  for (; ib != adjacent_nodes.end();ib++)
    if(ms.is_vertex(thickening.local_to_global(*ib)))
      return true;

  return false;
}

template <class MorseSample, class MorseVectorField, class MorseComplex>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
construct_layer_of_minima_in_HD_cp(){
  m_morse_complex.add_layer_in_HD_cp();

  Morse_sample_ptr_vector      minima ;

  m_morse_vector_field.get_fixed_points(back_inserter(minima),0);
  
  typename Morse_sample_ptr_vector::iterator ib = minima.begin();

  std::cout<<"----Number of critical points on index 0: " <<minima.size() << std::endl;

  for(; ib != minima.end(); ib++){
    m_morse_complex.add_vertex_in_HD_cp(*ib);
    // std::cout<<"Minima: "<<(*ib)->get_ii()<<" "<<(*ib)->get_energy()<<std::endl;
  }

  
    
}
/////////////////////
//! \name Utilitaries
//! @{
////////////////////
 

template <class MorseSample, class MorseVectorField, class MorseComplex>
void  T_Morse_decomposition<MorseSample, MorseVectorField, MorseComplex>::
reassign_vertices_in_open_anchors(const NNG_subgraph& thickening_graph){
  
  if (m_k == m_dim) return;

  assert(m_md_ds.get_sample2anchor().size() == m_md_ds.get_anchor2sample().size());

  typename  MD_DS::Map_sample_to_anchor::const_iterator ib = m_md_ds.sample2anchor_begin(), ie = m_md_ds.sample2anchor_end();
 
  for (; ib != ie ; ib++){

    NNG_vertex_vector adjacent_nodes;

    if (!m_md_ds.is_open_anchor(ib->second, thickening_graph)) continue;

    NNG_vertex u_local = thickening_graph.global_to_local((ib->first)->get_ii());

    m_el_graph.get_neighbours_of(u_local, thickening_graph, std::back_inserter(adjacent_nodes));

    assert (adjacent_nodes.size() !=0);
    
    typename NNG_vertex_vector::const_iterator aib = adjacent_nodes.begin() ,aie = adjacent_nodes.end();
    
    Anchor* max_neighbouring_anchor_open =  const_cast<Anchor*>(&ib->second);
    Anchor* max_neighbouring_anchor = const_cast<Anchor*>(&ib->second); 

    for (; aib != aie ; aib++){

      NNG_vertex v_global = thickening_graph.local_to_global(*aib);
      //if the node is higher continue
      //  if (m_el_graph.get_energy_of_psg(v) <m_el_graph.get_energy_of_psg(aib_psg)) continue;

      typename MD_DS::Map_sample_to_anchor::iterator mib = m_md_ds.get_sample2anchor().find(m_el_graph.get_sample_of(v_global));
      //if node is not bifurcating
      if (mib == m_md_ds.sample2anchor_end()) continue;
      //if the neighbbour and the current node share the same anchor
      if (mib->second == ib->second) continue;
      

      max_neighbouring_anchor = &(mib->second); 

      if (!m_md_ds.is_open_anchor(mib->second, thickening_graph) && mib->second.size() > ib->second.size() ) 
	max_neighbouring_anchor = &mib->second; 
      else
	max_neighbouring_anchor_open->insert(mib->second.begin(),mib->second.end()); 

    }//end iterating over neighbours:)

    
    if (*max_neighbouring_anchor != ib->second) {
      //  std::cout<<"Merging into an non open anchor"<< ib->second<<" "<<*max_neighbouring_anchor<<std::endl;
      m_md_ds.change_anchor_of_sample(ib->first, ib->second, *max_neighbouring_anchor);}
    else if (*max_neighbouring_anchor_open != ib->second)       
      m_md_ds.change_anchor_of_sample(ib->first, ib->second, *max_neighbouring_anchor);
    // else std::cout<<"#Not merging cause maximal!!"<<std::endl;

  }// end iterating over all vertices
  
}


  
#endif
