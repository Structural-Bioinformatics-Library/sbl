#ifndef _TOMATO_HPP
#define _TOMATO_HPP

#include <boost/tuple/tuple.hpp>
#include <boost/format.hpp>

#include<set>
#include <limits>
#include <algorithm>

#include <SBL/CADS/Directed_acyclic_graph.hpp>
#include <SBL/CADS/Union_find.hpp>
#include <boost/graph/adj_list_serialize.hpp>
namespace CADS{


  //i===============================================================================
  // Takes as input the el_graph data structure , and produces the  union-find data structure, 
  // where one node of UF represents an EL_sample
  // 
  //i===============================================================================

  template <class EnergyLandscapeGraph>
  class T_Tomato{

  public:

    typedef T_Tomato<EnergyLandscapeGraph>                                                     Self;

    //types associated to psg graph
    typedef EnergyLandscapeGraph                                                               Energy_landscape_graph;

    typedef typename Energy_landscape_graph::EL_sample_ptr                                     EL_sample_ptr;

    typedef std::vector<EL_sample_ptr>                                                         EL_sample_ptr_vector;
  
    typedef std::set<EL_sample_ptr>                                                            EL_sample_ptr_set;

    typedef std::vector<EL_sample_ptr_set>                                                     EL_sample_ptr_set_vector;

          
    typedef typename Energy_landscape_graph::NNG_vertex                                        NNG_vertex;

    typedef typename Energy_landscape_graph::NNG_edge                                          NNG_edge;

    typedef typename Energy_landscape_graph::NNG_vertex_iterator                               NNG_vertex_iterator;

    typedef typename Energy_landscape_graph::NNG_out_edge_iterator                             NNG_out_edge_iterator;
    //union find engine
    typedef SBL::CADS::T_Union_find_contains<EL_sample_ptr>                                         Union_find_engine; 

    typedef typename Union_find_engine::Vertex*                                                UF_node_handle;

    typedef typename Union_find_engine::Leaders_iterator                                       Leaders_iterator;

    typedef typename Union_find_engine::Independent_set_iterator                               Independent_set_iterator;
    //the dag for tree representation

    struct Property_cp{
      EL_sample_ptr cp;
      unsigned index;
      template <class OutputStream>
      friend inline OutputStream& operator<<(OutputStream& out, const Property_cp& S)
      {
	out << S.cp->get_ii();
	return out;
      }

      friend class access;
      template<class Archive> 
      void serialize(Archive& ar, const unsigned version)
      {
	ar & boost::serialization::make_nvp("index", index);
	// if(cp == NULL)
	//   {
	//     EL_sample cp_tmp;
	//     ar & boost::serialization::make_nvp("critical_point", cp_tmp);
	//     cp = new Sample_rep(cp_tmp);
	//   }
	// else
	  ar & boost::serialization::make_nvp("critical_point", cp);
      }
    };
    typedef SBL::CADS::T_Directed_acyclic_graph<Property_cp>                                        DAG; 
  
    typedef typename DAG::Vertex                                                               DAG_vertex;

    typedef typename DAG::Edge                                                                 DAG_edge;

    typedef typename DAG::Vertices_iterator                                                    DAG_vertices_iterator;

  
    struct Is_root_of_trunked_DT{

    private:

      const DAG& m_dt;

      double     m_threshold;

    public:

      Is_root_of_trunked_DT(const DAG& dt, double threshold)
	: m_dt(dt),
	  m_threshold(threshold)
      {
      }

    public:
      bool operator()(DAG_vertex v)const
      {
	return
	  this->m_dt[v].cp->get_energy() <= this->m_threshold &&
	  (this->m_dt.is_maximal_element(v) or
	   this->m_dt[*this->m_dt.parents_begin(v)].cp->get_energy() > this->m_threshold);
      }

    };

    typedef boost::filter_iterator<Is_root_of_trunked_DT, DAG_vertices_iterator> Trunked_DT_roots_iterator;
  
    struct Is_equal_DT_sample{

    public:
      bool operator()(const Property_cp& p1, const Property_cp& p2)const{
	return (p1.cp)->get_ii() == (p2.cp)->get_ii();
      }
      bool operator()(const Property_cp& p, const EL_sample_ptr s)const{
	return (p.cp)->get_ii() == s->get_ii();
      }
      bool operator()(const EL_sample_ptr s, const Property_cp& p)const{
	return (p.cp)->get_ii() == s->get_ii();
      }

    };
  
    // list of persistence intervals
    typedef std::list< std::pair<double, double> > Intervals;
  

    // Comparator to sort UF nodes by increasing energy
    //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  
    typedef typename std::vector<UF_node_handle>                   UF_nodes_vector;
  
    struct UF_node_energy_cmp{
      // for the comparator to access the property maps
    
      bool operator()(UF_node_handle ufu, UF_node_handle ufv){
	EL_sample_ptr su, sv;
	su = ufu->data();
	sv = ufv->data(); 

	return su->get_energy() < sv->get_energy();
      }
    };
  

  protected:  
    Energy_landscape_graph& m_el_graph;

    Union_find_engine       m_ufe;

    DAG*                    m_disconnectivity_tree;

    double m_pers_delta;      // persistence threshold to merge basins

    //???
    std::vector<int> do_merge_counts;
  
    EL_sample_ptr_set_vector m_cpts; //up to index one
  
    // // mapping a UF node to the minimum of its basin
    // std::map<UF_node_handle, EL_sample_ptr> m_leader2min;
  
    // list of persistence intervals
    Intervals& m_ps_intervals;
    EL_sample_ptr_set m_ps_paired_mins;

    std::set< std::pair<EL_sample_ptr, EL_sample_ptr> > m_paired_mins;

    UF_nodes_vector uf_nodes_els; //sorted by increasing energy
    UF_nodes_vector uf_nodes_iis;//sorted by increasing ii
  

  protected:

    void set_pers_delta(UF_node_handle u, UF_node_handle v){
      m_pers_delta = m_el_graph.get_abs_delta_energy(u->data()->get_ii(), v->data()->get_ii());
    }
    void set_pers_delta(double pers_delta){
      m_pers_delta = pers_delta;
    }
  
    UF_node_handle get_UF_node_of(EL_sample_ptr el) const {return uf_nodes_iis[el->get_ii()];  }

  public:

    double get_pers_delta(void)const{return m_pers_delta;}
  
    T_Tomato(Energy_landscape_graph& el_graph, double pers_delta, Intervals& ps_intervals) : 
      m_el_graph(el_graph), m_pers_delta(pers_delta), m_ps_intervals(ps_intervals),do_merge_counts(2, 0), m_disconnectivity_tree(new DAG()){
      init();
      compute_basins();
    }

    ~T_Tomato(){
      if (m_disconnectivity_tree != NULL) delete m_disconnectivity_tree;
      m_disconnectivity_tree = NULL;
    }
    

    const DAG& get_DT()const{assert(m_disconnectivity_tree != NULL); return *m_disconnectivity_tree;}  
    DAG& get_DT(){assert(m_disconnectivity_tree != NULL); return *m_disconnectivity_tree;}  

    Trunked_DT_roots_iterator trunked_DT_roots_begin(double threshold)const
    {
      return Trunked_DT_roots_iterator(Is_root_of_trunked_DT(this->get_DT(), threshold),
				       this->get_DT().vertices_begin(),
				       this->get_DT().vertices_end());
    }  

    Trunked_DT_roots_iterator trunked_DT_roots_end(double threshold)const
    {
      return Trunked_DT_roots_iterator(Is_root_of_trunked_DT(this->get_DT(), threshold),
				       this->get_DT().vertices_end(),
				       this->get_DT().vertices_end());
    }  

    unsigned get_number_of_critical_points_of_index(unsigned index)const{
      if(index >= 2)
	return 0;
      else
	return m_cpts[index].size();
    }

    void get_critical_points_of_index(EL_sample_ptr_set& cpts, unsigned index){
      assert(index < 2);
      cpts = m_cpts[index];
    }

    void get_ps_intervals(Intervals* intervals){
      intervals = &m_ps_intervals;
    }

    void init(){
      m_cpts.clear();
      m_cpts.reserve(2);
      m_cpts.resize(2);
    }
    void rerun(double pers_delta){

      m_ufe.reset();
      // m_disconnectivity_tree = new DAG();

      // m_leader2min.clear();
      
      init();
      set_pers_delta(pers_delta);
      run_persistence_algo();

      if  (m_disconnectivity_tree != NULL)
	 filter_vertices_absent_with_tau_infinity();

    }

    void filter_vertices_absent_with_tau_infinity(){
      typename DAG::Vertices_iterator next = m_disconnectivity_tree->vertices_begin();
      while(next != m_disconnectivity_tree->vertices_end()){
	 typename DAG::Vertices_iterator it = next;
	next++;
	if (is_saddle_of_index((*m_disconnectivity_tree)[*it].cp, 0) || is_saddle_of_index((*m_disconnectivity_tree)[*it].cp, 1)) continue;
	m_disconnectivity_tree->clear_vertex(*it);
	m_disconnectivity_tree->remove_vertex(*it);

	std::cout<<"Removing vertex"<<std::endl;

      }
    }


    void prepare_UF_nodes();

    void sort_UF_nodes_by_increasing_energy();

    void dump_UF_nodes_sorted_by_increasing_energy();

    void dump_union_of(UF_node_handle& uf_u, UF_node_handle& uf_v);

    // grab the lowest EL sample of a UF cc
  
    // EL_sample_ptr get_min_of_component_of_leader(UF_node_handle uf_u){
    //   typename std::map<UF_node_handle, EL_sample_ptr>::iterator 
    //     it = m_leader2min.find(uf_u);
    //   assert(it != m_leader2min.end() );
    //   return (*it).second;}
    EL_sample_ptr get_min_of_component_of_leader(UF_node_handle uf_u){

      EL_sample_ptr lowest;
      lowest = uf_u->data();
    
      Independent_set_iterator lib = m_ufe.independent_set_begin(uf_u), lie = m_ufe.independent_set_end(uf_u);

      for(; lib != lie; lib++){
	EL_sample_ptr t = (*lib)->data();
	if( lowest->get_energy() > t->get_energy() ) lowest = t;
      }
    
      return lowest;
    }
    bool is_merged(const UF_node_handle u,const UF_node_handle v)const{
      if (u == v) return true;
      else return false;
    }

    bool is_higher_energy(const EL_sample_ptr u, const EL_sample_ptr v)const{
      return (u->get_energy() > v->get_energy());
    }

    bool is_saddle_of_index(const EL_sample_ptr u, unsigned index)const{
      assert(m_cpts.size() > index);
      return (m_cpts[index].find(u) != m_cpts[index].end());
    }

    // bool is_in_leader2min(UF_node_handle u) const{
    //   return m_leader2min.find(u) != m_leader2min.end();
    // }
    void merge_highest_into_lowest_and_update_map(const UF_node_handle u, const UF_node_handle v, bool check);

    UF_node_handle get_uf_node_lowest_neighbour(UF_node_handle uf_u);

    bool do_merge(EL_sample_ptr u, EL_sample_ptr v, EL_sample_ptr u_min, EL_sample_ptr v_min);

    void process_lower_star_saddle_status(UF_node_handle uf_u, UF_node_handle low);

    bool process_for_one_neighbour(UF_node_handle uf_u, UF_node_handle uf_lowest_neighbor, EL_sample_ptr v);

    template <class InputIterator>
    void process_for_all_neighbours_of(UF_node_handle uf_u, UF_node_handle uf_lowest_neighbor,
				       InputIterator begin, InputIterator end){
			     
      // std::cout << uf_u->data()->get_ii() << " processing" << std::endl;
      for(InputIterator it = begin; it != end; it++){

	EL_sample_ptr sample =  m_el_graph.get_sample_of(*it);

	bool b = process_for_one_neighbour(uf_u, uf_lowest_neighbor, sample);
	//	std::cout << uf_u->data()->get_ii() << " " << b << " " << is_saddle_of_index(uf_u->data(), 1) << std::endl;
	//	assert(b == is_saddle_of_index(uf_u->data(), 1));
	if(b)
	  return;
      }
    
    }

    bool is_ps_paired_min(EL_sample_ptr u){
      return (m_ps_paired_mins.find(u) != m_ps_paired_mins.end());

    }

    bool is_already_connected(EL_sample_ptr min_1, EL_sample_ptr min2);

    void set_infinite_pers_delta();
    void run_persistence_algo();

    template <class InputIterator> 
    void run_persistence(InputIterator begin, InputIterator end){

      std::cout<<"++Processing all samples++"<<std::endl;

      boost::progress_display show_progress(std::distance(begin,end));

      for(InputIterator it = begin; it != end; it++){
	++show_progress;
      
	run_persistence(*it);
      }
      std::cout<<"--Processing all samples--"<<std::endl;

    }

    void run_persistence(UF_node_handle u);

    void dump_basin_node(EL_sample_ptr els, std::ostream& out);

    void dump_basins(std::ostream& out);

    void count_samples_by_cpt() const;

    void compute_basins();

    //dag related operations

    DAG_vertex add_DT_vertex_with_info(EL_sample_ptr s, unsigned index){

      DAG_vertex u = m_disconnectivity_tree->add_vertex(); 
      (*m_disconnectivity_tree)[u].cp = s;
      (*m_disconnectivity_tree)[u].index = index;

      return u;
    }
    DAG_edge add_DT_edge_from_data(EL_sample_ptr s, EL_sample_ptr t){
    
    
      DAG_vertex u = get_DT_vertex_of_data(s);
      DAG_vertex v = get_DT_vertex_of_data(t);

      return m_disconnectivity_tree->add_edge(u,v); 

    }
    DAG_vertex get_DT_vertex_of_data(EL_sample_ptr s)const{
    
      std::list <DAG_vertex> vertices;
      m_disconnectivity_tree->template find_vertices_compared_to_data<Is_equal_DT_sample>
	(s, std::back_inserter(vertices));
    
      if (vertices.size()!= 1) std::cout<<"Vertices size: "<<vertices.size()<<std::endl;
      assert(vertices.size() == 1 );

      return vertices.front();
    }
    bool is_DT_vertex_of_data(EL_sample_ptr s)const{
    
      std::list <DAG_vertex> vertices;
      m_disconnectivity_tree->template find_vertices_compared_to_data<Is_equal_DT_sample>
	(s, std::back_inserter(vertices));
    
      return vertices.size() == 1 ;
    }

    void dump_disconnectivity_tree(std::ostream& out){
      m_disconnectivity_tree->print_in_dot_format(out);
    }

    template <class Archive>
    void serialize_disconnectivity_tree(Archive& ar){
      ar & boost::serialization::make_nvp("disconnectivity_tree", m_disconnectivity_tree->get_graph());
    }

    void dump_minima_and_saddles(std::ostream& out){
      typename EL_sample_ptr_set::iterator it = m_cpts[0].begin();
      unsigned index = 0;
      for (; it != m_cpts[0].end() ; it++) out << index << *(*it)<<std::endl;
      it = m_cpts[1].begin();index++;
      for (; it != m_cpts[1].end() ; it++) out << index << *(*it) <<std::endl;
	
    }

    EL_sample_ptr get_highest_cpt_in_cc_of(EL_sample_ptr s){

      EL_sample_ptr highest_cpt;
      highest_cpt = s;
      UF_node_handle leader = m_ufe.find_set(get_UF_node_of(s));
    
      Independent_set_iterator lib = m_ufe.independent_set_begin(leader), lie = m_ufe.independent_set_end(leader);
      for(; lib != lie; lib++){
	EL_sample_ptr t = (*lib)->data();
	if (is_saddle_of_index(t,0) || is_saddle_of_index(t,1))
	  {
	    if( highest_cpt->get_energy() < t->get_energy() ) highest_cpt = t;
	  }
      }
    
      assert(is_saddle_of_index(highest_cpt,0) || is_saddle_of_index(highest_cpt,1));
      return highest_cpt;
    }
  };



  template <class Energy_landscape_graph>
  void T_Tomato<Energy_landscape_graph>::prepare_UF_nodes()
  {
    NNG_vertex_iterator vib = m_el_graph.vertices_begin(),vie = m_el_graph.vertices_end();

    unsigned n = std::distance(vib,vie);
  
    uf_nodes_iis.reserve(n);  uf_nodes_iis.resize(n);
    uf_nodes_els.reserve(n);  uf_nodes_els.resize(n);
  
    for (unsigned i = 0; i < n ; i++, vib++){

      NNG_vertex u = *vib;
      
      EL_sample_ptr sample_u = m_el_graph.get_sample_of(u);

      UF_node_handle h = m_ufe.make_set(sample_u);//this is make_set

      // // set up the map
      // m_leader2min.insert( std::make_pair(h, sample_u) );
    
      uf_nodes_iis[sample_u->get_ii()] =  h;
      uf_nodes_els[sample_u->get_ii()] =  h;
    }
  
  }

  template <class Energy_landscape_graph>
  void T_Tomato<Energy_landscape_graph>::sort_UF_nodes_by_increasing_energy()
  {
    // sort
    std::sort(uf_nodes_els.begin(), uf_nodes_els.end(), UF_node_energy_cmp() ); 
  }


  // u and v are the 2 nodes onto which we have just performed UF
  // 1. grab the mins of the 2 cc and see which one is the lowest 
  template <class Energy_landscape_graph>
  void T_Tomato<Energy_landscape_graph>::
  merge_highest_into_lowest_and_update_map(const UF_node_handle u, const UF_node_handle v, bool check)
  {
    // 1. grab the leaders of the cc of u and v
    UF_node_handle u_leader = m_ufe.find_set(u), v_leader = m_ufe.find_set(v);

    // and the 2 minima of these components
    EL_sample_ptr min_of_u = get_min_of_component_of_leader(u_leader), 
      min_of_v = get_min_of_component_of_leader(v_leader);

    EL_sample_ptr min_of_uv = (min_of_u->get_energy() < min_of_v->get_energy())?
      min_of_u : min_of_v;

    EL_sample_ptr sample_u = u->data();
    EL_sample_ptr sample_v = v->data();

    // u always above
    assert(sample_u->get_energy() >= sample_v->get_energy());

    // depend on the context
    if (check)
      assert(min_of_u->get_energy() >= min_of_v->get_energy());
  
    // 2. union the ccs
    assert(m_ufe.is_leader(u_leader));
    assert(m_ufe.is_leader(v_leader));

    m_ufe.union_sets(u, v);
  
    // 3. who is leading now: we must have kept one leader
    bool u_ll = m_ufe.is_leader(u_leader);
    
    // // 4. update the maps
    // if (u_leader == v_leader) return;

    // assert(is_in_leader2min(u_leader));
    // assert(is_in_leader2min(v_leader));

    // typename std::map<UF_node_handle, EL_sample_ptr>::iterator 
    //   it_min_u = m_leader2min.find(u_leader); 
    // m_leader2min.erase(it_min_u);
  
    // assert(is_in_leader2min(v_leader));

    // typename std::map<UF_node_handle, EL_sample_ptr>::iterator 
    //   it_min_v = m_leader2min.find(v_leader);
    // m_leader2min.erase(it_min_v);
  
    // // insert the new leader with the updated min
    // if(u_ll) m_leader2min.insert( std::make_pair(u_leader, min_of_uv) );
    // else     m_leader2min.insert( std::make_pair(v_leader, min_of_uv) );
  

  }
  template <class Energy_landscape_graph>
  typename T_Tomato<Energy_landscape_graph>::UF_node_handle T_Tomato<Energy_landscape_graph>::
  get_uf_node_lowest_neighbour(UF_node_handle uf_u)
  {
   
    bool is_min =false;


    //get the sample
    EL_sample_ptr  sample = uf_u->data();

    //instance index is the same as the node in nng
    NNG_vertex u = sample->get_ii();
  
    //fetch the lowest neighbour of u, 's' for simple represents the gradient option, third bool stands for the direction of grad lowst = true, highest = false
    NNG_vertex lowest_neighbor = m_el_graph.get_approx_gradient(u, m_el_graph.get_nn_graph(), true, 's');
    
    //if is min
    if(u == lowest_neighbor) { 
      m_cpts[0].insert(sample); 
      if (m_pers_delta == 0) add_DT_vertex_with_info(sample, 0); 
  
    }

    // else   m_leader2min.insert( std::make_pair(uf_u, sample) );

    EL_sample_ptr sample_lowest_neighbor =  m_el_graph.get_sample_of(lowest_neighbor);

    return  get_UF_node_of(sample_lowest_neighbor);
  }

  template <class Energy_landscape_graph>
  bool T_Tomato<Energy_landscape_graph>::
  do_merge(EL_sample_ptr u, EL_sample_ptr v, EL_sample_ptr u_min, EL_sample_ptr v_min)
  {  
    assert(m_pers_delta >= 0);

    //ar : to do: investigate!
    //  if (els_u->get_energy() >= els_ib->get_energy()) return true;

    // keeping the first condition => saddles will belong only to the more deeper basins of the two considered
    // elevation drop between the pseudo-saddle els_u and the weak min less than the pers threshold
    
    bool is_higher_energy_min = is_higher_energy(u_min, v_min);

    double u_min_v_delta = m_el_graph.get_abs_delta_energy(v->get_ii(), u_min->get_ii());
    double v_min_u_delta = m_el_graph.get_abs_delta_energy(u->get_ii(), v_min->get_ii());

    //Warning: note, we are note sure where the "!" should be
    bool is_merging = 
      ( is_higher_energy_min && v_min_u_delta <= m_pers_delta) ||
      (!is_higher_energy_min && u_min_v_delta <= m_pers_delta);

    do_merge_counts[is_merging] ++;
  
    return is_merging;
  }

  //////////////////////////////////////////////////////////////////////////////////////////

  template <class Energy_landscape_graph>
  void  T_Tomato<Energy_landscape_graph>::
  process_lower_star_saddle_status(UF_node_handle u, UF_node_handle lowest_neighbour)
  {
    // NNG node and EL sample for node whose neighbors are checked not a
    //min
    if (u->data()->get_energy() ==  lowest_neighbour->data()->get_energy()) 
      return;

    std::vector<NNG_vertex> adjacent_vertices;

    m_el_graph.get_neighbours_of(u->data()->get_ii(), m_el_graph.get_nn_graph(), std::back_inserter(adjacent_vertices));

    assert(!adjacent_vertices.empty());

    // process the neighbours
    process_for_all_neighbours_of(u, lowest_neighbour, adjacent_vertices.begin(), adjacent_vertices.end());
			   
  }
  //ok

  ///////////////////////////////////////////////////////////////////////////////
  
  template <class Energy_landscape_graph>
  bool  T_Tomato<Energy_landscape_graph>::
  is_already_connected(EL_sample_ptr min_1, EL_sample_ptr min_2){

    return m_paired_mins.find(std::make_pair(min_1, min_2)) != m_paired_mins.end();
  }


  template <class Energy_landscape_graph>
  bool  T_Tomato<Energy_landscape_graph>::
  process_for_one_neighbour(UF_node_handle uf_u, UF_node_handle uf_lowest_neighbour, EL_sample_ptr sample_neighbour){

    UF_node_handle uf_neighbour = get_UF_node_of(sample_neighbour);

    EL_sample_ptr sample_u = uf_u->data();

    
    // this neighbour is the lowest one!
    if(sample_neighbour->get_ii() == uf_lowest_neighbour->data()->get_ii())return false;   

    // this one is above
    if(sample_neighbour->get_energy() > sample_u->get_energy()) return false;

    //if th the neighbour flows to a same min, nothing to do
    if (m_ufe.find_set(uf_u) == m_ufe.find_set(uf_neighbour))     return false;
  
    // retrieve the min of the components to which sample_u and the sample_neighbour belong to
    EL_sample_ptr u_min =  get_min_of_component_of_leader(m_ufe.find_set(uf_u));
    EL_sample_ptr neighbour_min = get_min_of_component_of_leader(m_ufe.find_set(uf_neighbour));
    

    EL_sample_ptr highest_min = is_higher_energy(neighbour_min, u_min)? neighbour_min : u_min ;
    EL_sample_ptr lowest_min  = is_higher_energy(u_min, neighbour_min)? neighbour_min : u_min ;
    // check if they should merge
    if (m_pers_delta == 0) {
      if (!is_already_connected(lowest_min, highest_min) && !is_DT_vertex_of_data(sample_u)){
	add_DT_vertex_with_info(sample_u,1);   
	add_DT_edge_from_data(sample_u, lowest_min);
	add_DT_edge_from_data(sample_u, highest_min);
	m_cpts[1].insert(sample_u);    
	m_paired_mins.insert(std::make_pair(lowest_min, highest_min));
      }
    }
    if (!do_merge(sample_u, sample_neighbour, u_min, neighbour_min)) return false;
    // add_DT_vertex_with_info(sample_u,1);   

    // add_DT_edge_from_data(sample_u, get_highest_cpt_in_cc_of(highest_min));
    // add_DT_edge_from_data(sample_u, get_highest_cpt_in_cc_of(lowest_min));
    m_cpts[1].insert(sample_u);   


  
    // record persistence interval /ar ->for the moment ps intervals of persistence 0 removed!!
  
    if (!is_ps_paired_min(highest_min) && highest_min->get_energy() != sample_u->get_energy()){

      m_ps_intervals.push_back( std::make_pair(highest_min->get_energy(),sample_u->get_energy()));
      // min is now paired
      m_ps_paired_mins.insert(highest_min);
    }
  
    merge_highest_into_lowest_and_update_map(get_UF_node_of(highest_min),
					     get_UF_node_of(lowest_min),
					     true);

    return true;

  }

  ///////////////////////////////////////////////////////////////////////////////
  template <class Energy_landscape_graph>
  void T_Tomato<Energy_landscape_graph>::set_infinite_pers_delta(){
    set_pers_delta(uf_nodes_els.back(), uf_nodes_els.front());
  }
  template <class Energy_landscape_graph>
  void T_Tomato<Energy_landscape_graph>::run_persistence(UF_node_handle u)
  {
    // get lowest neighbour and insert into cpts[0] if the sample contained in u is a minima
  
    UF_node_handle  uf_lowest_neighbour = get_uf_node_lowest_neighbour(u);

    if (is_saddle_of_index(u->data(), 0))return;
  
    // perform the union with the cc of the lowest neighbour
    merge_highest_into_lowest_and_update_map(u, uf_lowest_neighbour, false);
  
    process_lower_star_saddle_status(u, uf_lowest_neighbour);
  }

  ///////////////////////////////////////////////////////////////////////////////////////////////////////////

  template <class Energy_landscape_graph>
  void T_Tomato<Energy_landscape_graph>::run_persistence_algo()
  { std::cout<<std::setprecision(20);
    //if( m_pers_delta < 0) set_pers_delta(uf_nodes_els.back(), uf_nodes_els.front());
    run_persistence(uf_nodes_els.begin(), uf_nodes_els.end());
    std::cout<<"Nb of cc after all allowed merges have occured: "<<m_ufe.get_number_of_independent_sets()<<std::endl;

  }

  
  template <class Energy_landscape_graph>
  void T_Tomato<Energy_landscape_graph>::compute_basins()
  {
    std::cout << "+++T_Tomato::compute_basins...\n";

    prepare_UF_nodes();

    sort_UF_nodes_by_increasing_energy();

    run_persistence_algo();  
  
    std::cout << "---T_Tomato::compute_basins\n\n";
  }
  
  template <class Energy_landscape_graph>
  void T_Tomato<Energy_landscape_graph>::dump_basins(std::ostream& out)
  {
  
    Leaders_iterator lib = m_ufe.leaders_begin(), lie = m_ufe.leaders_end();
    
    for(; lib != lie; lib++){
      
    UF_node_handle  leader = *lib;
    
    EL_sample_ptr  min_cc = get_min_of_component_of_leader(leader);
        
      boost::format fm("basin-min-ii:%d; basin-min-energy: %.5f; basin-size: %d\n");
      fm % min_cc->get_ii() %  min_cc->get_energy() % (m_ufe.get_size_of_independent_set(*lib));
    
      out<< fm.str();
      
      // and the children
      Independent_set_iterator cib = m_ufe.independent_set_begin(*lib), cie = m_ufe.independent_set_end(*lib);
      
      for(; cib != cie; cib++)
        if(*cib != *lib){
	EL_sample_ptr  child = (*cib)->data();
  	dump_basin_node(child, out);
        } // samples in basin
      
      out << "\n\n";

    }//all leaders
  }
  template <class Energy_landscape_graph>
  void T_Tomato<Energy_landscape_graph>::dump_basin_node(EL_sample_ptr s, std::ostream& out){
    boost::format fm("[ii:%d; e:%.3f;] ");
    fm %  s->get_ii() % s->get_energy() ;
    out<< fm.str();
  }

}//end namespace CADS
#endif

