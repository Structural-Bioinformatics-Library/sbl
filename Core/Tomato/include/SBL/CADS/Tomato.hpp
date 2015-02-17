#ifndef _TOMATO_HPP
#define _TOMATO_HPP

#include <boost/format.hpp>

#include<set>
#include <limits>
#include <algorithm>

#include <SBL/CADS/Union_find.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/adj_list_serialize.hpp>

namespace SBL{

  namespace CADS{


    //i===============================================================================
    // Takes as input a graph data structure , and produces the  union-find data structure, 
    // where one node of UF represents an EL_sample
    // 
    //i===============================================================================

    template <class Graph, class GetHeight, class GetApproximatedGradient>
    class T_Tomato{

    public:
 
      typedef T_Tomato<Graph, GetHeight, GetApproximatedGradient>                                Self;

      typedef typename boost::graph_traits<Graph>                                                Graph_traits;

      typedef typename Graph_traits::vertex_descriptor                                           Vertex;
  
      // list of persistence intervals
      typedef std::list< std::pair<double, double> >                                             Intervals;

    private:

      typedef typename Graph_traits::edge_descriptor                                             Edge;

      typedef typename Graph_traits::vertex_iterator                                             Vertex_iterator;

      typedef typename Graph_traits::out_edge_iterator                                           Out_edge_iterator;
  
      typedef typename std::vector<Vertex>                                                       Vertex_vector;

      typedef std::set<Vertex>                                                                   Vertex_set;

      typedef std::vector<Vertex_set>                                                            Vertex_set_vector;


      //union find engine
      typedef SBL::CADS::Union_find_default                                                      Union_find_engine; 

      typedef typename Union_find_engine::Leaders_iterator                                       Leaders_iterator;

      typedef typename Union_find_engine::Independent_set_iterator                               Independent_set_iterator;
  

      // Comparator to sort vertices by increasing height
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  
      class Vertex_height_cmp{

      public:
	Graph* m_G;

	// for the comparator to access the property maps
    
	bool operator()(Vertex u, Vertex v){
	  return GetHeight()(u, *this->m_G) < GetHeight()(v, *this->m_G);
	}
      };
  

    protected:  
      Graph&              m_G;

      Union_find_engine   m_ufe;

      double              m_pers_delta;      // persistence threshold to merge basins

      //???
      std::vector<int>    do_merge_counts;
  
      Vertex_set_vector   m_cpts; //up to index one
  
      // // mapping a UF node to the minimum of its basin
      // std::map<UF_node_handle, EL_sample_ptr> m_leader2min;
  
      // list of persistence intervals
      Intervals&          m_ps_intervals;

      Vertex_set          m_ps_paired_mins;

      std::set< std::pair<Vertex, Vertex> > m_paired_mins;

      Vertex_vector       m_vertices_by_height; //sorted by increasing height  

    public:
  
      T_Tomato(Graph& G, double pers_delta, Intervals& ps_intervals) : 
	m_G(G),
	m_pers_delta(pers_delta), 
	do_merge_counts(2, 0),
	m_ps_intervals(ps_intervals)
	{
	this->init();
	this->compute_basins();
      }

    protected:

      double get_abs_delta_height(Vertex u, Vertex v)const{
	double delta = GetHeight()(u, this->m_G) - GetHeight()(v, this->m_G);
	if(delta < 0)
	  delta *= -1;
	return delta;
      }

      void set_pers_delta(Vertex u, Vertex v){
	this->m_pers_delta = get_abs_delta_height(u, v);
      }
      void set_pers_delta(double pers_delta){
	this->m_pers_delta = pers_delta;
      }
  
    public:

      double get_pers_delta(void)const{return this->m_pers_delta;}

      unsigned get_number_of_critical_points_of_index(unsigned index)const{
	if(index >= 2)
	  return 0;
	else
	  return this->m_cpts[index].size();
      }

      void get_critical_points_of_index(Vertex_set& cpts, unsigned index){
	assert(index < 2);
	cpts = this->m_cpts[index];
      }

      void get_ps_intervals(Intervals* intervals){
	intervals = &this->m_ps_intervals;
      }

      void init(){
	this->m_cpts.clear();
	this->m_cpts.reserve(2);
	this->m_cpts.resize(2);
      }
      void rerun(double pers_delta){

	this->reset_union_find();

	// m_leader2min.clear();
      
	this->init();
	this->set_pers_delta(pers_delta);
	this->run_persistence_algo();


      }



      void prepare_UF_nodes();


      //Union Find Operations

    private:

      template <class UnionFindVertex>
      Vertex get_vertex(UnionFindVertex* u)const
      {
	return u->get_union_find_index();
      }

      bool is_leader(Vertex u)const
      {
	return this->m_ufe.is_leader(this->m_ufe[u]);
      }

      void reset_union_find(void)
      {
	this->m_ufe.reset();
      }

      Vertex make_set(void)
      {
	return this->get_vertex(this->m_ufe.make_set());
      }

      Vertex find_set(Vertex u)
      {
	return this->get_vertex(this->m_ufe.find_set(this->m_ufe[u]));
      }

      Vertex union_sets(Vertex u, Vertex v)
      {
	return this->get_vertex(this->m_ufe.union_sets(this->m_ufe[u], this->m_ufe[v]));
      }

      Leaders_iterator leaders_begin(void)
      {
	return this->m_ufe.leaders_begin();
      }

      Leaders_iterator leaders_end(void)
      {
	return this->m_ufe.leaders_end();
      }

      Independent_set_iterator independent_set_begin(Vertex u)
      {
	return this->m_ufe.independent_set_begin(this->m_ufe[u]);
      }

      Independent_set_iterator independent_set_end(Vertex u)
      {
	return this->m_ufe.independent_set_end(this->m_ufe[u]);
      }

      unsigned get_number_of_independent_sets()
      {
	return this->m_ufe.get_number_of_independent_sets();
      }

      unsigned get_size_of_independent_set(Vertex u)
      {
	return this->m_ufe.get_size_of_independent_set(this->m_ufe[u]);
      }




      void sort_vertices_by_increasing_height();

      // grab the lowest EL sample of a UF cc
  
      // EL_sample_ptr get_min_of_component_of_leader(UF_node_handle uf_u){
      //   typename std::map<UF_node_handle, EL_sample_ptr>::iterator 
      //     it = m_leader2min.find(uf_u);
      //   assert(it != m_leader2min.end() );
      //   return (*it).second;}
      Vertex get_min_of_component_of_leader(Vertex u){

	Vertex lowest = u;
    
	Independent_set_iterator lib = this->independent_set_begin(u), 
	  lie = this->independent_set_end(u);

	for(; lib != lie; lib++){
	  Vertex t = this->get_vertex(*lib);
	  if(GetHeight()(lowest, this->m_G) > GetHeight()(t, this->m_G)) lowest = t;
	}
	
	return lowest;
      }

      bool is_higher_height(Vertex u, Vertex v)const{
	return (GetHeight()(u, this->m_G) > GetHeight()(v, this->m_G));
      }

      bool is_saddle_of_index(Vertex u, unsigned index)const{
	assert(this->m_cpts.size() > index);
	return (this->m_cpts[index].find(u) != this->m_cpts[index].end());
      }

      // bool is_in_leader2min(UF_node_handle u) const{
      //   return m_leader2min.find(u) != m_leader2min.end();
      // }
      void merge_highest_into_lowest_and_update_map(Vertex u, Vertex v, bool check);

      Vertex get_lowest_neighbour(Vertex u);

      bool do_merge(Vertex u, Vertex v, Vertex u_min, Vertex v_min);

      void process_lower_star_saddle_status(Vertex u, Vertex low);

      bool process_for_one_neighbour(Vertex u, Vertex lowest_neighbor, Vertex v);

      template <class InputIterator>
      void process_for_all_neighbours_of(Vertex u, Vertex lowest_neighbor,
					 InputIterator begin, InputIterator end){
			     
	// std::cout << uf_u->data()->get_ii() << " processing" << std::endl;
	for(InputIterator it = begin; it != end; it++){

	  bool b = this->process_for_one_neighbour(u, lowest_neighbor, *it);
	  //	std::cout << uf_u->data()->get_ii() << " " << b << " " << is_saddle_of_index(uf_u->data(), 1) << std::endl;
	  //	assert(b == is_saddle_of_index(uf_u->data(), 1));
	  if(b)
	    return;
	}
    
      }

      bool is_ps_paired_min(Vertex u){
	return (this->m_ps_paired_mins.find(u) != this->m_ps_paired_mins.end());

      }

      bool is_already_connected(Vertex min_1, Vertex min2);

      void set_infinite_pers_delta();
      void run_persistence_algo();

      template <class InputIterator> 
      void run_persistence(InputIterator begin, InputIterator end){

	std::cout<<"++Processing all samples++"<<std::endl;

	// boost::progress_display show_progress(std::distance(begin,end));

	for(InputIterator it = begin; it != end; it++){
	  // ++show_progress;
      
	  this->run_persistence(*it);
	}
	std::cout<<"--Processing all samples--"<<std::endl;

      }

      void run_persistence(Vertex u);

      void dump_basin_node(Vertex els, std::ostream& out);

      void dump_basins(std::ostream& out);

      void count_samples_by_cpt() const;

      void compute_basins();

      void dump_minima_and_saddles(std::ostream& out){
	typename Vertex_set::iterator it = this->m_cpts[0].begin();
	unsigned index = 0;
	for (; it != this->m_cpts[0].end() ; it++) out << index << *this->m_G[*it] <<std::endl;
	it = this->m_cpts[1].begin();index++;
	for (; it != this->m_cpts[1].end() ; it++) out << index << *this->m_G[*it] <<std::endl;
	
      }

      Vertex get_highest_cpt_in_cc_of(Vertex s){

	Vertex highest_cpt = s;
	Vertex leader = this->find_set(s);
    
	Independent_set_iterator lib = this->independent_set_begin(leader), 
	  lie = this->independent_set_end(leader);
	for(; lib != lie; lib++){
	  Vertex t = this->get_vertex(*lib);
	  if (this->is_saddle_of_index(t,0) || this->is_saddle_of_index(t,1))
	    {
	      if( GetHeight()(highest_cpt, this->m_G) < GetHeight()(t, this->m_G)) highest_cpt = t;
	    }
	}
    
	assert(this->is_saddle_of_index(highest_cpt,0) || this->is_saddle_of_index(highest_cpt,1));
	return highest_cpt;
      }
    };



    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::prepare_UF_nodes()
    {
      unsigned n = boost::num_vertices(this->m_G);
      for(unsigned i = 0; i < n; i++)
	this->m_vertices_by_height.push_back(this->make_set());
    }

    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::sort_vertices_by_increasing_height()
    {
      // sort
      Vertex_height_cmp cmp;
      cmp.m_G = &this->m_G;
      std::sort(this->m_vertices_by_height.begin(), this->m_vertices_by_height.end(), cmp); 
    }


    // u and v are the 2 nodes onto which we have just performed UF
    // 1. grab the mins of the 2 cc and see which one is the lowest 
    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::
    merge_highest_into_lowest_and_update_map(Vertex u, Vertex v, bool check)
    {
      // 1. grab the leaders of the cc of u and v
      Vertex u_leader = this->find_set(u), v_leader = this->find_set(v);

      // and the 2 minima of these components
      Vertex min_of_u = this->get_min_of_component_of_leader(u_leader), 
	min_of_v = this->get_min_of_component_of_leader(v_leader);
      
      Vertex min_of_uv = (GetHeight()(min_of_u, this->m_G) < GetHeight()(min_of_v, this->m_G))?
	min_of_u : min_of_v;

      // u always above
      assert(GetHeight()(u, this->m_G) >= GetHeight()(v, this->m_G));

      // depend on the context
      if (check)
	assert(GetHeight()(min_of_u, this->m_G) >= GetHeight()(min_of_v, this->m_G));
  
      // 2. union the ccs
      assert(this->is_leader(u_leader));
      assert(this->is_leader(v_leader));

      this->union_sets(u, v);
  
      // 3. who is leading now: we must have kept one leader
      // bool u_ll = this->is_leader(u_leader);
    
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
    template <class Graph, class GetHeight, class GetApproximatedGradient>
    typename T_Tomato<Graph, GetHeight, GetApproximatedGradient>::Vertex
    T_Tomato<Graph, GetHeight, GetApproximatedGradient>::
    get_lowest_neighbour(Vertex u)
    {
  
      //fetch the lowest neighbour of u, 's' for simple represents the gradient option, third bool stands for the direction of grad lowst = true, highest = false
      Vertex lowest_neighbor = GetApproximatedGradient()(u, this->m_G);
    
      //if is min
      if(u == lowest_neighbor) { 
	this->m_cpts[0].insert(u); 
      }

      // else   m_leader2min.insert( std::make_pair(uf_u, sample) );

      return lowest_neighbor;
    }

    template <class Graph, class GetHeight, class GetApproximatedGradient>
    bool T_Tomato<Graph, GetHeight, GetApproximatedGradient>::
    do_merge(Vertex u, Vertex v, Vertex u_min, Vertex v_min)
    {  
      assert(this->m_pers_delta >= 0);

      //ar : to do: investigate!
      //  if (GetHeight()(els_u) >= GetHeight()(els_ib)) return true;

      // keeping the first condition => saddles will belong only to the more deeper basins of the two considered
      // elevation drop between the pseudo-saddle els_u and the weak min less than the pers threshold
    
      bool is_higher_height_min = this->is_higher_height(u_min, v_min);

      double u_min_v_delta = this->get_abs_delta_height(v, u_min);
      double v_min_u_delta = this->get_abs_delta_height(u, v_min);

      //Warning: note, we are note sure where the "!" should be
      bool is_merging = 
	( is_higher_height_min && v_min_u_delta <= this->m_pers_delta) ||
	(!is_higher_height_min && u_min_v_delta <= this->m_pers_delta);

      this->do_merge_counts[is_merging] ++;
  
      return is_merging;
    }

    //////////////////////////////////////////////////////////////////////////////////////////

    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void  T_Tomato<Graph, GetHeight, GetApproximatedGradient>::
    process_lower_star_saddle_status(Vertex u, Vertex lowest_neighbour)
    {
      // NNG node and EL sample for node whose neighbors are checked not a
      //min
      if (GetHeight()(u, this->m_G) ==  GetHeight()(lowest_neighbour, this->m_G)) 
	return;

      // process the neighbours
      this->process_for_all_neighbours_of(u, lowest_neighbour, 
					  boost::adjacent_vertices(u, this->m_G).first, 
					  boost::adjacent_vertices(u, this->m_G).second);
			   
    }
    //ok

    ///////////////////////////////////////////////////////////////////////////////
  
    template <class Graph, class GetHeight, class GetApproximatedGradient>
    bool  T_Tomato<Graph, GetHeight, GetApproximatedGradient>::
    is_already_connected(Vertex min_1, Vertex min_2){

      return this->m_paired_mins.find(std::make_pair(min_1, min_2)) != this->m_paired_mins.end();
    }


    template <class Graph, class GetHeight, class GetApproximatedGradient>
    bool  T_Tomato<Graph, GetHeight, GetApproximatedGradient>::
    process_for_one_neighbour(Vertex u, Vertex lowest_neighbour, Vertex neighbour){

      // this neighbour is the lowest one!
      if(neighbour == lowest_neighbour)return false;   

      // this one is above
      if(GetHeight()(neighbour, this->m_G) > GetHeight()(u, this->m_G)) return false;

      //if th the neighbour flows to a same min, nothing to do
      if (this->find_set(u) == this->find_set(neighbour))     return false;
  
      // retrieve the min of the components to which sample_u and the sample_neighbour belong to
      Vertex u_min =  this->get_min_of_component_of_leader(this->find_set(u));
      Vertex neighbour_min = this->get_min_of_component_of_leader(this->find_set(neighbour));
    

      Vertex highest_min = this->is_higher_height(neighbour_min, u_min)? neighbour_min : u_min ;
      Vertex lowest_min  = this->is_higher_height(u_min, neighbour_min)? neighbour_min : u_min ;
      // check if they should merge
      if (this->m_pers_delta == 0) {
	if (!this->is_already_connected(lowest_min, highest_min)){
	  this->m_cpts[1].insert(u);    
	  this->m_paired_mins.insert(std::make_pair(lowest_min, highest_min));
	}
      }
      if (!this->do_merge(u, neighbour, u_min, neighbour_min)) return false;
      this->m_cpts[1].insert(u);   


  
      // record persistence interval /ar ->for the moment ps intervals of persistence 0 removed!!
  
      if (!this->is_ps_paired_min(highest_min) && GetHeight()(highest_min, this->m_G) != GetHeight()(u, this->m_G)){

	this->m_ps_intervals.push_back( std::make_pair(GetHeight()(highest_min, this->m_G), GetHeight()(u, this->m_G)));
	// min is now paired
	this->m_ps_paired_mins.insert(highest_min);
      }
  
      this->merge_highest_into_lowest_and_update_map(highest_min, lowest_min, true);

      return true;

    }

    ///////////////////////////////////////////////////////////////////////////////
    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::set_infinite_pers_delta(){
      set_pers_delta(m_vertices_by_height.back(), m_vertices_by_height.front());
    }
    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::run_persistence(Vertex u)
    {
      // get lowest neighbour and insert into cpts[0] if the sample contained in u is a minima
      
      Vertex  uf_lowest_neighbour = this->get_lowest_neighbour(u);

      if (this->is_saddle_of_index(u, 0))
	{
	  return;
	}
  
      // perform the union with the cc of the lowest neighbour
      this->merge_highest_into_lowest_and_update_map(u, uf_lowest_neighbour, false);
  
      this->process_lower_star_saddle_status(u, uf_lowest_neighbour);
    }

    ///////////////////////////////////////////////////////////////////////////////////////////////////////////

    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::run_persistence_algo()
    { std::cout<<std::setprecision(20);
      //if( m_pers_delta < 0) set_pers_delta(m_vertices_by_height.back(), m_vertices_by_height.front());
      this->run_persistence(this->m_vertices_by_height.begin(), this->m_vertices_by_height.end());
      std::cout<<"Nb of cc after all allowed merges have occured: "<<this->get_number_of_independent_sets()<<std::endl;

    }

  
    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::compute_basins()
    {
      std::cout << "+++T_Tomato::compute_basins...\n";

      this->prepare_UF_nodes();

      this->sort_vertices_by_increasing_height();

      this->set_infinite_pers_delta();

      this->run_persistence_algo();  
  
      std::cout << "---T_Tomato::compute_basins\n\n";
    }
  
    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::dump_basins(std::ostream& out)
    {
  
      Leaders_iterator lib = this->leaders_begin(), lie =this->leaders_end();
    
      for(; lib != lie; lib++){
      
	Vertex leader = this->get_vertex(*lib);
    
	Vertex min_cc = get_min_of_component_of_leader(leader);
        
	boost::format fm("basin-min-ii:%d; basin-min-height: %.5f; basin-size: %d\n");
	fm % min_cc %  GetHeight()(min_cc, this->m_G) % (this->get_size_of_independent_set(leader));
    
	out<< fm.str();
      
	// and the children
	Independent_set_iterator cib = this->independent_set_begin(leader), cie = this->independent_set_end(leader);
      
	for(; cib != cie; cib++)
	  if(*cib != *lib){
	    Vertex child = this->get_vertex(*cib);
	    dump_basin_node(child, out);
	  } // samples in basin
      
	out << "\n\n";

      }//all leaders
    }
    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::dump_basin_node(Vertex s, std::ostream& out){
      boost::format fm("[ii:%d; e:%.3f;] ");
      fm %  s % GetHeight()(s, this->m_G) ;
      out<< fm.str();
    }

  }//end namespace CADS

}//end namespace SBL

#endif

