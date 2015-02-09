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

      typedef typename boost::vertex_bundle_type<Graph>::type                                    EL_sample_ptr;

      typedef std::vector<EL_sample_ptr>                                                         EL_sample_ptr_vector;
  
      typedef std::set<EL_sample_ptr>                                                            EL_sample_ptr_set;

      typedef std::vector<EL_sample_ptr_set>                                                     EL_sample_ptr_set_vector;

          
      typedef typename Graph_traits::vertex_descriptor                                           Vertex;

      typedef typename Graph_traits::edge_descriptor                                             Edge;

      typedef typename Graph_traits::vertex_iterator                                             Vertex_iterator;

      typedef typename Graph_traits::out_edge_iterator                                           Out_edge_iterator;


      //union find engine
      typedef SBL::CADS::Union_find_default                                                      Union_find_engine; 

      typedef typename Union_find_engine::Vertex*                                                UF_node_handle;

      typedef typename Union_find_engine::Leaders_iterator                                       Leaders_iterator;

      typedef typename Union_find_engine::Independent_set_iterator                               Independent_set_iterator;
  
      // list of persistence intervals
      typedef std::list< std::pair<double, double> > Intervals;
  

      // Comparator to sort UF nodes by increasing height
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  
      typedef typename std::vector<UF_node_handle>                   UF_nodes_vector;
  
      class UF_node_height_cmp{

      public:
	Graph* m_G;
	// for the comparator to access the property maps
    
	bool operator()(UF_node_handle ufu, UF_node_handle ufv){
	  EL_sample_ptr su, sv;
	  su = ufu->data();
	  sv = ufv->data(); 

	  return GetHeight()(su) < GetHeight()(sv);
	}
      };
  

    protected:  
      Graph& m_G;

      Union_find_engine       m_ufe;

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

      UF_nodes_vector uf_nodes_els; //sorted by increasing height
      UF_nodes_vector uf_nodes_iis;//sorted by increasing ii
  

    protected:

      double get_abs_delta_height(EL_sample_ptr u, EL_sample_ptr v)const{
	double delta = GetHeight()(u) - GetHeight()(v);
	if(delta < 0)
	  delta *= -1;
	return delta;
      }

      void set_pers_delta(UF_node_handle u, UF_node_handle v){
	this->m_pers_delta = get_abs_delta_height(u->data(), v->data());
      }
      void set_pers_delta(double pers_delta){
	this->m_pers_delta = pers_delta;
      }
  
      UF_node_handle get_UF_node_of(EL_sample_ptr el) const {return this->uf_nodes_iis[el->get_ii()];  }

    public:

      double get_pers_delta(void)const{return this->m_pers_delta;}
  
      T_Tomato(Graph& G, double pers_delta, Intervals& ps_intervals) : 
	m_G(G), m_pers_delta(pers_delta), m_ps_intervals(ps_intervals),do_merge_counts(2, 0){
	this->init();
	this->compute_basins();
      }

      unsigned get_number_of_critical_points_of_index(unsigned index)const{
	if(index >= 2)
	  return 0;
	else
	  return this->m_cpts[index].size();
      }

      void get_critical_points_of_index(EL_sample_ptr_set& cpts, unsigned index){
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

	this->m_ufe.reset();

	// m_leader2min.clear();
      
	this->init();
	this->set_pers_delta(pers_delta);
	this->run_persistence_algo();


      }



      void prepare_UF_nodes();

      void sort_UF_nodes_by_increasing_height();

      void dump_UF_nodes_sorted_by_increasing_height();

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
    
	Independent_set_iterator lib = this->m_ufe.independent_set_begin(uf_u), lie = this->m_ufe.independent_set_end(uf_u);

	for(; lib != lie; lib++){
	  EL_sample_ptr t = (*lib)->data();
	  if( GetHeight()(lowest) > GetHeight()(t)) lowest = t;
	}
    
	return lowest;
      }
      bool is_merged(const UF_node_handle u,const UF_node_handle v)const{
	if (u == v) return true;
	else return false;
      }

      bool is_higher_height(const EL_sample_ptr u, const EL_sample_ptr v)const{
	return (GetHeight()(u) > GetHeight()(v));
      }

      bool is_saddle_of_index(const EL_sample_ptr u, unsigned index)const{
	assert(this->m_cpts.size() > index);
	return (this->m_cpts[index].find(u) != this->m_cpts[index].end());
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

	  EL_sample_ptr sample =  this->m_G[*it];

	  bool b = this->process_for_one_neighbour(uf_u, uf_lowest_neighbor, sample);
	  //	std::cout << uf_u->data()->get_ii() << " " << b << " " << is_saddle_of_index(uf_u->data(), 1) << std::endl;
	  //	assert(b == is_saddle_of_index(uf_u->data(), 1));
	  if(b)
	    return;
	}
    
      }

      bool is_ps_paired_min(EL_sample_ptr u){
	return (this->m_ps_paired_mins.find(u) != this->m_ps_paired_mins.end());

      }

      bool is_already_connected(EL_sample_ptr min_1, EL_sample_ptr min2);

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

      void run_persistence(UF_node_handle u);

      void dump_basin_node(EL_sample_ptr els, std::ostream& out);

      void dump_basins(std::ostream& out);

      void count_samples_by_cpt() const;

      void compute_basins();

      void dump_minima_and_saddles(std::ostream& out){
	typename EL_sample_ptr_set::iterator it = this->m_cpts[0].begin();
	unsigned index = 0;
	for (; it != this->m_cpts[0].end() ; it++) out << index << *(*it)<<std::endl;
	it = this->m_cpts[1].begin();index++;
	for (; it != this->m_cpts[1].end() ; it++) out << index << *(*it) <<std::endl;
	
      }

      EL_sample_ptr get_highest_cpt_in_cc_of(EL_sample_ptr s){

	EL_sample_ptr highest_cpt;
	highest_cpt = s;
	UF_node_handle leader = this->m_ufe.find_set(this->get_UF_node_of(s));
    
	Independent_set_iterator lib = this->m_ufe.independent_set_begin(leader), lie = this->m_ufe.independent_set_end(leader);
	for(; lib != lie; lib++){
	  EL_sample_ptr t = (*lib)->data();
	  if (this->is_saddle_of_index(t,0) || this->is_saddle_of_index(t,1))
	    {
	      if( GetHeight()(highest_cpt) < GetHeight()(t)) highest_cpt = t;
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
      this->uf_nodes_iis.reserve(n);  this->uf_nodes_iis.resize(n);
      this->uf_nodes_els.reserve(n);  this->uf_nodes_els.resize(n);
      for(unsigned i = 0; i < n; i++)
	this->m_ufe.make_set();

      for (Vertex_iterator vib = boost::vertices(this->m_G).first; vie != boost::vertices(this->m_G).second; vib++){
	
	Vertex u = *vib;
      	EL_sample_ptr sample_u = this->m_G[u];
	UF_node_handle h = this->m_ufe[u];//this is make_set

	// // set up the map
	// m_leader2min.insert( std::make_pair(h, sample_u) );
    
	this->uf_nodes_iis[sample_u->get_ii()] =  h;
	this->uf_nodes_els[sample_u->get_ii()] =  h;
      }
  
    }

    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::sort_UF_nodes_by_increasing_height()
    {
      // sort
      std::sort(this->uf_nodes_els.begin(), this->uf_nodes_els.end(), UF_node_height_cmp() ); 
    }


    // u and v are the 2 nodes onto which we have just performed UF
    // 1. grab the mins of the 2 cc and see which one is the lowest 
    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::
    merge_highest_into_lowest_and_update_map(const UF_node_handle u, const UF_node_handle v, bool check)
    {
      // 1. grab the leaders of the cc of u and v
      UF_node_handle u_leader = this->m_ufe.find_set(u), v_leader = this->m_ufe.find_set(v);

      // and the 2 minima of these components
      EL_sample_ptr min_of_u = this->get_min_of_component_of_leader(u_leader), 
	min_of_v = this->get_min_of_component_of_leader(v_leader);

      EL_sample_ptr min_of_uv = (GetHeight()(min_of_u) < GetHeight()(min_of_v))?
	min_of_u : min_of_v;

      EL_sample_ptr sample_u = u->data();
      EL_sample_ptr sample_v = v->data();

      // u always above
      assert(GetHeight()(sample_u) >= GetHeight()(sample_v));

      // depend on the context
      if (check)
	assert(GetHeight()(min_of_u) >= GetHeight()(min_of_v));
  
      // 2. union the ccs
      assert(this->m_ufe.is_leader(u_leader));
      assert(this->m_ufe.is_leader(v_leader));

      this->m_ufe.union_sets(u, v);
  
      // 3. who is leading now: we must have kept one leader
      bool u_ll = this->m_ufe.is_leader(u_leader);
    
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
    typename T_Tomato<Graph, GetHeight, GetApproximatedGradient>::UF_node_handle T_Tomato<Graph, GetHeight, GetApproximatedGradient>::
    get_uf_node_lowest_neighbour(UF_node_handle uf_u)
    {
   
      bool is_min =false;


      //get the sample
      EL_sample_ptr  sample = uf_u->data();

      //instance index is the same as the node in nng
      Vertex u = sample->get_ii();
  
      //fetch the lowest neighbour of u, 's' for simple represents the gradient option, third bool stands for the direction of grad lowst = true, highest = false
      Vertex lowest_neighbor = GetApproximatedGradient()(u, this->m_G);
    
      //if is min
      if(u == lowest_neighbor) { 
	this->m_cpts[0].insert(sample); 
  
      }

      // else   m_leader2min.insert( std::make_pair(uf_u, sample) );

      EL_sample_ptr sample_lowest_neighbor =  this->m_G[lowest_neighbor];

      return  this->get_UF_node_of(sample_lowest_neighbor);
    }

    template <class Graph, class GetHeight, class GetApproximatedGradient>
    bool T_Tomato<Graph, GetHeight, GetApproximatedGradient>::
    do_merge(EL_sample_ptr u, EL_sample_ptr v, EL_sample_ptr u_min, EL_sample_ptr v_min)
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
    process_lower_star_saddle_status(UF_node_handle u, UF_node_handle lowest_neighbour)
    {
      // NNG node and EL sample for node whose neighbors are checked not a
      //min
      if (GetHeight()(u->data()) ==  GetHeight()(lowest_neighbour->data())) 
	return;

      // process the neighbours
      this->process_for_all_neighbours_of(u, lowest_neighbour, 
					  boost::adjacent_vertices(u->data()->get_ii(), this->m_G).first, 
					  boost::adjacent_vertices(u->data()->get_ii(), this->m_G).second);
			   
    }
    //ok

    ///////////////////////////////////////////////////////////////////////////////
  
    template <class Graph, class GetHeight, class GetApproximatedGradient>
    bool  T_Tomato<Graph, GetHeight, GetApproximatedGradient>::
    is_already_connected(EL_sample_ptr min_1, EL_sample_ptr min_2){

      return this->m_paired_mins.find(std::make_pair(min_1, min_2)) != this->m_paired_mins.end();
    }


    template <class Graph, class GetHeight, class GetApproximatedGradient>
    bool  T_Tomato<Graph, GetHeight, GetApproximatedGradient>::
    process_for_one_neighbour(UF_node_handle uf_u, UF_node_handle uf_lowest_neighbour, EL_sample_ptr sample_neighbour){

      UF_node_handle uf_neighbour = this->get_UF_node_of(sample_neighbour);

      EL_sample_ptr sample_u = uf_u->data();

    
      // this neighbour is the lowest one!
      if(sample_neighbour->get_ii() == uf_lowest_neighbour->data()->get_ii())return false;   

      // this one is above
      if(GetHeight()(sample_neighbour) > GetHeight()(sample_u)) return false;

      //if th the neighbour flows to a same min, nothing to do
      if (this->m_ufe.find_set(uf_u) == this->m_ufe.find_set(uf_neighbour))     return false;
  
      // retrieve the min of the components to which sample_u and the sample_neighbour belong to
      EL_sample_ptr u_min =  this->get_min_of_component_of_leader(this->m_ufe.find_set(uf_u));
      EL_sample_ptr neighbour_min = this->get_min_of_component_of_leader(this->m_ufe.find_set(uf_neighbour));
    

      EL_sample_ptr highest_min = this->is_higher_height(neighbour_min, u_min)? neighbour_min : u_min ;
      EL_sample_ptr lowest_min  = this->is_higher_height(u_min, neighbour_min)? neighbour_min : u_min ;
      // check if they should merge
      if (this->m_pers_delta == 0) {
	if (!this->is_already_connected(lowest_min, highest_min)){
	  this->m_cpts[1].insert(sample_u);    
	  this->m_paired_mins.insert(std::make_pair(lowest_min, highest_min));
	}
      }
      if (!this->do_merge(sample_u, sample_neighbour, u_min, neighbour_min)) return false;
      this->m_cpts[1].insert(sample_u);   


  
      // record persistence interval /ar ->for the moment ps intervals of persistence 0 removed!!
  
      if (!is_ps_paired_min(highest_min) && GetHeight()(highest_min) != GetHeight()(sample_u)){

	m_ps_intervals.push_back( std::make_pair(GetHeight()(highest_min), GetHeight()(sample_u)));
	// min is now paired
	m_ps_paired_mins.insert(highest_min);
      }
  
      merge_highest_into_lowest_and_update_map(get_UF_node_of(highest_min),
					       get_UF_node_of(lowest_min),
					       true);

      return true;

    }

    ///////////////////////////////////////////////////////////////////////////////
    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::set_infinite_pers_delta(){
      set_pers_delta(uf_nodes_els.back(), uf_nodes_els.front());
    }
    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::run_persistence(UF_node_handle u)
    {
      // get lowest neighbour and insert into cpts[0] if the sample contained in u is a minima
  
      UF_node_handle  uf_lowest_neighbour = get_uf_node_lowest_neighbour(u);

      if (is_saddle_of_index(u->data(), 0))return;
  
      // perform the union with the cc of the lowest neighbour
      merge_highest_into_lowest_and_update_map(u, uf_lowest_neighbour, false);
  
      process_lower_star_saddle_status(u, uf_lowest_neighbour);
    }

    ///////////////////////////////////////////////////////////////////////////////////////////////////////////

    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::run_persistence_algo()
    { std::cout<<std::setprecision(20);
      //if( m_pers_delta < 0) set_pers_delta(uf_nodes_els.back(), uf_nodes_els.front());
      run_persistence(uf_nodes_els.begin(), uf_nodes_els.end());
      std::cout<<"Nb of cc after all allowed merges have occured: "<<m_ufe.get_number_of_independent_sets()<<std::endl;

    }

  
    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::compute_basins()
    {
      std::cout << "+++T_Tomato::compute_basins...\n";

      prepare_UF_nodes();

      sort_UF_nodes_by_increasing_height();

      run_persistence_algo();  
  
      std::cout << "---T_Tomato::compute_basins\n\n";
    }
  
    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::dump_basins(std::ostream& out)
    {
  
      Leaders_iterator lib = m_ufe.leaders_begin(), lie = m_ufe.leaders_end();
    
      for(; lib != lie; lib++){
      
	UF_node_handle  leader = *lib;
    
	EL_sample_ptr  min_cc = get_min_of_component_of_leader(leader);
        
	boost::format fm("basin-min-ii:%d; basin-min-height: %.5f; basin-size: %d\n");
	fm % min_cc->get_ii() %  GetHeight()(min_cc) % (m_ufe.get_size_of_independent_set(*lib));
    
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
    template <class Graph, class GetHeight, class GetApproximatedGradient>
    void T_Tomato<Graph, GetHeight, GetApproximatedGradient>::dump_basin_node(EL_sample_ptr s, std::ostream& out){
      boost::format fm("[ii:%d; e:%.3f;] ");
      fm %  s->get_ii() % GetHeight()(s) ;
      out<< fm.str();
    }

  }//end namespace CADS

}//end namespace SBL

#endif

