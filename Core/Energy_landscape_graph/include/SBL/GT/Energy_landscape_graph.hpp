#ifndef _SBL_GT_ENERGY_LANDSCAPE_GRAPH_HPP
#define _SBL_GT_ENERGY_LANDSCAPE_GRAPH_HPP

/*****************************************************************************//**
\file Energy_landscape_graph.hpp

\brief Defines the classes T_ELSample and T_Energy_landscape_graph 
**********************************************************************************/

#include <algorithm>
#include <ctime>
#include <math.h>
#include <boost/graph/subgraph.hpp>
#include <boost/graph/connected_components.hpp>
#include <boost/iterator/transform_iterator.hpp>
#include <boost/iterator/filter_iterator.hpp>
#include <boost/serialization/nvp.hpp>
#include <boost/serialization/split_member.hpp>
#include <boost/serialization/base_object.hpp>
#include <boost/graph/adj_list_serialize.hpp>
#include  <set>
//#include <ABS-models/Sample_representation.hpp>


/*****************************************************************************//**
\class T_ELSample

\brief The class T_ELSample specialises the class SampleRep

\details The specialization consists of adding an elevation and an
instance index (which uniquely identifies this sample).
**********************************************************************************/
template<class SampleRep>
class T_ELSample : public SampleRep{

template <class ELSample ,class NNGTraits>
friend class T_Energy_landscape_graph_data_structure;
public:

public:

  typedef T_ELSample<SampleRep>                        EL_sample;

  typedef SampleRep                                    Base;
  

protected:

  //!Function value associated with the sample
  double m_energy;

  //!Index
  unsigned m_ii;

  static unsigned s_nb_instances ;
 
public:
  T_ELSample(): Base(), m_ii(s_nb_instances++){}
public:
  // Construction
  T_ELSample(const EL_sample& sample): Base(sample), m_energy(sample.m_energy), m_ii(sample.m_ii){}
  T_ELSample(const Base& sample, double energy): Base(sample), m_energy(energy), m_ii(s_nb_instances++){}
  T_ELSample(double energy): Base(), m_energy(energy), m_ii(s_nb_instances++){}

  
  double& get_energy() {return m_energy;}
  double get_energy() const {return m_energy;}
  unsigned get_ii() const {return m_ii;}
  unsigned& get_ii() {return m_ii;}
  void set_energy(double energy) { m_energy = energy;}

  
  friend bool operator<(const EL_sample& s_1, const EL_sample& s_2){
    return s_1.get_ii() < s_2.get_ii();
  }
  friend bool operator==(const EL_sample& s_1, const EL_sample& s_2){
    return s_1.get_ii() == s_2.get_ii();
  }
  
  friend inline std::ostream& operator <<(std::ostream& out, const EL_sample& s){
    out<<" "<< (Base)s<<" "<<s.get_ii()<<" "<<s.get_energy();
    return out;
  }

    //Serialization
      
  public:

  friend class access;

  template <class Archive>
  inline void serialize(Archive& ar, unsigned version)
  {
    ar & boost::serialization::make_nvp("base", boost::serialization::base_object<SampleRep>(*this));
    ar & boost::serialization::make_nvp("index", get_ii());
    ar & boost::serialization::make_nvp("energy", get_energy());
  }//end serialization T_ELSample

      
    // template<class Archive>
    // void save(Archive& ar, const unsigned version)const
    // {
    //   boost::serialization::serialize(ar, (Base*)this, version);
    //   int index = this->get_ii();
    //   ar << boost::serialization::make_nvp("index", index);
    //   double energy = this->get_energy();
    //   ar << boost::serialization::make_nvp("energy", energy);
    // }
      
    // template<class Archive> 
    // void load(Archive& ar, const unsigned version)
    // {
    //   boost::serialization::serialize(ar, (Base*)this, version);
    //   int index;
    //   ar >> boost::serialization::make_nvp("index", index);
    //   // assert(index == this->get_ii());
    //   double energy;
    //   ar >> boost::serialization::make_nvp("energy", energy);
    //   this->m_energy = energy;
    // }
            
    // BOOST_SERIALIZATION_SPLIT_MEMBER();

};     
template <class SampleRep> unsigned T_ELSample<SampleRep>::s_nb_instances=0;


/*****************************************************************************//**
\class T_Energy_landscape_graph_data_structure

\brief This class contains an EL graph as attribute.

\details
**********************************************************************************/


template <class ELSample ,class NNGTraits>
class T_Energy_landscape_graph_data_structure{
  
public:
  //! Sample related types
  typedef ELSample                                                                EL_sample;

  typedef typename ELSample::Base                                                 Sample_representation;

  typedef EL_sample*                                                              EL_sample_ptr;

  typedef std::vector<EL_sample_ptr>                                              EL_samples_ptr_vector;
  
  typedef ELSample                                                                value_type;                                                             

  typedef value_type&                                                             reference;

  typedef const reference                                                         const_reference;

  //! Graph of nearest neighbors related types

  typedef NNGTraits                                                               NN_graph_traits;

  typedef typename NN_graph_traits::Graph                                         NN_graph;

  typedef typename NN_graph_traits::Vertex                                        NNG_vertex;

  typedef typename NN_graph_traits::Edge                                          NNG_edge;

  typedef typename NN_graph_traits::Vertex_iterator                               NNG_vertex_iterator;
  typedef typename NN_graph_traits::Edge_iterator                               NNG_edge_iterator;
  typedef typename NN_graph_traits::Adjacency_iterator                            NNG_adjacency_iterator;
  typedef typename NN_graph_traits::Out_edge_iterator                             NNG_out_edge_iterator;

  typedef std::set<NNG_vertex>                                                    NNG_vertex_set;

  struct EL_samples_ptr_cmp{
    
  public:
    bool operator()(EL_sample_ptr el1, EL_sample_ptr el2)const{

      return (*el1 == *el2);

    }
  };
         
  struct Is_lower_energy{

    //Attribute
  protected:
    const NN_graph& m_graph;

    //Constructor
  public:
    Is_lower_energy(const NN_graph& graph):m_graph(graph){}
    //Functor
  public:

    bool operator()(EL_sample_ptr el1, EL_sample_ptr el2)const{
      if (el1->get_energy() < el2->get_energy()) 
	return true;
      else if (el1->get_energy() == el2->get_energy())
	return el1->get_ii() < el2->get_ii();
      return false;
    }

    bool operator()(NNG_vertex u, NNG_vertex v)const{
      return (*this)(m_graph[u].sample, m_graph[v].sample);
    }

  };
         
  struct Is_equal_energy{

    //Attribute
  protected:
    const NN_graph& m_graph;

    //Constructor
  public:
    Is_equal_energy(const NN_graph& graph):m_graph(graph){}
    //Functor
  public:

    bool operator()(EL_sample_ptr el1, EL_sample_ptr el2)const{
      return (el1->get_energy() == el2->get_energy()) ;
    }
  };
  

  struct Get_sample_ptr_from_nng_vertex{

    typedef EL_sample_ptr result_type;
    const NN_graph& m_graph;
    Get_sample_ptr_from_nng_vertex(const NN_graph& graph): m_graph(graph){}
   result_type operator()(NNG_vertex u)const{
      return m_graph[u].sample;
    }

  };

  template <class InputIterator>
  boost::transform_iterator<Get_sample_ptr_from_nng_vertex, InputIterator>
  samples_ptr_iterator(InputIterator it, const NN_graph& graph)const
  {
    return boost::transform_iterator<Get_sample_ptr_from_nng_vertex, 
				     InputIterator>
      (it, Get_sample_ptr_from_nng_vertex(graph));
  }

  template <class InputIterator>
  boost::transform_iterator<Get_sample_ptr_from_nng_vertex, InputIterator>
  samples_ptr_begin(InputIterator begin, const NN_graph& graph)const
  {
    return this->samples_ptr_iterator(begin, graph);
  }

  template <class InputIterator>
  boost::transform_iterator<Get_sample_ptr_from_nng_vertex, InputIterator>
  samples_ptr_end(InputIterator end, const NN_graph& graph)const
  {
    return this->samples_ptr_iterator(end, graph);
  }


  template <class InputIterator>
  boost::transform_iterator<Get_sample_ptr_from_nng_vertex, InputIterator>
  samples_ptr_begin(InputIterator begin)const
  {
    return this->samples_ptr_iterator(begin, this->m_nn_graph);
  }

  template <class InputIterator>
  boost::transform_iterator<Get_sample_ptr_from_nng_vertex, InputIterator>
  samples_ptr_end(InputIterator end)const
  {
    return this->samples_ptr_iterator(end, this->m_nn_graph);
  }

  boost::transform_iterator<Get_sample_ptr_from_nng_vertex, NNG_vertex_iterator>
  samples_ptr_begin(void)const
  {
    return this->samples_ptr_iterator(this->vertices_begin(), this->m_nn_graph);
  }

  boost::transform_iterator<Get_sample_ptr_from_nng_vertex, NNG_vertex_iterator>
  samples_ptr_end(void)const
  {
    return this->samples_ptr_iterator(this->vertices_end(), this->m_nn_graph);
  }


protected:

  //! Container of EL samples
  EL_samples_ptr_vector m_el_samples;

  //! Graph connecting the samples
  NN_graph m_nn_graph;              

public:
  T_Energy_landscape_graph_data_structure() {}
  
  T_Energy_landscape_graph_data_structure(EL_samples_ptr_vector& el_samples): m_el_samples(el_samples) {}


  ~T_Energy_landscape_graph_data_structure(void);

  //!Reserve the size of the samples container

  void reserve_size_for_samples(unsigned int s){m_el_samples.reserve(s);}
  

  
  void push_back(const_reference sample){
    m_el_samples.push_back(new EL_sample(sample));
  }

  void set_samples(EL_samples_ptr_vector& el_samples) {m_el_samples = el_samples;}

  unsigned get_dimension(){return (*m_el_samples.begin())->dimension();}
  
  //!Retrieves a vector of doubles, corresponding to max(s[i])-min(s[i]) and last value the same for the energy
 

  unsigned int dimension() const {assert(m_el_samples.size()>0); return m_el_samples[0]->dimension();}
  

  //! Returns the number of samples
  unsigned size() const {return m_el_samples.size();}


  //! Sorts samples by increasing unique index
  void sort_samples_by_instance_index() {std::sort(m_el_samples.begin(), m_el_samples.end());}

  EL_samples_ptr_vector& get_samples() {return m_el_samples;}

  NN_graph& get_nn_graph() {return m_nn_graph;}
  //! Returns the nearest neighbour graph 
  const NN_graph& get_nn_graph()const {return m_nn_graph;}

  NNG_vertex_iterator vertices_begin(void)const{
    return boost::vertices(get_nn_graph()).first;
  }
  NNG_vertex_iterator vertices_end(void)const{
    return boost::vertices(get_nn_graph()).second;
  }

  NNG_vertex_iterator vertices_begin(const NN_graph& graph)const{
    return boost::vertices(graph).first;
  }
  NNG_vertex_iterator vertices_end(const NN_graph& graph)const{
    return boost::vertices(graph).second;
  }
  NNG_vertex_iterator vertices_begin(const NN_graph& graph){
    return boost::vertices(graph).first;
  }
  NNG_vertex_iterator vertices_end(const NN_graph& graph){
    return boost::vertices(graph).second;
  }
  //! build the NNG using the input builder
  //! \pre NNG is empty
  template <class DistanceType, class AlgoType, class NNGBuilder>
  void build_nn_graph(NNGBuilder& builder, AlgoType& algo)
  {
    builder.template operator()<AlgoType, DistanceType>(m_nn_graph, m_el_samples, algo);
  }
  
  
  template<class OutputIterator>
  OutputIterator sort_vertices_by_energy(const NN_graph& graph, OutputIterator out)const{

    std::vector<NNG_vertex> vertices(vertices_begin(graph), vertices_end(graph));
    std::sort(vertices.begin(), vertices.end(), Is_lower_energy(graph));

    assert(vertices.size() == boost::num_vertices(graph));
    return std::copy(vertices.begin(), vertices.end(), out);
  }

  //!All operations on the nodes of and nng with enertgy, previousy in psg_ds
  EL_sample_ptr get_sample_of(NNG_vertex& u)const {return(m_nn_graph)[u].sample;}

  double get_energy_of(NNG_vertex u)const{return get_sample_of(u)->get_energy();}

  double get_energy_diff_of(NNG_vertex u, NNG_vertex v) const {return get_energy_of(u) - get_energy_of(v);}

  double get_abs_delta_energy(NNG_vertex u, NNG_vertex v) const 
  {return fabs(get_energy_diff_of(u,v));}

  NNG_edge get_edge(NNG_vertex u ,NNG_vertex v)const
  {
    assert(boost::edge(u, v, m_nn_graph).second);
    return boost::edge(u, v, m_nn_graph).first;
  }

  bool is_edge(NNG_vertex u ,NNG_vertex v)const
  {
    return (boost::edge(u, v, m_nn_graph).second);
  }

  bool is_edge(NNG_edge e)const
  {
    return is_edge(boost::source(e, m_nn_graph),boost::target(e, m_nn_graph));
  }
  double get_distance_from_edge(NNG_edge e)const
  {

    return get(boost::edge_weight, m_nn_graph,e);
  }

  double get_distance_between_vertices(NNG_vertex u ,NNG_vertex v)const 
  {return get_distance_from_edge(get_edge(u,v)); }

  double  get_norm_energy_diff_of(NNG_vertex u, NNG_vertex v)const {
    double norm_energy_diff = 0;
    if (u != v){  norm_energy_diff = get_energy_diff_of(u,v) / get_distance_between_vertices(u,v);
    }
    return norm_energy_diff;

  }
  NN_graph& create_nng_subgraph(){
      return m_nn_graph.create_subgraph();
  }
  template <class OutputIterator>
  OutputIterator get_neighbours_of(NNG_vertex u, const NN_graph& graph, OutputIterator out)const{

    NNG_out_edge_iterator ib = out_edges(u, graph).first,
      ie = out_edges(u, graph).second;

    for (;ib!=ie;++ib){
      *out = target(*ib, graph); out++;
    }
  }
  NNG_vertex get_lowest_neighbour(NNG_vertex u,const NN_graph& graph, bool normalize)const{

    NNG_adjacency_iterator ib,ie;
    tie(ib,ie) = adjacent_vertices(u,graph);
    NNG_vertex lowest_neighbour = u;
    NNG_vertex nng_u = graph.local_to_global(u);

    for(; ib!=ie;++ib){
      if (normalize) {
	if ( get_norm_energy_diff_of(graph.local_to_global(*ib), nng_u) 
	     < get_norm_energy_diff_of(graph.local_to_global(lowest_neighbour),nng_u))
	  lowest_neighbour =*ib;
      }
      else{
	if ( get_energy_diff_of(graph.local_to_global(*ib), nng_u) 
	     < get_energy_diff_of(graph.local_to_global(lowest_neighbour), nng_u))
	  lowest_neighbour =*ib;
      }
    }
    return lowest_neighbour;
  }
  NNG_vertex get_lowest_neighbour(NNG_vertex u, bool normalize)const{

    NNG_adjacency_iterator ib,ie;
    tie(ib,ie) = adjacent_vertices(u,m_nn_graph);
    NNG_vertex lowest_neighbour = u;

    for(; ib!=ie;++ib){
      if (normalize) {
	if ( get_norm_energy_diff_of(*ib, u) 
	     < get_norm_energy_diff_of(lowest_neighbour,u))
	  lowest_neighbour =*ib;
      }
      else{
	if ( get_energy_diff_of(*ib,u) 
	     < get_energy_diff_of(lowest_neighbour, u)) lowest_neighbour =*ib;
      }
    }
    return lowest_neighbour;
  }
 
 
  NNG_vertex get_highest_neighbour(NNG_vertex u,const NN_graph& graph, bool normalize)const{

    NNG_adjacency_iterator ib,ie;
    tie(ib,ie) = adjacent_vertices(u,graph);
    NNG_vertex highest_neighbour = u;
    NNG_vertex nng_u = graph.local_to_global(u);
    for(; ib!=ie;++ib){
      if (normalize) {
	if ( get_norm_energy_diff_of(graph.local_to_global(*ib), nng_u) 
	     > get_norm_energy_diff_of(graph.local_to_global(highest_neighbour),nng_u)) 
	  highest_neighbour =*ib;
      }
      else{
	if ( get_energy_diff_of(graph.local_to_global(*ib), nng_u) 
	     > get_energy_diff_of(graph.local_to_global(highest_neighbour), nng_u))
	  highest_neighbour =*ib;
      }
    }

    return highest_neighbour;
  }

  
  NNG_vertex get_approx_gradient(NNG_vertex u,const NN_graph& graph, bool lowest, char gradient_opt)const{
    if (lowest){
      switch (gradient_opt){
      case 's' : return get_lowest_neighbour(u, graph, false); break;
      case 'n' : return get_lowest_neighbour(u, graph, true); break;
      }
    }
    else{
      switch (gradient_opt){
      case 's' : return get_highest_neighbour(u, graph, false); break;
      case 'n' : return get_highest_neighbour(u, graph, true); break;
      }
    }
  }
  // NNG_vertex get_approx_gradient(NNG_vertex u,const NN_graph& graph, bool lowest, char gradient_opt)const{
  //   if (lowest){
  //     switch (gradient_opt){
  //     case 's' : return get_lowest_neighbour(u, false); break;
  //     case 'n' : return get_lowest_neighbour(u, true); break;
  //     }
  //   }
  //   else{
  //     switch (gradient_opt){
  //     case 's' : return get_highest_neighbour(u, graph, false); break;
  //     case 'n' : return get_highest_neighbour(u, graph, true); break;
  //     }
  //   }
  // }
  NNG_vertex get_omega_plus_in_graph(NNG_vertex u_local, const NN_graph& graph, char gradient_opt)const{
     NNG_vertex omega_plus = u_local;
       
    
    while(get_approx_gradient(omega_plus, graph, true, gradient_opt) !=  omega_plus){
      omega_plus = get_approx_gradient(omega_plus, graph, true, gradient_opt); 
    }
    return  omega_plus;


  }  
  NNG_vertex get_omega_minus_in_graph(NNG_vertex u_local, const NN_graph& graph, char gradient_opt)const{
     NNG_vertex omega_minus = u_local;
       
    
    while(get_approx_gradient(omega_minus, graph, false, gradient_opt) !=  omega_minus){
      omega_minus = get_approx_gradient(omega_minus, graph, false, gradient_opt); 
    }
    return omega_minus;

  }

  double get_min_energy_diff_all_samples(){

    double min_energy_diff = std::numeric_limits<double>::max( );
    for(NNG_vertex_iterator vib = this->vertices_begin(); 
	vib != this->vertices_end(); vib++){
      NNG_adjacency_iterator nib = boost::adjacent_vertices(*vib, m_nn_graph).first;
      for (;nib !=  boost::adjacent_vertices(*vib, m_nn_graph).second; nib++){
	double energy_diff =  get_abs_delta_energy(*vib,*nib);
	if (min_energy_diff > energy_diff && energy_diff != 0)
	  min_energy_diff = energy_diff;
	}
    }
    return min_energy_diff;
  }

  void perturb_landscape(){
    assert(get_min_energy_diff_all_samples() > 0 && get_min_energy_diff_all_samples() < 1);
    double min_energy_diff = get_min_energy_diff_all_samples();
    std::cout<< "Min energy diff" << min_energy_diff <<std::endl;
    //    int inv_min_energy_diff = (int)floor(1./min_energy_diff);
    typename EL_samples_ptr_vector::iterator itb = m_el_samples.begin(), ite = m_el_samples.end();
    srand(std::time(NULL));
    for(; itb != ite; itb++) {
      //  double perturbation = 1. / (rand() %  (inv_min_energy_diff + 1)_energy_diff;
      double z = (double(rand()) / double(RAND_MAX))*min_energy_diff;
      assert(z <= min_energy_diff );
      (*itb)->set_energy( (*itb)->get_energy()+z);
    }
      
  }

  bool test_equal_values(){
    std::set<double>    values;
    typename EL_samples_ptr_vector::iterator itb = m_el_samples.begin(), ite = m_el_samples.end();
    for(; itb != ite; itb++) {
      values.insert((*itb)->get_energy());
    }
    return (values.size() ==  m_el_samples.size());
  }
  

  //Serialization
      
  public:

    friend class access;
      
    template<class Archive>
    void save(Archive& ar, const unsigned version)const
    {
      unsigned n = this->m_el_samples.size();
      ar << boost::serialization::make_nvp("number_of_samples", n);
      for(NNG_vertex_iterator it = this->vertices_begin(); 
      	  it != this->vertices_end(); it++)
      	{
      	  EL_sample* sample = this->m_nn_graph[*it].sample;
      	  ar << boost::serialization::make_nvp("sample", *sample);
      	} 

      typename NNGTraits::Graph_base base;
      for(NNG_vertex_iterator
      	    it = boost::vertices(this->m_nn_graph).first; 
      	  it != boost::vertices(this->m_nn_graph).second; it++)
      	boost::add_vertex(base);	
      for(NNG_edge_iterator
      	    it = boost::edges(this->m_nn_graph).first; it != boost::edges(this->m_nn_graph).second; it++)
      	{
      	  NNG_edge e = boost::add_edge(boost::source(*it, this->m_nn_graph),
      				       boost::target(*it, this->m_nn_graph),
      				       base).first;
      	  base[e] = this->m_nn_graph[*it];
      	}

      ar << boost::serialization::make_nvp("nn_graph", base);
    }
      
    template<class Archive> 
    void load(Archive& ar, const unsigned version)
    {
      unsigned n;
      ar >> boost::serialization::make_nvp("number_of_samples", n);
      for(unsigned i = 0; i < n; i++)
      	{
      	  EL_sample sample;
      	  ar >> boost::serialization::make_nvp("sample", sample);
      	  this->m_el_samples.push_back(new EL_sample(sample));
      	} 


      typename NNGTraits::Graph_base base;
      ar >> boost::serialization::make_nvp("nn_graph", base);
      for(typename boost::graph_traits<typename NNGTraits::Graph_base>::vertex_iterator
      	   it = boost::vertices(base).first; it != boost::vertices(base).second; it++)
      	boost::add_vertex(this->m_nn_graph);

      unsigned i = 0;
      for(NNG_vertex_iterator it = this->vertices_begin(); 
      	  it != this->vertices_end(); it++, i++)
      	this->m_nn_graph[*it].sample = this->m_el_samples[i];
	
      for(typename boost::graph_traits<typename NNGTraits::Graph_base>::edge_iterator
      	   it = boost::edges(base).first; it != boost::edges(base).second; it++)
      	{
      	  NNG_edge e = boost::add_edge(boost::source(*it, base),
      				       boost::target(*it, base),
      				       this->m_nn_graph).first;
      	  this->m_nn_graph[e] = base[*it];
      	}
    }
            
    BOOST_SERIALIZATION_SPLIT_MEMBER();
};


// Desctructor returns the memory dynamically allocated
template <class ELSample ,class NNGTraits>
T_Energy_landscape_graph_data_structure<ELSample, NNGTraits>::~T_Energy_landscape_graph_data_structure()
{
  // deletion of all EL samples
  typename EL_samples_ptr_vector::iterator itb = m_el_samples.begin(), ite = m_el_samples.end();
  for(; itb != ite; itb++) delete *itb;
}

#endif
