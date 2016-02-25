#ifndef _MORSE_COMPLEX_DATA_STRUCTURE_HPP_
#define _MORSE_COMPLEX_DATA_STRUCTURE_HPP_



/////////////////////////////////
//! \file Morse_complex_data_structure.hpp
//!
//!/////////////////////////////////

#include "ABS-core/CADS/Directed_acyclic_graph_with_layers.hpp"
#include <boost/graph/connected_components.hpp>
#include "ABS-core/CADS/Persistence_toolbox.hpp"
#include "ABS-core/CADS/Persistence_diagram_builder.hpp"

//list of classes
template <class MorseVectorField> class T_Morse_Smale_DS;

/////////////////////////////////////////////////////////////////////////
//! \class T_Morse_complex_data_structure
//!
//! \brief Data structure that stores the Hasse diagrams critical points
//!
/////////////////////////////////////////////////////////////////////////
template <class MorseVectorField> 
class T_Morse_complex_data_structure{

  /////////////////////
  //Template parameters
  /////////////////////

public:

  //! \typedef Morse_vector_field
  //!
  //! \brief  Model for a data structure for the MorseVectorField 
  typedef MorseVectorField                                                Morse_vector_field;

  //! \typedef Self
  //!
  //! \brief The class itself

  typedef T_Morse_complex_data_structure<Morse_vector_field>              Self;
  
  typedef typename Morse_vector_field::Morse_sample_ptr                   Morse_sample_ptr;

  struct Property_cp{
    Morse_sample_ptr cp;
    inline friend std::ostream& operator<<(std::ostream& out, const Property_cp& P)
    {
      out << *P.cp;
      return out;
    }
  };

  
  //! \struct Is_equal_HD_cp_vertex
  //!
  //! \brief Predicate checking that two properties of HD_cp are equal, i e the instance index of the sample is identical
  struct Is_equal_HD_cp_sample{

  public:
    bool operator()(const Property_cp& p1, const Property_cp& p2)const{
      return (p1.cp)->get_ii() == (p2.cp)->get_ii();
    }
    bool operator()(const Property_cp& p, const Morse_sample_ptr s)const{
      return (p.cp)->get_ii() == s->get_ii();
    }
    bool operator()(const Morse_sample_ptr s, const Property_cp& p)const{
      return (p.cp)->get_ii() == s->get_ii();
    }

  };

  //! \typedef Hasse_diagram_cp
  //!
  //! \brief the Hasse diagram of critical points
  typedef CADS::T_Directed_acyclic_graph_with_layers<Property_cp>           Hasse_diagram_cp; 


  //! \typedef Vertex_of_h_cp
  //!
  //! \brief A vertex in hasse diagram of critical points
  typedef typename Hasse_diagram_cp::Vertex                                HD_cp_vertex;
  typedef std::vector<HD_cp_vertex>                                        HD_cp_vertex_vector;

  //! \typedef Edge_of_hd_of_cp
  //!
  //! \brief An edge in hasse the diagram of critical points
  typedef typename Hasse_diagram_cp::Edge                                  HD_cp_edge;
  //! \typedef Ha_Child_iterator
  //!
  //! \brief Iterator over the children nodes in the Hasse diagram of critical points
  typedef typename Hasse_diagram_cp::Children_iterator                     HD_cp_child_iterator;
  typedef typename Hasse_diagram_cp::Parents_iterator                      HD_cp_ancestor_iterator;

  //! \typedef Ha_Layer_iterator
  //!
  //! \brief Iterator over a layer in the Hasse diagram of critical points
  typedef typename  Hasse_diagram_cp::Layer_iterator                       HD_cp_layer_iterator;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::bidirectionalS,
				boost::no_property, boost::no_property>            
                                                                           Hasse_diagram_subgraph;
  //!Persistence related types
  struct Double_functor {double operator()(Morse_sample_ptr sample)const {return sample->get_energy();}};
  typedef T_Persistance_diagram_builder<Morse_sample_ptr>                  Persistence_diagram_builder; 

protected:



  /////////////////////
  //Attributes
  /////////////////////

protected : 

  //!Hasse diagram of critical points
  Hasse_diagram_cp m_hd_cp;


  //!\todo need the morse vector field in the future?
  //The Morse vector field
  // Morse_vector_field m_morse_vector_field;

  /////////////////////
  //! \name Constructors
  //! @{
  /////////////////////

public:

  //! \fn T_Morse_complex_data_structure(Morse_vector_field& morse_vector_field)
  //!
  //!
  //! \param morse_vector_field a reference to the Morse_vector_field
  //  T_Morse_complex_data_structure(Morse_vector_field& morse_vector_field): m_morse_vector_field(morse_vector_field) {}
  T_Morse_complex_data_structure() {}

  /////////////////////
  //! }@
  /////////////////////

  /////////////////////
  //! \name Accessors
  //! @{
  /////////////////////

public:

  const Hasse_diagram_cp& get_hd_cp()const{
    return m_hd_cp;
  }

  Hasse_diagram_cp& get_hd_cp(){
    return m_hd_cp;
  }


  // const Morse_vector_field& get_morse_vector_field()const{
  //   return m_morse_vector_field;
  // }

  // Morse_vector_field& get_morse_vector_field(){
  //   return m_morse_vector_field;
  // }


  //! \fn HD_cp_vertex get_vertex_of_data_in_HD_cp(Morse_sample_ptr s)const
  //! 
  //! \brief Access to the vertex containing the Morse sample s
  //!
  //! \param s A Morse sample
  //! \pre There exists a such vertex
  HD_cp_vertex get_vertex_of_data_in_HD_cp(Morse_sample_ptr s)const{
    
    std::list <HD_cp_vertex> vertices;
    m_hd_cp.template find_vertices_compared_to_data<Is_equal_HD_cp_sample>
      (s, std::back_inserter(vertices));
    
    assert(vertices.size() == 1 );

    return vertices.front();
  }
  //! \fn const Morse_sample_ptr& get_data_of_HD_cp_node(HD_cp_vertex v)const
  //! 
  //! \brief Access to the property of vertex v in HD_cp (a Morse_sample_ptr)
  //!
  Morse_sample_ptr get_data_of_HD_cp_node(HD_cp_vertex v)const{
    return m_hd_cp[v].cp;
  }
  //! \fn  HD_cp_layer_iterator HD_cp_layer_iterator_begin(unsigned k)
  //! 
  //! \brief Return the begin iterator over the k-st layer in th HD_cp
  //!
  //! \param k index of layer 

  HD_cp_layer_iterator HD_cp_layer_iterator_begin(unsigned k){
    return m_hd_cp.layer_begin(k);
  }
  HD_cp_layer_iterator HD_cp_layer_iterator_begin(unsigned k)const{
    return m_hd_cp.layer_begin(k);
  }
  //! \fn  HD_cp_layer_iterator HD_cp_layer_iterator_end(unsigned k)
  //! 
  //! \brief Return the end iterator over the k-st layer in th HD_cp
  //!
  //! \param k index of layer 
  HD_cp_layer_iterator HD_cp_layer_iterator_end(unsigned k){
    return m_hd_cp.layer_end(k);
  }
  HD_cp_layer_iterator HD_cp_layer_iterator_end(unsigned k)const{
    return m_hd_cp.layer_end(k);
  }
  //! \fn HD_cp_child_iterator HD_cp_child_iterator_begin(HD_cp_vertex u)
  //! 
  //! \brief Return the begin iterator over the children of node u  in th HD_cp
  //!
  //! \param u A node in HD_cp
  HD_cp_child_iterator HD_cp_child_iterator_begin(HD_cp_vertex u){
    return m_hd_cp.children_begin(u);
  }
  //! \fn HD_cp_child_iterator HD_cp_child_iterator_end(HD_cp_vertex u)
  //! 
  //! \brief Return the end iterator over over the children of node u in th HD_cp
  //!
  //! \param k index of layer
  HD_cp_child_iterator HD_cp_child_iterator_end(HD_cp_vertex u){
    return m_hd_cp.children_end(u);
  }
   HD_cp_ancestor_iterator HD_cp_ancestor_iterator_begin(HD_cp_vertex u){
    return m_hd_cp.parents_begin(u);
  }
  //! \fn HD_cp_child_iterator HD_cp_child_iterator_end(HD_cp_vertex u)
  //! 
  //! \brief Return the end iterator over over the children of node u in th HD_cp
  //!
  //! \param k index of layer
  HD_cp_ancestor_iterator HD_cp_ancestor_iterator_end(HD_cp_vertex u){
    return m_hd_cp.parents_end(u);
  }
  //! \fn HD_cp_get_number_of_vertices()
  //! 
  //! \brief Return the number of vertices in HD_cp
 
  unsigned HD_cp_get_number_of_vertices()const{
    return m_hd_cp.get_number_of_vertices();
  }
  unsigned HD_cp_get_number_of_vertices(unsigned i)const{
    unsigned nb = distance(HD_cp_layer_iterator_begin(i),HD_cp_layer_iterator_end(i) );
    return nb;
  }
 
  //! \fn HD_cp_get_number_of_edges()
  //! 
  //! \brief Return the number of edges in HD_cp
  unsigned HD_cp_get_number_of_edges()const{
    return m_hd_cp.get_number_of_edges();
  }  

  //! \fn unsigned HD_cp_get_number_of_layers()const
  //! 
  //! \brief Return the number of layers in HD_cp
  unsigned HD_cp_get_number_of_layers()const{
    return m_hd_cp.get_number_of_layers();
  }
  
  //! \fn build_cp_container()
  //! 
  //! \brief fill in a container of Morse_sample_ptr corresp. to critical points
  //! \todo maybe move this in MorseVectorField
  template<class OutputIterator>
  OutputIterator build_critical_points_container(OutputIterator out)const{
        
    for (unsigned i =0; i < HD_cp_get_number_of_layers(); i++){
    
      HD_cp_layer_iterator it = HD_cp_layer_iterator_begin(i);
    
      for(; it != HD_cp_layer_iterator_end(i) ;it++){

	Morse_sample_ptr s = get_data_of_HD_cp_node(*it);
	
	*out = s;

	out++;
      }
    }
    return out;
  }
  
  //! \fn build_persistence_intervals()
  //! 
  //! \brief fill in a container tuples for the persistence analysis: min-saddle-min energies only for the 01 slice
  //! \todo maybe move this in MorseVectorField
  template<class OutputIterator>

  OutputIterator build_persistence_intervals(OutputIterator out){
    
    HD_cp_layer_iterator it = HD_cp_layer_iterator_begin(1);

      for(; it != HD_cp_layer_iterator_end(1); it++){

	Morse_sample_ptr saddle = get_data_of_HD_cp_node(*it);
	
	// persistence intervals only retrieved for slice 01
	boost::tuple<double, double, double> triple;

	HD_cp_child_iterator cit = HD_cp_child_iterator_begin(*it);
	
	Morse_sample_ptr min1 = get_data_of_HD_cp_node(*cit);cit++;
	Morse_sample_ptr min2 = get_data_of_HD_cp_node(*cit);

	
	get<0>(triple) = min1->get_energy();    

	get<1>(triple) = saddle->get_energy();
  
	get<2>(triple) = min2->get_energy();

	out = triple;
	out++;

      }
  return out;
  }


  /////////////////////
  //! }@
  /////////////////////

  /////////////////////
  //! \name Modifiers
  //! @{
  /////////////////////

public:

  //! \fn HD_cp_vertex add_vertex_in_HD_cp(Morse_sample_ptr s)
  //! 
  //! \brief add a vertex in the Hasse diagram of critical points
  //!
  //! \param s A Morse_sample_ptr
  HD_cp_vertex add_vertex_in_HD_cp(Morse_sample_ptr s){

    HD_cp_vertex u = m_hd_cp.add_vertex(m_hd_cp.get_number_of_layers() - 1); 
    m_hd_cp[u].cp = s;
    return u;
  }
  //! \fn HD_cp_vertex add_vertex_in_HD_cp(Morse_sample_ptr s,unsigned layer_nb)
  //! 
  //! \brief add a vertex in the Hasse diagram of critical points in a given layer
  //!
  //! \param s A Morse_sample_ptr
  //! \param layer_nb, the layer of insertion

  void remove_vertex_in_HD_cp(HD_cp_vertex u){
    
    m_hd_cp.remove_vertex(u); 

  }
  
  void remove_vertex_in_HD_cp_from_data(Morse_sample_ptr s){
    
    if (!is_vertex_of_data_in_HD_cp(s)) return;

    HD_cp_vertex v = get_vertex_of_data_in_HD_cp(s);
    m_hd_cp.remove_vertex(v); 

  }
  
  HD_cp_vertex add_vertex_in_HD_cp(Morse_sample_ptr s, unsigned layer_nb){
    assert(m_hd_cp.get_number_of_layers() > layer_nb);

    HD_cp_vertex u = m_hd_cp.add_vertex(layer_nb); 
    m_hd_cp[u].cp = s;

    return u;
  }
  //! \fn template<class InputIterator> HD_cp_vertex add_vertices_in_HD_cp(Morse_sample_ptr s, unsigned layer_nb)
  //! 
  //! \brief add a collection of vertices in the Hasse diagram of critical points in a given layer
  //!
  //! \param begin an iterator over a container of Morse samples
  //!
  //! \param layer_nb, the layer of insertion
  template<class InputIterator>
  void add_vertices_in_HD_cp(InputIterator begin, InputIterator end, unsigned layer){
    InputIterator it =  begin;
    for (; it != end; it++){
      HD_cp_vertex u = m_hd_cp.add_vertex(layer); 
      m_hd_cp[u].cp = *it;
    }
  }

  //! \fn unsigned add_layer_in_HD_cp()
  //! 
  //! \brief add a new layer to the Hasse diagram of critical points
  unsigned add_layer_in_HD_cp(){
    return m_hd_cp.increment_maximal_height(1);
  }
  //! \fn unsigned add_layers_in_HD_cp()
  //! 
  //! \brief add a new layer to the Hasse diagram 
  void add_layers_in_HD_cp(unsigned k){
    m_hd_cp.increment_maximal_height(k);
  }
  //! \fn HD_cp_edge add_edge_in_HD_cp(HD_cp_vertex u, HD_cp_vertex v)
  //! 
  //! \brief add an edge between u and v in the Hasse diagram of cp
  //!
  //! \param u A vertex in HD_cp
  //!
  //! \param v A vertex in HD_cp
  HD_cp_edge add_edge_in_HD_cp(HD_cp_vertex u, HD_cp_vertex v){
    // std::cout<<"!!!Adding edge"<<std::endl;

    return m_hd_cp.add_edge(u ,v);
  }
  //! \fn HD_cp_edge add_edge_in_HD_cp_from_data(Morse_sample_ptr s, Morse_sample_ptr t)
  //! 
  //! \brief add an edge between nodes in HD_cp with properties s and t 
  //!
  //! \param s a Morse_sample_ptr
  //!
  //! \param t a Morse_sample_ptr
  HD_cp_edge add_edge_in_HD_cp_from_data(Morse_sample_ptr s, Morse_sample_ptr t){

    return add_edge_in_HD_cp(get_vertex_of_data_in_HD_cp(s),
			     get_vertex_of_data_in_HD_cp(t));
  }

  template<class InputIterator>
  void add_edges_in_HD_cp_from_data(Morse_sample_ptr s, 
				    InputIterator begin, InputIterator end){
    HD_cp_vertex u = get_vertex_of_data_in_HD_cp(s);
    
    for (InputIterator it = begin; it != end; it++){
      if (! is_vertex_of_data_in_HD_cp(*it)) continue;
      
      HD_cp_vertex v = get_vertex_of_data_in_HD_cp(*it);
      
      if (m_hd_cp.is_parent(u, v)) continue;
  
      add_edge_in_HD_cp(u, v);
    }
  }

  /////////////////////
  //! }@
  /////////////////////

  /////////////////////
  //! \name Queries
  //! @{
  /////////////////////

public:

  //! \fn bool is_vertex_of_data_in_HD_cp(Morse_sample_ptr v)const
  //! 
  //! \brief Checks if there exists a node in HD_cp having as property a Morse_sample_ptr s
  //!
  //! \param s A Morse_sample_ptr
  bool is_vertex_of_data_in_HD_cp(Morse_sample_ptr s)const{
    std::vector <HD_cp_vertex> vertices;
    m_hd_cp.template find_vertices_compared_to_data<Is_equal_HD_cp_sample>
      (s, std::back_inserter(vertices));

    return !vertices.empty();

  }
  bool is_vertex_of_data_in_HD_cp(Morse_sample_ptr s, unsigned layer)const{
    std::vector <HD_cp_vertex> vertices;
    m_hd_cp.template find_vertices_compared_to_data<Is_equal_HD_cp_sample>
      (s, std::back_inserter(vertices));
    if (!vertices.empty() && m_hd_cp.get_height(*vertices.begin()) == layer); return true;
    return false;

  }

  //! \fn bool is_edge_in_HD_cp(HD_cp_vertex u, HD_cp_vertex v)const
  //! 
  //! \brief check that there is an edge from u to v in HD_cp
  //!
  //! \param u A node in HD_cp 
  //!
  //! \param v A node in HD_cp 
  //!
  //! \pre layer of u is just the one after layer of v 
  bool is_edge_in_HD_cp(HD_cp_vertex u, HD_cp_vertex v)const{
    assert(m_hd_cp.get_layer_index(u) == m_hd_cp.get_layer_index(v) + 1);

    return m_hd_cp.is_parent(u, v);
  } 
  //! \fn void enumerate_paths()
  //! 
  //! \brief calls the yen algo for finding paths given different criteria
  //! \todo to be moved in Path_enum package

  //void enumerate_paths(){
    //Hasse_diagram_subgraph slice01;
    //HD_cp_diagram slice01
    // std::vector<HD_cp_edge> edges;
    // std::vector<HD_cp_vertex> vertices;
    
    // //vertices insert
    // vertices.insert(vertices.end(), HD_cp_layer_iterator_begin(0), HD_cp_layer_iterator_end(0));
    // vertices.insert(vertices.end(), HD_cp_layer_iterator_begin(1), HD_cp_layer_iterator_end(1));

    // //first, some statistics on the 01 slice
    // m_hd_cp.get_induced_subgraph(vertices.begin(),vertices.end(), std::back_inserter(edges));
    
    // Hasse_diagram_subgraph slice01;
    // std::map<HD_cp_vertex, typename boost::graph_traits<Hasse_diagram_subgraph>::vertex_descriptor>
    //   hd_to_slice_map;
    // for(int i =  0; i < vertices.size(); i++)
    //   hd_to_slice_map.insert(std::make_pair(vertices[i], boost::add_vertex(slice01)));
    // for(int i =  0; i < edges.size(); i++)
    //   boost::add_edge(hd_to_slice_map[boost::source(edges[i], m_hd_cp.get_graph())], 
    // 		      hd_to_slice_map[boost::target(edges[i], m_hd_cp.get_graph())], 
    // 		      slice01);

    // std::vector<int> component(boost::num_vertices(slice01));
    // int num = boost::connected_components(slice01, &component[0]);

    // std::cout<<num<<" connected componenets in the 01 slice!"<<std::endl;

    // //paths generation
    // Paths_enum_algo pea(*this);
    
    // HD_cp_layer_iterator itb = HD_cp_layer_iterator_begin(0), ite = HD_cp_layer_iterator_end(0);
    // HD_cp_layer_iterator sitb = HD_cp_layer_iterator_begin(1), site = HD_cp_layer_iterator_end(1);

    // std::cout<<"Number of saddles in the 01 slice :"<<distance(sitb,site);

    // for (; itb != ite; itb++){
    //   HD_cp_layer_iterator itb2 = itb;
    //   itb2++;
    //   for (; itb2 != ite; itb2++){
	
    // 	std::cout<<"Computing shortest paths btw"<<*itb<<" "<<*itb2<<std::endl;
    // 	pea.yen_k_shortest_paths(*itb,*itb2, Connexion_graph::LENGTH_WEIGHT);

    //   }
    // }

    void get_slice01(Hasse_diagram_cp& slice)const
  {

     std::vector<HD_cp_edge> edges;
     std::vector<HD_cp_vertex> vertices;
     vertices.insert(vertices.end(), HD_cp_layer_iterator_begin(0), HD_cp_layer_iterator_end(0));
     vertices.insert(vertices.end(), HD_cp_layer_iterator_begin(1), HD_cp_layer_iterator_end(1));
     m_hd_cp.get_induced_subgraph(vertices.begin(),vertices.end(), std::back_inserter(edges));
     m_hd_cp.get_subgraph(vertices.begin(),vertices.end(), edges.begin(), edges.end(), slice);
    }

    void print_slice01_in_dot_format(std::ostream& out){

     std::vector<HD_cp_edge> edges;
     std::vector<HD_cp_vertex> vertices;
     //Hasse_diagram_subgraph slice01;
     Hasse_diagram_cp slice01;
     //vertices insert
     vertices.insert(vertices.end(), HD_cp_layer_iterator_begin(0), HD_cp_layer_iterator_end(0));
     vertices.insert(vertices.end(), HD_cp_layer_iterator_begin(1), HD_cp_layer_iterator_end(1));
     m_hd_cp.get_induced_subgraph(vertices.begin(),vertices.end(), std::back_inserter(edges));
     m_hd_cp.get_subgraph(vertices.begin(),vertices.end(), edges.begin(), edges.end(), slice01);

     // std::map<HD_cp_vertex, typename boost::graph_traits<Hasse_diagram_subgraph>::vertex_descriptor>
     //   hd_to_slice_map;
     // for(int i =  0; i < vertices.size(); i++)
     //   hd_to_slice_map.insert(std::make_pair(vertices[i], boost::add_vertex(slice01)));
     // for(int i =  0; i < edges.size(); i++)
     //   boost::add_edge(hd_to_slice_map[boost::source(edges[i], m_hd_cp.get_graph())], 
     // 		      hd_to_slice_map[boost::target(edges[i], m_hd_cp.get_graph())], 
     // 		       slice01);

     slice01.print_in_dot_format(out);
    }

  void dump_cpts(std::ostream& out){
    std::vector<HD_cp_vertex> vertices;

    for (unsigned i =0; i< m_hd_cp.get_number_of_layers(); i++)
      vertices.insert(vertices.end(), HD_cp_layer_iterator_begin(i), HD_cp_layer_iterator_end(i));
    
    for (unsigned i =0; i< vertices.size(); i++) out<< *m_hd_cp[ vertices[i] ].cp<<std::endl;
        
  }

  void dump_persistence_diagram(std::string& prefix){

    typename Persistence_diagram_DS::Intervals intervals;

    Persistence_diagram_builder  builder;
    boost::tuple<Morse_sample_ptr, Morse_sample_ptr, Morse_sample_ptr> triple;

    for(typename Hasse_diagram_cp::Layer_iterator 
	  it = m_hd_cp.layer_begin(1); it != m_hd_cp.layer_end(1); it++){
    boost::tuple<Morse_sample_ptr, Morse_sample_ptr, Morse_sample_ptr> triple;


      std::vector<HD_cp_vertex> mins ;
      get_descendants_in_layer(*it, 0, back_inserter(mins));
      Morse_sample_ptr min1 = m_hd_cp[mins[0]].cp;
      Morse_sample_ptr min2 = m_hd_cp[mins[1]].cp;

      boost::get<0>(triple) = min1;
      boost::get<1>(triple) = m_hd_cp[*it].cp;
      boost::get<2>(triple) = min2;
  
      builder(triple,std::back_inserter(intervals), Double_functor());
    }
    Persistence_diagram_DS pers_diagram(intervals);
    
    pers_diagram.compute_persistence_diagram(prefix);


  }
  
  /////////////////////
  //! }@
  /////////////////////

  //NEW FUNCTIONALITY TO BE NAMED

  unsigned get_size_of_cell_boundary_between(HD_cp_vertex u, HD_cp_vertex v)const
  {
    assert(m_hd_cp.is_ancestor(v ,u));
    Hasse_diagram_cp subgraph;
    std::vector<HD_cp_edge> edges;
    m_hd_cp.get_descendant_ancestor_subgraph(u, v, std::back_inserter(edges));
    m_hd_cp.get_edge_subgraph(edges.begin(), edges.end(), subgraph);
    assert(subgraph.get_number_of_vertices() > 1);
    return subgraph.get_number_of_vertices() - 2;
  }

  

  template <class OutputIterator>
  OutputIterator get_descendants_in_layer(HD_cp_vertex u, unsigned height, OutputIterator out)const
  {
    assert(m_hd_cp.get_height(u) > height);
    for(typename Hasse_diagram_cp::Layer_iterator 
	  it = m_hd_cp.layer_begin(height); it != m_hd_cp.layer_end(height); it++)
      if(m_hd_cp.is_ancestor(u, *it))
	{
	  *out = *it;
	  out++;
	}

    return out;
  }

  bool check_descendants_in_HD_cp_of(HD_cp_vertex u){

    std::vector<HD_cp_vertex> descendants;
    
    get_descendants_in_layer(u, m_hd_cp.get_height(u)-2, std::back_inserter(descendants));

    // std::cout << "vertex " << m_hd_cp[u].cp->get_ii() << std::endl;
    assert(descendants.size() != 0);
    // std::cout << "number of descendants: " << descendants.size() << std::endl;
    bool check = true;
    for (unsigned i = 0; i < descendants.size(); i++)
      {
	unsigned nb_saddles_k_1 = 
	  get_size_of_cell_boundary_between(descendants[i], u);
	// std::cout << "check_descendants_in_HD_cp_of, nb saddles " 
	// 	  << nb_saddles_k_1 <<std::endl;

      if(nb_saddles_k_1 != 2) check = false;
    }
    return check;
  }


  //  void print_in_dot_format_01_slice(std::ofstream )
};
#endif
