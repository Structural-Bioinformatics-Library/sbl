#ifndef _SBL_GT_MORSE_THEORY_BASED_WATERSHED_TRANSFORM_HPP_
#define _SBL_GT_MORSE_THEORY_BASED_WATERSHED_TRANSFORM_HPP_

/**
   \file Morse_theory_based_watershed_transform.hpp
   \brief Persistence Algorithm for Morse Function Graphs.
   \author F. Cazals and C. Roth
   \details
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#include<set>

#include <limits>

#include <algorithm>

#include <SBL/CADS/Directed_acyclic_graph.hpp>

#include <SBL/CADS/Union_find.hpp>

#include <boost/graph/adjacency_list.hpp>

namespace SBL
{ 

  namespace GT
  { 

    //List of classes
    template <class ElevatedGraphTraits> class T_Morse_theory_based_watershed_transform_for_minima;
    template <class ElevatedGraphTraitsBase> class T_Morse_theory_based_watershed_transform_for_maxima;
  

    /**
       \addPackageComponent{Morse_theory_based_watershed_transform,

       \class T_Morse_theory_based_watershed_transform_for_minima
     
       \brief Takes as input a Morse Function Graph\, and produces the
       union-find data structure\, where one vertex of UF
       represents a vertex of the input graph.

       \details Graph is a boost graph where vertices are stored in vecS
       (the order has to be preserved). MorseFunction is a functor
       returning the Morse value of a vertex of a graph G\, and the
       gradient of the function of a pair of vertices. It has to define
       also the number type (independency with the combinatorial graph)

       \tparam Graph encodes the nearest neighbor relationship between a
       set of samples. It has to be a model of a boost::adjacency_list
       where vertices are stored in a vector

       \tparam MorseFunction is a functor that return the height of a
       sample and the gradient of two samples. Note that it has to
       define the number type FT it uses for returning a value.


       A minimum or a saddle are critical points on the tree. Moving the
       threshold change the number of minima and saddles.  Note that we
       do not edit the vertices and edges of the tree\, but we filter
       them so as to access to the correct information. A basin is
       always a connected component having one minimum.

       }
    */
    template <class ElevatedGraphTraits>
    class T_Morse_theory_based_watershed_transform_for_minima
    {

      //Types

    public:

      typedef T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>            Self;

      typedef typename ElevatedGraphTraits::Graph                                                 Graph;

      typedef typename ElevatedGraphTraits::Elevated_graph_function                               Morse_function;

      typedef typename Morse_function::FT                                                         FT;

      typedef typename boost::graph_traits<Graph>::vertex_descriptor                             Vertex;

    private: 

      typedef boost::graph_traits<Graph>                                                         Graph_traits;

      typedef typename Graph_traits::edge_descriptor                                             Edge;

      typedef typename Graph_traits::vertex_iterator                                             Vertices_iterator;

      typedef typename Graph_traits::out_edge_iterator                                           Out_edges_iterator;

      typedef typename Graph_traits::adjacency_iterator                                          Adjacent_vertices_iterator;

    private:

      typedef SBL::CADS::Union_find_default                                                                 Union_find; 

      typedef typename Union_find::Vertex                                                        Union_find_vertex;

      typedef typename Union_find::Leaders_iterator                                              Leaders_iterator;
 
      typedef typename Union_find::Independent_set_iterator                                      Independent_set_iterator;

      struct Is_lower_vertex
      { 

      private:

	const Morse_function* m_function;

	const  Graph*        m_G;

      public:

	inline Is_lower_vertex(const Graph* G = NULL, const Morse_function* function = NULL)
	  : m_function(function),
	    m_G(G)
	{ 
	}
	inline bool operator()(Vertex u, Vertex v)const
	{ 
	  assert(this->m_G != NULL);
	  return (*this->m_function)(u, *this->m_G) < (*this->m_function)(v, *this->m_G);
	}
      };

      typedef std::multiset<Vertex, Is_lower_vertex>                                             Vertices_set;

      //the tree representation
      struct Morse_coalescence_tree_vertex_property : public SBL::CADS::Directed_acyclic_graph_default_property
      {
	Vertex vertex;   
	bool   is_minimum;
	bool   is_saddle;
	Vertices_set merged_minima;
	Morse_coalescence_tree_vertex_property(void)
	  : merged_minima()
	{
	}
	Morse_coalescence_tree_vertex_property(const Is_lower_vertex& is_lower_vertex)
	  : merged_minima(is_lower_vertex)
	{
	}
      };

      typedef SBL::CADS::T_Directed_acyclic_graph<Morse_coalescence_tree_vertex_property>                   Morse_coalescence_tree; 
  
      typedef typename Morse_coalescence_tree::Vertex                                            Morse_coalescence_tree_vertex;

      typedef typename Morse_coalescence_tree::Edge                                              Morse_coalescence_tree_edge;

      typedef typename Morse_coalescence_tree::Vertices_iterator                                 Morse_coalescence_tree_vertices_iterator;

      typedef typename Morse_coalescence_tree::Children_iterator                                 Morse_coalescence_tree_children_iterator;
    
      typedef std::multimap<FT, Vertex>                                                          Persistence_to_saddles_map;
    
      typedef typename Persistence_to_saddles_map::const_iterator                                Persistence_to_saddles_iterator;
  
    
      //! \name Attributes
      //! @{  

    private:  

      //Input graph
      const Graph*                   m_graph;

      const Morse_function*          m_function;

      bool                           m_is_internal_function;
    
      // persistence threshold to merge basins
      FT                             m_persistence_threshold;

      Union_find                     m_union_find;

      Is_lower_vertex*               m_is_lower_vertex;

      Vertices_set*                  m_sorted_vertices;

      //Output Tree
      Morse_coalescence_tree         m_Morse_coalescence_tree;

      //Map from Morse Function Graph vertices to Morse Tree vertices: the tag indicates ifthe vertex is initialized
      std::vector<std::pair<bool, Morse_coalescence_tree_vertex> > m_Morse_coalescence_tree_vertices;

      Persistence_to_saddles_map     m_sorted_saddles;
    
      //! @}
      //! \name Constructors
      //! @{  

    public:  
  
      inline T_Morse_theory_based_watershed_transform_for_minima(void);
  
      inline T_Morse_theory_based_watershed_transform_for_minima(const Morse_function& function);
  
      inline T_Morse_theory_based_watershed_transform_for_minima(const Graph& graph);
  
      inline T_Morse_theory_based_watershed_transform_for_minima(const Graph& graph, const Morse_function& function);
  
      inline ~T_Morse_theory_based_watershed_transform_for_minima(void);
    
      //! @}
      //! \name Build the tree
      //! @{  

    private:  

      inline void add_vertex_to_tree(Vertex u, bool is_minimum);

      inline void add_minimum_to_tree(Vertex u);

      inline void add_saddle_to_tree(Vertex u);

      inline void add_edge_to_tree(Vertex u, Vertex v);

    private:  

      //simple check of the tag of u in the Morse_coalescence_tree
      inline bool is_minimum_at_persistence_threshold_0(Vertex u)const;

      //check that u is a saddle by checking if there is a neighbor in another basin than the lowest neighbor
      template <class InputIterator, class OutputIterator>
      inline OutputIterator get_other_minima_merging_at(Vertex u, Vertex lowest_neighbor, 
							InputIterator begin, InputIterator end, OutputIterator out);
    
      template <class OutputIterator>
      inline OutputIterator get_other_minima_merging_at(Vertex u, Vertex lowest_neighbor, OutputIterator out);
    
      //access from the Morse Function Graph to the gradient of u
      inline Vertex get_lowest_neighbor(Vertex u);

      //access to the vertex in the basin of u having the lowest Morse value.
      inline Vertex get_minimum_of_connected_component(Vertex u);

      //access to the vertex of acritical point in the basin of u having the highest Morse value, that is not v.
      inline Vertex get_highest_critical_point_in_basin_of_but_not(Vertex u, Vertex v);

      //merge the c.cs of u and v in the Union-Find structure.
      inline void merge_connected_components(Vertex u, Vertex v);

      //merge the basins of the input minima linked by the input
      //saddle. This method updates the Union-Find structure and the
      //Morse tree
      inline void merge_basins_linked_by(Vertex saddle, Vertex minimum_1, Vertex minimum_2);

      template <class InputIterator>
      inline void merge_basins_linked_by(Vertex saddle, InputIterator begin, InputIterator end);

      //check if u is a minimum or a saddle. If it is, add u to the
      //Morse tree and update the Union-Find structure
      inline void build_basin(Vertex u);

      //build the union-find structure and the Morse tree by parsing all
      //vertices in the input graph in increasing order of Morse value
      template <class InputIterator>
      inline void build_basins(InputIterator begin, InputIterator end);

      //return the persistence of the highest minimum linked by the saddle
      inline std::pair<FT, FT> get_persistence_interval_of_highest_incident_minimum_of(Vertex saddle);

      //Initialize the current structure by clearing it and setting up the input values.
      inline void initialize(const Graph& graph);

      //Build the Union-Find structure by making one c.c per vertex in the Morse Function Graph
      template <class InputIterator>
      inline void initialize_union_find(InputIterator begin, InputIterator end);

      //Reset the Union-Find structure and make one c.c per local minimum
      template <class InputIterator>
      inline void initialize_with_persistence_threshold_0(InputIterator begin, InputIterator end);

      //! @}
      //! \name Modifiers
      //! @{  

    private:

      //increase the current persistence until reached the input persistence
      inline void increase_persistence_threshold(const FT& threshold);

      //decrease the current persistence until reached the input persistence
      inline void decrease_persistence_threshold(const FT& threshold);
    
      //! @}
      //! \name Operations on the Tree structure
      //! @{  

    public: 

      //update the threshold and merge / unmerge basins.
      inline void update_persistence_threshold(const FT& threshold);

      //clear the structure and build the Morse coalescence tree.
      inline void build(const Graph& graph);

      inline void build(const Graph& graph, const Morse_function& function);

      inline void clear(void);
    
      //! @}
      //! \name Queries on the Tree structure
      //! @{  

    public: 
    
      //Do the same job, but for the current threshold
      inline bool is_minimum(Vertex u);
    
      //True iff u is a minimum for the given threshold
      inline bool is_minimum(Vertex u, const FT& threshold);
    
      //Do the same job, but for the current threshold
      inline bool is_saddle(Vertex u)const;
    
      //True iff u is a saddle for the given threshold
      inline bool is_saddle(Vertex u, const FT& threshold);

      //Return the number of minima for the current threshold
      inline unsigned get_number_of_minima(void)const;

      //Return the number of minima for the given threshold
      inline unsigned get_number_of_minima(const FT& threshold);

      //Return the number of saddles for the current threshold
      inline unsigned get_number_of_saddles(void)const;

      //Return the number of saddles for the given threshold
      inline unsigned get_number_of_saddles(const FT& threshold);
    
      //Return the minimum of the basin containing u for the current
      //threshold.
      inline Vertex get_minimum_of_basin_of(Vertex u);
    
      //Return the minimum of the basin containing u for the current
      //threshold.
      inline Vertex get_minimum_of_basin_of(Vertex u, const FT& threshold);
    
      //Do the same job, but for the current threshold
      inline bool are_in_same_basin(Vertex u, Vertex v);

      //True iff the vertices are not saddles and in the same basin for the given threshold
      inline bool are_in_same_basin(Vertex u, Vertex v, const FT& threshold);
    
      //Return the number of vertices in the basin containing u for the
      //current threshold.
      inline unsigned get_basin_size_of(Vertex u);

      //Return the number of vertices in the basin containing u for the
      //given threshold.
      inline unsigned get_basin_size_of(Vertex u, const FT& threshold);

      //return the persistence of the minimum where u flows
      inline std::pair<FT, FT> get_persistence_interval_of_minimum_of(Vertex u);

      inline std::pair<FT, FT> get_persistence_interval_of_minimum_of(Vertex u, const FT& threshold);

      inline FT get_persistence_of_minimum_of(Vertex u);

      inline FT get_persistence_of_minimum_of(Vertex u, const FT& threshold);
        
      //! @}
      //! \name Accessors on data of the tree
      //! @{  

    public: 

      inline const FT& get_persistence_threshold(void)const;

      template <class OutputIterator>
      inline OutputIterator get_critical_thresholds(OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_minima(OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator get_minima(OutputIterator out, const FT& threshold);

      template <class OutputIterator>
      inline OutputIterator get_saddles(OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator get_saddles(OutputIterator out, const FT& threshold);

      template <class OutputIterator>
      inline OutputIterator get_incident_minima_of(Vertex saddle, OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator get_incident_minima_of(Vertex saddle, OutputIterator out, const FT& threshold);  
    
      //u is not a saddle
      template <class OutputIterator>
      inline OutputIterator get_basin_of(Vertex u, OutputIterator out);
    
      //u is not a saddle
      template <class OutputIterator>
      inline OutputIterator get_basin_of(Vertex u, OutputIterator out, const FT& threshold);

      //better to return intervals of remaining minima
      template <class OutputIterator>
      inline OutputIterator get_finite_persistence_intervals(OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator get_finite_persistence_intervals(OutputIterator out, const FT& threshold);
    
      //! @}

    };//end class T_Morse_theory_based_watershed_transform_for_minima

    /**
       \addPackageComponent{Morse_theory_based_watershed_transform,

       \class T_Morse_theory_based_watershed_transform_for_maxima
     
       \brief Takes as input a Morse Function Graph\, and produces the
       union-find data structure\, where one vertex of UF
       represents a vertex of the input graph.

       \details Graph is a boost graph where vertices are stored in vecS
       (the order has to be preserved). Morse_function is a functor
       returning the Morse value of a vertex of a graph G\, and the
       gradient of the function of a pair of vertices. It has to define
       also the number type (independency with the combinatorial graph)

       }
    */
    template <class ElevatedGraphTraitsBase>
    class T_Morse_theory_based_watershed_transform_for_maxima
    {

      //Types

    public:

      typedef T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>                                       Self;

      typedef typename ElevatedGraphTraitsBase::Elevated_graph_function                          Function_base;

      struct Morse_function
      {

	typedef typename Function_base::FT                                 FT;

	const Function_base* m_function;
	bool                 m_is_internal;
	inline Morse_function(const Function_base* function = NULL)
	  : m_function(function == NULL ? new Function_base() : function),
	    m_is_internal(function == NULL)
	{
	}
	inline ~Morse_function(void)
	{
	  if(this->m_is_internal)
	    delete this->m_function;
	}

	template <class Graph>
	inline FT operator()(typename boost::graph_traits<Graph>::vertex_descriptor u, const Graph& G)const
	{
	  assert(this->m_function != NULL);
	  return -(*this->m_function)(u, G);
	}

	template <class Graph>
	inline FT operator()(typename boost::graph_traits<Graph>::edge_descriptor e, const Graph& G)const
	{
	  assert(this->m_function != NULL);
	  return -(*this->m_function)(e, G);
	}
      };

      typedef typename ElevatedGraphTraitsBase::Graph                                            Graph;

      typedef typename Morse_function::FT                                                        FT;
  
      typedef typename boost::graph_traits<Graph>::vertex_descriptor                             Vertex;
  
      typedef typename boost::graph_traits<Graph>::edge_descriptor                               Edge;

      struct Elevated_graph_traits
      {
	typedef Morse_function                          Elevated_graph_function;

	typedef typename ElevatedGraphTraitsBase::Graph Graph;
      };

    private:

      typedef T_Morse_theory_based_watershed_transform_for_minima<Elevated_graph_traits>           Morse_theory_based_watershed_transform_base;
    
      //! \name Attributes
      //! @{  

    private:  

      Morse_function m_function;

      Morse_theory_based_watershed_transform_base    m_transform_base;
    
      //! @}
      //! \name Constructors
      //! @{  

    public:  
  
      inline T_Morse_theory_based_watershed_transform_for_maxima(void);
  
      inline T_Morse_theory_based_watershed_transform_for_maxima(const Function_base& function);
  
      inline T_Morse_theory_based_watershed_transform_for_maxima(const Graph& graph);
  
      inline T_Morse_theory_based_watershed_transform_for_maxima(const Graph& graph, const Function_base& function);
    
      //! @}
      //! \name Operations on the Tree structure
      //! @{  

    public: 

      //update the threshold and merge / unmerge basins
      inline void update_persistence_threshold(const FT& threshold);

      //clear the structure and build the Morse coalescence tree.
      inline void build(const Graph& graph);
    
      inline void build(const Graph& graph, const Function_base& function);

      inline void clear(void);
    
      //! @}
      //! \name Queries on the Tree structure
      //! @{  

    public: 
    
      //Do the same job, but for the current threshold
      inline bool is_maximum(Vertex u);
    
      //True iff u is a maximum for the given threshold
      inline bool is_maximum(Vertex u, const FT& threshold);
    
      //Do the same job, but for the current threshold
      inline bool is_saddle(Vertex u)const;
    
      //True iff u is a saddle for the given threshold
      inline bool is_saddle(Vertex u, const FT& threshold);

      //Return the number of maxima for the current threshold
      inline unsigned get_number_of_maxima(void)const;

      //Return the number of maxima for the given threshold
      inline unsigned get_number_of_maxima(const FT& threshold);

      //Return the number of saddles for the current threshold
      inline unsigned get_number_of_saddles(void)const;

      //Return the number of saddles for the given threshold
      inline unsigned get_number_of_saddles(const FT& threshold);
    
      //Return the maximum of the basin containing u for the current
      //threshold.
      inline Vertex get_maximum_of_basin_of(Vertex u);
    
      //Return the maximum of the basin containing u for the current
      //threshold.
      inline Vertex get_maximum_of_basin_of(Vertex u, const FT& threshold);
    
      //Do the same job, but for the current threshold
      inline bool are_in_same_basin(Vertex u, Vertex v);

      //True iff the vertices are not saddles and in the same basin for the given threshold
      inline bool are_in_same_basin(Vertex u, Vertex v, const FT& threshold);
    
      //Return the number of vertices in the basin containing u for the
      //current threshold.
      inline unsigned get_basin_size_of(Vertex u);

      //Return the number of vertices in the basin containing u for the
      //given threshold.
      inline unsigned get_basin_size_of(Vertex u, const FT& threshold);

      //return the persistence of the maximum where u flows
      inline std::pair<FT, FT> get_persistence_interval_of_maximum_of(Vertex u);

      inline std::pair<FT, FT> get_persistence_interval_of_maximum_of(Vertex u, const FT& threshold);

      inline FT get_persistence_of_maximum_of(Vertex u);

      inline FT get_persistence_of_maximum_of(Vertex u, const FT& threshold);
        
      //! @}
      //! \name Accessors on data of the tree
      //! @{  

    public: 

      inline const FT& get_persistence_threshold(void)const;

      template <class OutputIterator>
      inline OutputIterator get_critical_thresholds(OutputIterator out)const;

      template <class OutputIterator>
      inline OutputIterator get_maxima(OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator get_maxima(OutputIterator out, const FT& threshold);

      template <class OutputIterator>
      inline OutputIterator get_saddles(OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator get_saddles(OutputIterator out, const FT& threshold);

      template <class OutputIterator>
      inline OutputIterator get_incident_maxima_of(Vertex saddle, OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator get_incident_maxima_of(Vertex saddle, OutputIterator out, const FT& threshold);  
    
      //u is not a saddle
      template <class OutputIterator>
      inline OutputIterator get_basin_of(Vertex u, OutputIterator out);
    
      //u is not a saddle
      template <class OutputIterator>
      inline OutputIterator get_basin_of(Vertex u, OutputIterator out, const FT& threshold);

      //better to return intervals of remaining maxima
      template <class OutputIterator>
      inline OutputIterator get_finite_persistence_intervals(OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator get_finite_persistence_intervals(OutputIterator out, const FT& threshold);
    
      //! @}

    };//end class T_Morse_theory_based_watershed_transform_for_maxima

    template <class ElevatedGraphTraits>
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    T_Morse_theory_based_watershed_transform_for_minima(void)
      : m_persistence_threshold(0),
	m_graph(NULL),
	m_function(new Morse_function()),
	m_is_internal_function(true),
	m_is_lower_vertex(NULL),
	m_sorted_vertices(NULL)
    {
    }

    template <class ElevatedGraphTraits>
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    T_Morse_theory_based_watershed_transform_for_minima(const Morse_function& function)
      : m_persistence_threshold(0),     
	m_graph(NULL),
	m_function(&function),
	m_is_internal_function(false),
	m_is_lower_vertex(NULL),
	m_sorted_vertices(NULL)
    {
    }

    template <class ElevatedGraphTraits>
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    T_Morse_theory_based_watershed_transform_for_minima(const Graph& graph)
      : m_persistence_threshold(0),
	m_graph(&graph),
	m_function(new Morse_function()),
	m_is_internal_function(true),
	m_is_lower_vertex(new Is_lower_vertex(&graph, this->m_function)),
	m_sorted_vertices(new Vertices_set(*this->m_is_lower_vertex))
    {
      this->build(graph);
    }

    template <class ElevatedGraphTraits>
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    T_Morse_theory_based_watershed_transform_for_minima(const Graph& graph, const Morse_function& function)
      : m_persistence_threshold(),
	m_graph(&graph),
	m_function(&function),
	m_is_internal_function(false),
	m_is_lower_vertex(new Is_lower_vertex(&graph, this->m_function)),
	m_sorted_vertices(new Vertices_set(*this->m_is_lower_vertex))
    {
      this->build(graph);
    }

    template <class ElevatedGraphTraits>
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    ~T_Morse_theory_based_watershed_transform_for_minima(void)
    {
      this->clear();
      if(this->m_is_internal_function)
	delete this->m_function;
    }

    template <class ElevatedGraphTraits>
    void 
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    add_vertex_to_tree(Vertex u, bool is_minimum)
    {
      Morse_coalescence_tree_vertex v = this->m_Morse_coalescence_tree.add_vertex(*this->m_is_lower_vertex);
      this->m_Morse_coalescence_tree[v].vertex   = u;
      this->m_Morse_coalescence_tree[v].is_minimum = is_minimum;
      this->m_Morse_coalescence_tree[v].is_saddle = false;
      this->m_Morse_coalescence_tree_vertices[u].first = true;
      this->m_Morse_coalescence_tree_vertices[u].second = v;
    }

    template <class ElevatedGraphTraits>
    void 
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    add_minimum_to_tree(Vertex u)
    {
      this->add_vertex_to_tree(u, true);
    }

    template <class ElevatedGraphTraits>
    void 
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    add_saddle_to_tree(Vertex u)
    {
      this->add_vertex_to_tree(u, false);
    }

    template <class ElevatedGraphTraits>
    void 
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    add_edge_to_tree(Vertex u, Vertex v)
    {
      assert(this->m_Morse_coalescence_tree_vertices[u].first);
      assert(this->m_Morse_coalescence_tree_vertices[v].first);
      if(!this->m_Morse_coalescence_tree.is_parent(this->m_Morse_coalescence_tree_vertices[u].second, this->m_Morse_coalescence_tree_vertices[v].second))
	this->m_Morse_coalescence_tree.add_edge(this->m_Morse_coalescence_tree_vertices[u].second, this->m_Morse_coalescence_tree_vertices[v].second);
    }

    template <class ElevatedGraphTraits>
    template <class InputIterator>
    void 
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    initialize_union_find(InputIterator begin, InputIterator end)
    {
      assert(this->m_union_find.get_number_of_vertices() == 0);

      for(InputIterator it = begin; it != end; it++)
	{
	  this->m_union_find.make_set();
	  this->m_sorted_vertices->insert(*it);
	}
    }

    template <class ElevatedGraphTraits>
    void 
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    initialize(const Graph& graph)
    {
      this->clear();

      this->m_graph = &graph;
      this->m_is_lower_vertex = new Is_lower_vertex(this->m_graph, this->m_function);
      this->m_sorted_vertices = new Vertices_set(*this->m_is_lower_vertex);
    
      this->initialize_union_find(boost::vertices(*this->m_graph).first, boost::vertices(*this->m_graph).second);  
      this->m_Morse_coalescence_tree_vertices.resize(this->m_union_find.get_number_of_vertices(), std::make_pair(false, Morse_coalescence_tree_vertex()));
      this->m_Morse_coalescence_tree_vertices.reserve(this->m_union_find.get_number_of_vertices());

    }

    template <class ElevatedGraphTraits>
    bool
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    is_minimum_at_persistence_threshold_0(Vertex u)const
    {
      return this->m_Morse_coalescence_tree_vertices[u].first && this->m_Morse_coalescence_tree[this->m_Morse_coalescence_tree_vertices[u].second].is_minimum;
    }

    template <class ElevatedGraphTraits>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_other_minima_merging_at(Vertex u, Vertex lowest_neighbor, InputIterator begin, InputIterator end, OutputIterator out)
    {
      assert((*this->m_is_lower_vertex)(lowest_neighbor, u));

      for(InputIterator it = begin; it != end; it++)
	if(lowest_neighbor != *it)

	  if(!(*this->m_is_lower_vertex)(u, *it)) 

	    if(this->m_union_find.find_set(this->m_union_find[u]) != 
	       this->m_union_find.find_set(this->m_union_find[*it]))
	      {
		*out = *it;
		out++;
	      }
    
      return out;
    }

    //check that u is a saddle. If it is, the corresponding minimum is returned
    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_other_minima_merging_at(Vertex u, Vertex lowest_neighbor, OutputIterator out)
    {
      assert(!(*this->m_is_lower_vertex)(u, lowest_neighbor));

      //Particular case when u and its lowest neighbor are different,
      //not minima but have equal Morse value: we skip
      if((*this->m_is_lower_vertex)(lowest_neighbor, u))       
	return this->get_other_minima_merging_at(u, lowest_neighbor, 
						 boost::adjacent_vertices(u, *this->m_graph).first, 
						 boost::adjacent_vertices(u, *this->m_graph).second,
						 out);      
      else
	return out;
    }

    template <class ElevatedGraphTraits>
    typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::Vertex
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_lowest_neighbor(Vertex u)
    {
      FT min = 0;
      Vertex v_min = u;
      for(Out_edges_iterator it = boost::out_edges(u, *this->m_graph).first;
	  it != boost::out_edges(u, *this->m_graph).second; it++)
	{
	  FT pseudo_gradient = (*this->m_function)(*it, *this->m_graph);
	  if(pseudo_gradient < min)
	    {
	      min = pseudo_gradient;
	      v_min = boost::target(*it, *this->m_graph);
	    }
	}
      return v_min;
    }

    template <class ElevatedGraphTraits>
    typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::Vertex
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_minimum_of_connected_component(Vertex u)
    {
      Vertex minimum = u;

      Union_find_vertex* leader = this->m_union_find.find_set(this->m_union_find[u]);
      for(Independent_set_iterator it = this->m_union_find.independent_set_begin(leader);
	  it != this->m_union_find.independent_set_end(leader); it++)
	if((*this->m_is_lower_vertex)((*it)->get_union_find_index(), minimum))
	  minimum =  (*it)->get_union_find_index();
      return minimum;
    }

    template <class ElevatedGraphTraits>
    typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::Vertex
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_highest_critical_point_in_basin_of_but_not(Vertex u, Vertex v)
    {
      Vertex maximum = u;
      Union_find_vertex* leader = this->m_union_find.find_set(this->m_union_find[u]);
      for(Independent_set_iterator it = this->m_union_find.independent_set_begin(leader);
	  it != this->m_union_find.independent_set_end(leader); it++)
	if((*it)->get_union_find_index() != v)
	  if(this->is_minimum_at_persistence_threshold_0((*it)->get_union_find_index()) ||
	     this->is_saddle((*it)->get_union_find_index()))
	    if((*this->m_is_lower_vertex)(maximum, (*it)->get_union_find_index()))
	      maximum = (*it)->get_union_find_index();
    
      return maximum;
    }

    template <class ElevatedGraphTraits>
    void
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    merge_connected_components(Vertex u, Vertex v)
    {
      this->m_union_find.union_sets(this->m_union_find[u], this->m_union_find[v]);
    }

    template <class ElevatedGraphTraits>
    void
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    merge_basins_linked_by(Vertex saddle, Vertex minimum_1, Vertex minimum_2)
    {
      if((*this->m_is_lower_vertex)(minimum_2, minimum_1))
	std::swap(minimum_1, minimum_2);

      this->m_Morse_coalescence_tree[this->m_Morse_coalescence_tree_vertices[saddle].second].merged_minima.insert(minimum_2);

      this->add_edge_to_tree(saddle,  this->get_highest_critical_point_in_basin_of_but_not(minimum_1, saddle));
      this->add_edge_to_tree(saddle,  this->get_highest_critical_point_in_basin_of_but_not(minimum_2, saddle));
      std::pair<FT, FT> p = this->get_persistence_interval_of_highest_incident_minimum_of(saddle);
      this->m_sorted_saddles.insert(std::make_pair(p.second - p.first, saddle));
      this->merge_connected_components(minimum_1, minimum_2);        
    }

    template <class ElevatedGraphTraits>
    template <class InputIterator>
    void
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    merge_basins_linked_by(Vertex saddle, InputIterator begin, InputIterator end)
    {
      this->add_saddle_to_tree(saddle);
    
      for(InputIterator it = begin; it != end; it++)
	this->merge_basins_linked_by(saddle,
				     this->get_minimum_of_connected_component(saddle),
				     this->get_minimum_of_connected_component(*it));        
    }

    template <class ElevatedGraphTraits>
    void
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    build_basin(Vertex u)
    {
      Vertex lowest_neighbor = this->get_lowest_neighbor(u);
      if(u == lowest_neighbor)
	this->add_minimum_to_tree(u);
      else
	{
	  this->merge_connected_components(u, lowest_neighbor);
	  std::list<Vertex> neighbors;
	  this->get_other_minima_merging_at(u, lowest_neighbor, std::back_inserter(neighbors));
	  if(!neighbors.empty())
	    this->merge_basins_linked_by(u, neighbors.begin(), neighbors.end());
	}
      
    }

    template <class ElevatedGraphTraits>
    template <class InputIterator>
    void
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    build_basins(InputIterator begin, InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
	this->build_basin(*it);
    }

    template <class ElevatedGraphTraits>
    template <class InputIterator>
    void
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    initialize_with_persistence_threshold_0(InputIterator begin, InputIterator end)
    {
      this->m_union_find.reset();

      //make all saddles be saddles
      for(InputIterator it = begin; it != end; it++)
	if(this->m_Morse_coalescence_tree_vertices[*it].first)
	  if(this->is_minimum(*it))
	    this->m_Morse_coalescence_tree[this->m_Morse_coalescence_tree_vertices[*it].second].is_saddle = true;

      //make the basins
      for(InputIterator it = begin; it != end; it++)
	if(!this->is_saddle(*it))
	  this->merge_connected_components(*it,  this->get_lowest_neighbor(*it));
	else
	  {
	    Vertices_set incident_minima(*this->m_is_lower_vertex);
	    this->get_incident_minima_of(*it, std::inserter(incident_minima, incident_minima.begin()));
	    this->merge_connected_components(*it,  *incident_minima.begin());
	  }
    }

    template <class ElevatedGraphTraits>
    void
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    build(const Graph& graph)
    {
      this->initialize(graph);

      this->build_basins(this->m_sorted_vertices->begin(), this->m_sorted_vertices->end());

      this->initialize_with_persistence_threshold_0(this->m_sorted_vertices->begin(), this->m_sorted_vertices->end());
    }

    template <class ElevatedGraphTraits>
    void
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    build(const Graph& graph, const Morse_function& function)
    {
      if(this->m_is_internal_function)
	delete this->m_function;
      this->m_is_internal_function = false;
      this->m_function = &function;
      this->build(graph);
    }

    template <class ElevatedGraphTraits>
    std::pair<typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::FT, typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::FT>
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_persistence_interval_of_highest_incident_minimum_of(Vertex saddle)
    {
      assert(this->m_Morse_coalescence_tree_vertices[saddle].first);

      const FT&  v_saddle = (*this->m_function)(saddle, *this->m_graph);
      const FT&  v_min = (*this->m_function)(*this->m_Morse_coalescence_tree[this->m_Morse_coalescence_tree_vertices[saddle].second].merged_minima.rbegin(), *this->m_graph);
      return std::make_pair(v_min, v_saddle);
    }

    template <class ElevatedGraphTraits>
    void
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    increase_persistence_threshold(const FT& threshold)
    {
      Persistence_to_saddles_iterator begin = this->m_sorted_saddles.lower_bound(this->m_persistence_threshold);
      Persistence_to_saddles_iterator end   = this->m_sorted_saddles.upper_bound(threshold);
      for(Persistence_to_saddles_iterator it = begin; it != end; it++)
	{
	  std::vector<Vertex> incident_minima;
	  this->get_incident_minima_of(it->second, std::back_inserter(incident_minima));
	  for(unsigned i = 1; i != incident_minima.size(); i++)
	    this->m_union_find.union_sets(this->m_union_find[incident_minima[0] ], this->m_union_find[incident_minima[i] ]);
	  this->m_Morse_coalescence_tree[this->m_Morse_coalescence_tree_vertices[it->second].second].is_saddle = false;
	  assert(this->m_Morse_coalescence_tree_vertices[it->second].first);
	}
    }

    template <class ElevatedGraphTraits>
    void
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    decrease_persistence_threshold(const FT& threshold)
    {
      Persistence_to_saddles_iterator find = this->m_sorted_saddles.upper_bound(threshold);
      if(find != this->m_sorted_saddles.end())
	{
	  Morse_coalescence_tree_vertex u = *this->m_Morse_coalescence_tree.children_begin(this->m_Morse_coalescence_tree_vertices[find->second].second);
	  Morse_coalescence_tree_vertex v = *++this->m_Morse_coalescence_tree.children_begin(this->m_Morse_coalescence_tree_vertices[find->second].second);
	  this->m_union_find.rewind_before_union_sets(this->m_union_find[this->m_Morse_coalescence_tree[u].vertex],
						      this->m_union_find[this->m_Morse_coalescence_tree[v].vertex]);
      
	}

      //set the tag of unmerged saddles as not in a basin 
      Persistence_to_saddles_iterator begin = this->m_sorted_saddles.lower_bound(threshold);
      Persistence_to_saddles_iterator end   = this->m_sorted_saddles.upper_bound(this->m_persistence_threshold);
      for(Persistence_to_saddles_iterator it = begin; it != end; it++)
	this->m_Morse_coalescence_tree[this->m_Morse_coalescence_tree_vertices[it->second].second].is_saddle = true;
      
    }

    template <class ElevatedGraphTraits>
    void
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    update_persistence_threshold(const FT& threshold)
    {
      if(this->m_persistence_threshold < threshold)
	this->increase_persistence_threshold(threshold);
      else if(this->m_persistence_threshold > threshold)
	this->decrease_persistence_threshold(threshold);
      this->m_persistence_threshold = threshold;
    }


    template <class ElevatedGraphTraits>
    void
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    clear(void)
    { 
      if(this->m_is_lower_vertex != NULL)
	delete this->m_is_lower_vertex;
      this->m_is_lower_vertex = NULL;
      if(this->m_sorted_vertices != NULL)
	delete this->m_sorted_vertices;
      this->m_sorted_vertices = NULL;

      this->m_graph = NULL;

      this->m_persistence_threshold = 0;
    
      this->m_union_find.clear();

      this->m_sorted_saddles.clear();

      this->m_Morse_coalescence_tree.clear();
      this->m_Morse_coalescence_tree_vertices.clear();
    }
    
    template <class ElevatedGraphTraits>
    bool
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    is_minimum(Vertex u)
    {
      return this->get_minimum_of_connected_component(u) == u;
    }
    
    template <class ElevatedGraphTraits>
    bool
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    is_minimum(Vertex u, const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      bool b = this->is_minimum(u);
      this->update_persistence_threshold(t);
      return b;
    }

    template <class ElevatedGraphTraits>
    bool
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    is_saddle(Vertex u)const
    {
      return this->m_Morse_coalescence_tree_vertices[u].first && !this->m_Morse_coalescence_tree[this->m_Morse_coalescence_tree_vertices[u].second].is_saddle;
    }
    
    template <class ElevatedGraphTraits>
    bool
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    is_saddle(Vertex u, const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      bool b = this->is_saddle(u);
      this->update_persistence_threshold(t);
      return b;
    }
    
    template <class ElevatedGraphTraits>
    bool
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    are_in_same_basin(Vertex u, Vertex v)
    {
      return this->m_union_find.find_set(this->m_union_find[u]) == this->m_union_find.find_set(this->m_union_find[v]);
    }
    
    template <class ElevatedGraphTraits>
    bool
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    are_in_same_basin(Vertex u, Vertex v, const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      bool b = this->are_in_same_basin(u, v);
      this->update_persistence_threshold(t);
      return b;
    }

    template <class ElevatedGraphTraits>
    unsigned
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_number_of_minima(void)const
    {
      return this->m_union_find.get_number_of_independent_sets();
    }

    template <class ElevatedGraphTraits>
    unsigned
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_number_of_minima(const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      unsigned n = this->get_number_of_minima();
      this->update_persistence_threshold(t);
      return n;
    }

    template <class ElevatedGraphTraits>
    unsigned
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_number_of_saddles(void)const
    {
      return std::distance(this->m_sorted_saddles.upper_bound(this->m_persistence_threshold),
			   this->m_sorted_saddles.end());
    }

    template <class ElevatedGraphTraits>
    unsigned
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_number_of_saddles(const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      unsigned n = this->get_number_of_saddles();
      this->update_persistence_threshold(t);
      return n;
    }
    
    template <class ElevatedGraphTraits>
    typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::Vertex
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_minimum_of_basin_of(Vertex u)
    {
      return this->get_minimum_of_connected_component(u);
    }
    
    template <class ElevatedGraphTraits>
    typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::Vertex
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_minimum_of_basin_of(Vertex u, const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      Vertex v = this->get_minimum_of_basin_of(u);
      this->update_persistence_threshold(t);
      return v;
    }

    template <class ElevatedGraphTraits>
    unsigned
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_basin_size_of(Vertex u)
    {
      Union_find_vertex* basin = this->m_union_find.find_set(this->m_union_find[u]);
      return this->m_union_find.get_size_of_independent_set(basin);
    }

    template <class ElevatedGraphTraits>
    unsigned
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_basin_size_of(Vertex u, const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      unsigned n = this->get_basin_size_of(u);
      this->update_persistence_threshold(t);
      return n;
    }

    template <class ElevatedGraphTraits>
    std::pair<typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::FT, typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::FT>
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_persistence_interval_of_minimum_of(Vertex u)
    {
      Vertex min = this->get_minimum_of_basin_of(u);
    
      //find the saddle where this min merge will merge into another more persistent min 
      Morse_coalescence_tree_vertex v = this->m_Morse_coalescence_tree_vertices[min].second;
      if(!this->m_Morse_coalescence_tree.is_maximal_element(v))
	do
	  {
	    v = *this->m_Morse_coalescence_tree.parents_begin(v);
	  }
	while(!this->m_Morse_coalescence_tree.is_maximal_element(v) &&
	      this->m_Morse_coalescence_tree[v].merged_minima.find(min) == this->m_Morse_coalescence_tree[v].merged_minima.end());

      Vertex max = this->m_Morse_coalescence_tree[v].vertex;
      if(this->m_Morse_coalescence_tree[this->m_Morse_coalescence_tree_vertices[max].second].merged_minima.find(min) == 
	 this->m_Morse_coalescence_tree[this->m_Morse_coalescence_tree_vertices[max].second].merged_minima.end())
	if(std::numeric_limits<FT>::has_infinity)
	  return std::make_pair((*this->m_function)(min, *this->m_graph), std::numeric_limits<FT>::infinity());
	else
	  return std::make_pair((*this->m_function)(min, *this->m_graph), std::numeric_limits<FT>::max());
      else
	return std::make_pair((*this->m_function)(min, *this->m_graph), (*this->m_function, *this->m_graph)(max));

    }

    template <class ElevatedGraphTraits>
    std::pair<typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::FT, typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::FT>
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_persistence_interval_of_minimum_of(Vertex u, const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      std::pair<FT, FT> interval = this->get_persistence_interval_of_minimum_of(u);
      this->update_persistence_threshold(t);
      return interval;
    }

    template <class ElevatedGraphTraits>
    typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::FT
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_persistence_of_minimum_of(Vertex u)
    {
      std::pair<FT, FT> p = this->get_persistence_interval_of_minimum_of(u);
      if(!std::numeric_limits<FT>::has_infinity && p.second == std::numeric_limits<FT>::max())
	return p.second;
      else
	return p.second - p.first;
    }

    template <class ElevatedGraphTraits>
    typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::FT
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_persistence_of_minimum_of(Vertex u, const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      FT p = this->get_persistence_of_minimum_of(u);
      this->update_persistence_threshold(t);
      return p;
    }

    template <class ElevatedGraphTraits>
    const typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::FT&
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_persistence_threshold(void)const
    {
      return this->m_persistence_threshold;
    }

    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_critical_thresholds(OutputIterator out)const
    {
      for(Persistence_to_saddles_iterator it = this->m_sorted_saddles.begin(); it != this->m_sorted_saddles.end(); it = this->m_sorted_saddles.upper_bound(it->first))
	{
	  *out = it->first;
	  out++;
	}
      return out;
    }
    
    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_minima(OutputIterator out)
    {
      for(Leaders_iterator it = this->m_union_find.leaders_begin(); it != this->m_union_find.leaders_end(); it++)
	{
	  *out = this->get_minimum_of_connected_component((*it)->get_union_find_index());
	  out++;
	}
      return out;
    }

    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_minima(OutputIterator out, const FT& threshold)
    {
      FT p = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      out = this->get_minima(out);
      this->update_persistence_threshold(p);
      return out;
    }


    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_saddles(OutputIterator out)
    {
      for(Persistence_to_saddles_iterator it = this->m_sorted_saddles.upper_bound(this->m_persistence_threshold); it != this->m_sorted_saddles.end(); it++)
	{
	  *out = it->second;
	  out++;
	}
      return out;
    }

    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_saddles(OutputIterator out, const FT& threshold)
    {
      FT p = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      out = this->get_saddles(out);
      this->update_persistence_threshold(p);
      return out;
    }

    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_incident_minima_of(Vertex saddle, OutputIterator out)
    {
      Morse_coalescence_tree_vertex u = this->m_Morse_coalescence_tree_vertices[saddle].second;
      for(Morse_coalescence_tree_children_iterator 
	    it = this->m_Morse_coalescence_tree.children_begin(u);
	  it != this->m_Morse_coalescence_tree.children_end(u); it++)
	{
	  *out = this->get_minimum_of_connected_component(this->m_Morse_coalescence_tree[*it].vertex);
	  out++;
	}
      return out;
    }

    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_incident_minima_of(Vertex saddle, OutputIterator out, const FT& threshold)
    {
      FT p = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      out = this->get_incident_minima_of(saddle, out);
      this->update_persistence_threshold(p);
      return out;
    }

    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_basin_of(Vertex u, OutputIterator out)
    {
      Union_find_vertex* basin = this->m_union_find.find_set(this->m_union_find[u]);
      for(Independent_set_iterator it = this->m_union_find.independent_set_begin(basin); 
	  it != this->m_union_find.independent_set_end(basin); it++)
	{
	  *out = (*it)->get_union_find_index();
	  out++;
	}
      return out;
    }

    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_basin_of(Vertex u, OutputIterator out, const FT& threshold)
    {
      FT p = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      out = this->get_basin_of(u, out);
      this->update_persistence_threshold(p);
      return out;
    }

    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_finite_persistence_intervals(OutputIterator out)
    {
      for(Persistence_to_saddles_iterator it = this->m_sorted_saddles.upper_bound(this->m_persistence_threshold);
	  it != this->m_sorted_saddles.end(); it++)
	{
	  *out = this->get_persistence_interval_of_highest_incident_minimum_of(it->second);
	  out++;
	}
      return out;
    }

    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_finite_persistence_intervals(OutputIterator out, const FT& threshold)
    {
      FT p = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      out = this->get_finite_persistence_intervals(out);
      this->update_persistence_threshold(p);
      return out;
    }

    template <class ElevatedGraphTraitsBase>
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    T_Morse_theory_based_watershed_transform_for_maxima(void)
      : m_function(),
	m_transform_base(this->m_function)
    {
    }

    template <class ElevatedGraphTraitsBase>
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    T_Morse_theory_based_watershed_transform_for_maxima(const Function_base& function)
      : m_function(&function),
	m_transform_base(this->m_function)     
    {
    }

    template <class ElevatedGraphTraitsBase>
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    T_Morse_theory_based_watershed_transform_for_maxima(const Graph& graph)
      : m_function(),
	m_transform_base(graph, this->m_function)
    {
    }

    template <class ElevatedGraphTraitsBase>
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    T_Morse_theory_based_watershed_transform_for_maxima(const Graph& graph, const Function_base& function)
      : m_function(&function),
	m_transform_base(graph, this->m_function)
    {
    }

    template <class ElevatedGraphTraitsBase>
    void
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    build(const Graph& graph)
    {
      this->m_transform_base.build(graph);
    }

    template <class ElevatedGraphTraitsBase>
    void
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    build(const Graph& graph, const Function_base& function)
    {
      if(this->m_function.m_is_internal)
	delete this->m_function.m_function;
      this->m_function.m_function = &function;
      this->m_function.m_is_internal = false;
      this->m_transform_base.build(graph, this->m_function);
    }

    template <class ElevatedGraphTraitsBase>
    void
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    clear(void)
    {
      this->m_transform_base.clear();
    }

    template <class ElevatedGraphTraitsBase>
    void
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    update_persistence_threshold(const FT& threshold)
    {
      this->m_transform_base.update_persistence_threshold(threshold);
    }

    template <class ElevatedGraphTraitsBase>
    bool
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    is_maximum(Vertex u)
    {
      return this->m_transform_base.is_minimum(u);
    }

    template <class ElevatedGraphTraitsBase>
    bool
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    is_maximum(Vertex u, const FT& threshold)
    {
      return this->m_transform_base.is_minimum(u, threshold);
    }

    template <class ElevatedGraphTraitsBase>
    bool
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    is_saddle(Vertex u)const
    {
      return this->m_transform_base.is_saddle(u);
    }

    template <class ElevatedGraphTraitsBase>
    bool
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    is_saddle(Vertex u, const FT& threshold)
    {
      return this->m_transform_base.is_saddle(u, threshold);
    }

    template <class ElevatedGraphTraitsBase>
    unsigned
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_number_of_maxima(void)const
    {
      return this->m_transform_base.get_number_of_minima();
    }

    template <class ElevatedGraphTraitsBase>
    unsigned
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_number_of_maxima(const FT& threshold)
    {
      return this->m_transform_base.get_number_of_minima(threshold);
    }

    template <class ElevatedGraphTraitsBase>
    unsigned
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_number_of_saddles(void)const
    {
      return this->m_transform_base.get_number_of_saddles();
    }

    template <class ElevatedGraphTraitsBase>
    unsigned
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_number_of_saddles(const FT& threshold)
    {
      return this->m_transform_base.get_number_of_saddles(threshold);
    }

    template <class ElevatedGraphTraitsBase>
    typename T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::Vertex
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_maximum_of_basin_of(Vertex u)
    {
      return this->m_transform_base.get_minimuum_of_basin_of(u);
    }

    template <class ElevatedGraphTraitsBase>
    typename T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::Vertex
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_maximum_of_basin_of(Vertex u, const FT& threshold)
    {
      return this->m_transform_base.get_minimuum_of_basin_of(u, threshold);
    }

    template <class ElevatedGraphTraitsBase>
    bool
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    are_in_same_basin(Vertex u, Vertex v)
    {
      return this->m_transform_base.are_in_same_basin(u, v);
    }

    template <class ElevatedGraphTraitsBase>
    bool
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    are_in_same_basin(Vertex u, Vertex v, const FT& threshold)
    {
      return this->m_transform_base.are_in_same_basin(u, v, threshold);
    }

    template <class ElevatedGraphTraitsBase>
    unsigned
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_basin_size_of(Vertex u)
    {
      return this->m_transform_base.get_basin_size_of(u);
    }

    template <class ElevatedGraphTraitsBase>
    unsigned
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_basin_size_of(Vertex u, const FT& threshold)
    {
      return this->m_transform_base.get_basin_size_of(u, threshold);
    }

    template <class ElevatedGraphTraitsBase>
    std::pair<typename T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::FT, typename T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::FT>
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_persistence_interval_of_maximum_of(Vertex u)
    {
      std::pair<FT, FT> p = this->m_transform_base.get_persistence_interval_of_minimum_of(u);
      if(!std::numeric_limits<FT>::has_infinity && p.second == std::numeric_limits<FT>::max())
	return std::make_pair(-p.first, std::numeric_limits<FT>::min());
      else
	return std::make_pair(-p.first, -p.second);
    }

    template <class ElevatedGraphTraitsBase>
    std::pair<typename T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::FT, typename T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::FT>
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_persistence_interval_of_maximum_of(Vertex u, const FT& threshold)
    {
      std::pair<FT, FT> p = this->m_transform_base.get_persistence_interval_of_minimum_of(u, threshold);
      if(!std::numeric_limits<FT>::has_infinity && p.second == std::numeric_limits<FT>::max())
	return std::make_pair(-p.first, std::numeric_limits<FT>::min());
      else
	return std::make_pair(-p.first, -p.second);
    }

    template <class ElevatedGraphTraitsBase>
    typename T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::FT
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_persistence_of_maximum_of(Vertex u)
    {
      std::pair<FT, FT> p = this->get_persistence_interval_of_maximum_of(u);
      if(!std::numeric_limits<FT>::has_infinity && p.second == std::numeric_limits<FT>::min())
	return p.second;
      else
	return p.first - p.second;
    }

    template <class ElevatedGraphTraitsBase>
    typename T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::FT
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_persistence_of_maximum_of(Vertex u, const FT& threshold)
    {
      std::pair<FT, FT> p = this->get_persistence_interval_of_maximum_of(u, threshold);
      if(!std::numeric_limits<FT>::has_infinity && p.second == std::numeric_limits<FT>::min())
	return p.second;
      else
	return p.first - p.second;
    }


    template <class ElevatedGraphTraitsBase>
    const typename T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::FT& 
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_persistence_threshold(void)const
    {
      return this->m_transform_base.get_persistence_threshold();
    }

    template <class ElevatedGraphTraitsBase>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_critical_thresholds(OutputIterator out)const
    {
      return this->m_transform_base.get_critical_thresholds(out);
    }

    template <class ElevatedGraphTraitsBase>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_maxima(OutputIterator out)
    {
      return this->m_transform_base.get_minima(out);
    }

    template <class ElevatedGraphTraitsBase>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_maxima(OutputIterator out, const FT& threshold)
    {
      return this->m_transform_base.get_minima(out, threshold);
    }

    template <class ElevatedGraphTraitsBase>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_saddles(OutputIterator out)
    {
      return this->m_transform_base.get_saddles(out);
    }

    template <class ElevatedGraphTraitsBase>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_saddles(OutputIterator out, const FT& threshold)
    {
      return this->m_transform_base.get_saddles(out, threshold);
    }

    template <class ElevatedGraphTraitsBase>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_incident_maxima_of(Vertex saddle, OutputIterator out)
    {
      return this->m_transform_base.get_incident_minima_of(saddle, out);
    }

    template <class ElevatedGraphTraitsBase>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_incident_maxima_of(Vertex saddle, OutputIterator out, const FT& threshold)
    {
      return this->m_transform_base.get_incident_minima_of(saddle, out, threshold);
    }  

    template <class ElevatedGraphTraitsBase>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_basin_of(Vertex u, OutputIterator out)
    {
      return this->m_transform_base.get_basin_of(u, out);
    }

    template <class ElevatedGraphTraitsBase>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_basin_of(Vertex u, OutputIterator out, const FT& threshold)
    {
      return this->m_transform_base.get_basin_of(u, out, threshold);
    }

    template <class ElevatedGraphTraitsBase>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_finite_persistence_intervals(OutputIterator out)
    {
      std::vector<std::pair<FT, FT> > intervals;
      this->m_transform_base.get_finite_persistence_intervals(std::back_inserter(intervals));
      for(unsigned i = 0; i < intervals.size(); i++)
	{
	  if(!std::numeric_limits<FT>::has_infinity && intervals[i].second == std::numeric_limits<FT>::max())
	    *out = std::make_pair(-intervals[i].first, std::numeric_limits<FT>::min());
	  else
	    *out = std::make_pair(-intervals[i].first, -intervals[i].second);
	  out++;
	}
      return out;
    }

    template <class ElevatedGraphTraitsBase>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_finite_persistence_intervals(OutputIterator out, const FT& threshold)
    {
      std::vector<std::pair<FT, FT> > intervals;
      this->m_transform_base.get_finite_persistence_intervals(std::back_inserter(intervals), threshold);
      for(unsigned i = 0; i < intervals.size(); i++)
	{
	  if(!std::numeric_limits<FT>::has_infinity && intervals[i].second == std::numeric_limits<FT>::max())
	    *out = std::make_pair(-intervals[i].first, std::numeric_limits<FT>::min());
	  else
	    *out = std::make_pair(-intervals[i].first, -intervals[i].second);
	  out++;
	}
      return out;
    }


  }//end namespace GT

}//end namespace SBL


#endif

