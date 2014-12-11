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

#include <SBL/CADS/Disconnectivity_forest_with_persistence_traits.hpp>

#include <boost/progress.hpp>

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

    public:

      
      typedef SBL::CADS::T_Disconnectivity_forest_with_persistence_traits<FT, std::list<Vertex> > Disconnectivity_forest_traits;

      typedef typename Disconnectivity_forest_traits::Graph                                      Disconnectivity_forest;

      typedef std::vector<std::pair<typename Disconnectivity_forest_traits::Vertex, 
				    bool> >                                                      Disconnectivity_forest_vertices_to_input_vertices;

    private:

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
  
    
      //! \name Attributes
      //! @{  

    private:  

      //Input graph
      const Graph*                   m_graph;

      const Morse_function*          m_function;

      bool                           m_is_internal_function;

      Is_lower_vertex*               m_is_lower_vertex;

      Vertices_set*                  m_sorted_vertices;

      std::multimap<Vertex, std::pair<Vertex, Vertex>, Is_lower_vertex>*  m_bifurcations_1_to_minima;

      //Output Tree
      Disconnectivity_forest         m_forest;

      Disconnectivity_forest_vertices_to_input_vertices m_vertices_map;
    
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
      //! \name Flow operations
      //! @{  

    private:  

      //check that u is a saddle by checking if there is a neighbor in another basin than the lowest neighbor
      template <class InputIterator, class OutputIterator>
      inline OutputIterator get_minima_merging_at(Vertex u, 
						  InputIterator begin, InputIterator end, OutputIterator out);
    
      template <class OutputIterator>
      inline OutputIterator get_minima_merging_at(Vertex u, OutputIterator out);
    
      //access from the Morse Function Graph to the gradient of u
      inline Vertex get_lowest_neighbor(Vertex u);
    
      //! @}
      //! \name Build the tree
      //! @{  

    private:  

      //check if u is a minimum or a saddle. If it is, add u to the
      //Morse tree and update the Union-Find structure
      inline void build_basin(Vertex u);

      //build the union-find structure and the Morse tree by parsing all
      //vertices in the input graph in increasing order of Morse value
      template <class InputIterator>
      inline void build_basins(InputIterator begin, InputIterator end);

      //Initialize the current structure by clearing it and setting up the input values.
      inline void initialize(const Graph& graph);
    
      //! @}
      //! \name Operations on the Tree structure
      //! @{  

    public: 

      inline const Graph& get_graph(void)const;

      inline typename Disconnectivity_forest_traits::Vertex get_disconnectivity_vertex(Vertex u)const;

      inline Disconnectivity_forest& get_disconnectivity_forest(void);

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
    
      //Return the number of vertices in the basin containing u for the
      //current threshold.
      inline unsigned get_basin_size_of(Vertex u);

      //Return the number of vertices in the basin containing u for the
      //given threshold.
      inline unsigned get_basin_size_of(Vertex u, const FT& threshold);

      inline FT get_persistence_of_minimum(Vertex u);
        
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
    
      //u is not a saddle
      inline Vertex get_minimum_of(Vertex u);
    
      //u is not a saddle
      inline Vertex get_minimum_of(Vertex u, const FT& threshold);

      //u is not a saddle
      template <class OutputIterator>
      inline OutputIterator get_basin_of(Vertex u, OutputIterator out);
    
      //u is not a saddle
      template <class OutputIterator>
      inline OutputIterator get_basin_of(Vertex u, OutputIterator out, const FT& threshold);

      template <class OutputIterator>
      inline OutputIterator get_incident_minima_of(Vertex saddle, OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator get_incident_minima_of(Vertex saddle, OutputIterator out, const FT& threshold); 

      //better to return intervals of remaining minima
      template <class OutputIterator>
      inline OutputIterator get_finite_persistence_intervals(OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator get_finite_persistence_intervals(OutputIterator out, const FT& threshold);
        
      //! @}
      //! \name Accessors on stored paths
      //! @{  

    public: 

      template <class OutputIterator>
      inline OutputIterator get_paths(OutputIterator out);
    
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

    public:

      typedef typename Morse_theory_based_watershed_transform_base::Disconnectivity_forest_traits  Disconnectivity_forest_traits;

      typedef typename Morse_theory_based_watershed_transform_base::Disconnectivity_forest         Disconnectivity_forest;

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

      inline const Graph& get_graph(void)const;

      inline typename Disconnectivity_forest_traits::Vertex get_disconnectivity_vertex(Vertex u)const;

      inline Disconnectivity_forest& get_disconnectivity_forest(void);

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
    
      //Return the number of vertices in the basin containing u for the
      //current threshold.
      inline unsigned get_basin_size_of(Vertex u);

      //Return the number of vertices in the basin containing u for the
      //given threshold.
      inline unsigned get_basin_size_of(Vertex u, const FT& threshold);

      inline FT get_persistence_of_maximum(Vertex u);
        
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
    
      //u is not a saddle
      inline Vertex get_maximum_of(Vertex u);
    
      //u is not a saddle
      inline Vertex get_maximum_of(Vertex u, const FT& threshold);
    
      //u is not a saddle
      template <class OutputIterator>
      inline OutputIterator get_basin_of(Vertex u, OutputIterator out);
    
      //u is not a saddle
      template <class OutputIterator>
      inline OutputIterator get_basin_of(Vertex u, OutputIterator out, const FT& threshold);

      template <class OutputIterator>
      inline OutputIterator get_incident_maxima_of(Vertex saddle, OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator get_incident_maxima_of(Vertex saddle, OutputIterator out, const FT& threshold); 

      //better to return intervals of remaining maxima
      template <class OutputIterator>
      inline OutputIterator get_finite_persistence_intervals(OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator get_finite_persistence_intervals(OutputIterator out, const FT& threshold);
        
      //! @}
      //! \name Accessors on stored paths
      //! @{  

    public: 

      template <class OutputIterator>
      inline OutputIterator get_paths(OutputIterator out);
    
      //! @}

    };//end class T_Morse_theory_based_watershed_transform_for_maxima

    template <class ElevatedGraphTraits>
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    T_Morse_theory_based_watershed_transform_for_minima(void)
      : m_graph(NULL),
	m_function(new Morse_function()),
	m_is_internal_function(true),
	m_is_lower_vertex(NULL),
	m_sorted_vertices(NULL),
	m_bifurcations_1_to_minima(NULL)
    {
    }

    template <class ElevatedGraphTraits>
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    T_Morse_theory_based_watershed_transform_for_minima(const Morse_function& function)
      : m_graph(NULL),
	m_function(&function),
	m_is_internal_function(false),
	m_is_lower_vertex(NULL),
	m_sorted_vertices(NULL),
	m_bifurcations_1_to_minima(NULL)
    {
    }

    template <class ElevatedGraphTraits>
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    T_Morse_theory_based_watershed_transform_for_minima(const Graph& graph)
      : m_graph(&graph),
	m_function(new Morse_function()),
	m_is_internal_function(true),
	m_is_lower_vertex(new Is_lower_vertex(&graph, this->m_function)),
	m_sorted_vertices(new Vertices_set(*this->m_is_lower_vertex)),
	m_bifurcations_1_to_minima(new std::multimap<Vertex, std::pair<Vertex, Vertex>, Is_lower_vertex>(*this->m_is_lower_vertex))
    {
      this->build(graph);
    }

    template <class ElevatedGraphTraits>
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    T_Morse_theory_based_watershed_transform_for_minima(const Graph& graph, const Morse_function& function)
      : m_graph(&graph),
	m_function(&function),
	m_is_internal_function(false),
	m_is_lower_vertex(new Is_lower_vertex(&graph, this->m_function)),
	m_sorted_vertices(new Vertices_set(*this->m_is_lower_vertex)),
	m_bifurcations_1_to_minima(new std::multimap<Vertex, std::pair<Vertex, Vertex>, Is_lower_vertex>(*this->m_is_lower_vertex))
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
    initialize(const Graph& graph)
    {
      this->clear();

      this->m_graph = &graph;
      this->m_is_lower_vertex = new Is_lower_vertex(this->m_graph, this->m_function);
      this->m_sorted_vertices = new Vertices_set(*this->m_is_lower_vertex);
      this->m_bifurcations_1_to_minima = new std::multimap<Vertex, std::pair<Vertex, Vertex>, Is_lower_vertex>(*this->m_is_lower_vertex);

      std::copy(boost::vertices(*this->m_graph).first, boost::vertices(*this->m_graph).second, std::inserter(*this->m_sorted_vertices,
													     this->m_sorted_vertices->begin()));
    
      this->m_vertices_map.resize(boost::num_vertices(*this->m_graph), std::make_pair(typename Disconnectivity_forest_traits::Vertex(), false));
      this->m_vertices_map.reserve(boost::num_vertices(*this->m_graph));

    }

    template <class ElevatedGraphTraits>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_minima_merging_at(Vertex u, InputIterator begin, InputIterator end, OutputIterator out)
    {
      for(InputIterator it = begin; it != end; it++)
	if(!(*this->m_is_lower_vertex)(u, *it)) 
	  {	    
	    Vertex v = *it;
	    Vertex neighbor = v;
	    do
	      {
		v = neighbor;
		neighbor = this->get_lowest_neighbor(v);
	      }
	    while(v != neighbor);

	    //patch: if height of u and neighbor are equal, it is
	    //possible that neighbor has not been already processed :
	    //in this case, we do not consider it as a minimum
	    if(!(*this->m_is_lower_vertex)(neighbor, u) && !this->m_vertices_map[neighbor].second)
	      continue;
	    *out = neighbor;
	  }
      
      return out;
    }

    //check that u is a saddle. If it is, the corresponding minimum is returned
    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_minima_merging_at(Vertex u, OutputIterator out)
    {
      return this->get_minima_merging_at(u, 
					 boost::adjacent_vertices(u, *this->m_graph).first, 
					 boost::adjacent_vertices(u, *this->m_graph).second,
					 out);      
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
    void
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    build_basin(Vertex u)
    {
      Vertex lowest_neighbor = this->get_lowest_neighbor(u);
      if(u == lowest_neighbor)
	{
	  this->m_vertices_map[u] = std::make_pair(Disconnectivity_forest_traits::add_new_leaf((*this->m_function)(u, *this->m_graph), this->m_forest), true);
	  Disconnectivity_forest_traits::get_data(this->m_vertices_map[u].first, this->m_forest).push_back(u); 
	}
      else
	{
	  std::vector<Vertex> neighbors;
	  this->get_minima_merging_at(u, std::back_inserter(neighbors));
	  std::set<Vertex> sorted_neighbors(neighbors.begin(), neighbors.end());
	  
	  std::set<typename Disconnectivity_forest_traits::Vertex> to_insert;
	  for(unsigned i = 0; i < neighbors.size(); i++)
	    {
	      assert(this->get_lowest_neighbor(neighbors[i]) == neighbors[i]);
	      assert(this->m_vertices_map[neighbors[i]].second);
	      to_insert.insert(this->m_vertices_map[neighbors[i]].first);
	    }
	      
	  //we record which are the minima really connected by this
	  //saddle. If the mins are already connected, the
	  //bifurcations are not saddles-1, so we do not insert them
	  if(sorted_neighbors.size() > 1)
	    for(typename std::set<Vertex>::const_iterator it = sorted_neighbors.begin(); it != sorted_neighbors.end(); it++)
	      for(typename std::set<Vertex>::const_iterator jt = it; jt != sorted_neighbors.end(); jt++)
		if(it != jt && this->get_minimum_of(*it) != this->get_minimum_of(*jt))
		  {
		    this->m_bifurcations_1_to_minima->insert(std::make_pair(u, std::make_pair(this->get_minimum_of(*it), this->get_minimum_of(*jt))));
		  }

	  //If only one incident minimum, u is not a saddle_1. If more
	  //than two saddles, we only have an assert for checking that
	  //case.
	  if(to_insert.size() > 1)
	    {
	      bool is_connected = false;
	      for(typename std::set<typename Disconnectivity_forest_traits::Vertex>::const_iterator 
		    it = to_insert.begin(); it != to_insert.end() && !is_connected; it++)
		if(it != to_insert.begin())
		  {
		    std::pair<typename Disconnectivity_forest_traits::Vertex, bool> 
		      p = Disconnectivity_forest_traits::connect_leaves(*to_insert.begin(),
									*it, (*this->m_function)(u, *this->m_graph), 
									this->m_forest);
		    //ensure than there is no degenerated saddle, i.e saddles connecting more than two minima.
		    assert(!is_connected || !p.second);
		    if(p.second)
		      {
			is_connected = true;
			this->m_vertices_map[u] = p;
			Disconnectivity_forest_traits::get_data(this->m_vertices_map[u].first, this->m_forest).push_back(u); 
			//Here, if p is not persistent, we should link
			//it to the lowest incident minimum rather
			//than another internal vertex, if any.
			if(!this->m_forest[p.first].is_persistent_internal_vertex)
			  {      
			    Disconnectivity_forest_traits::merge_basins(*to_insert.begin(), p.first, this->m_forest);
			    Disconnectivity_forest_traits::merge_basins(*it, p.first, this->m_forest);
			  }
		      }
		  }
	    }

	  while(lowest_neighbor != this->get_lowest_neighbor(lowest_neighbor))
	    lowest_neighbor = this->get_lowest_neighbor(lowest_neighbor);
	  assert(this->m_vertices_map[lowest_neighbor].second);
	  assert(lowest_neighbor != u);
	  Disconnectivity_forest_traits::get_data(this->m_vertices_map[lowest_neighbor].first, this->m_forest).push_back(u);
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
    void
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    build(const Graph& graph)
    {
      this->initialize(graph);
      this->build_basins(this->m_sorted_vertices->begin(), this->m_sorted_vertices->end());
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
    const typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::Graph&
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_graph(void)const
    {
      assert(this->m_graph != NULL);
      return *this->m_graph;
    }

    template <class ElevatedGraphTraits>
    typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::Disconnectivity_forest_traits::Vertex
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_disconnectivity_vertex(Vertex u)const
    {
      assert(this->m_vertices_map[u].second);
      return this->m_vertices_map[u].first;
    }

    template <class ElevatedGraphTraits>
    typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::Disconnectivity_forest&
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_disconnectivity_forest(void)
    {
      return this->m_forest;
    }

    template <class ElevatedGraphTraits>
    void
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    update_persistence_threshold(const FT& threshold)
    {
      Disconnectivity_forest_traits::set_persistence_threshold(threshold, this->m_forest);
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

      this->m_vertices_map.clear();
    }
    
    template <class ElevatedGraphTraits>
    bool
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    is_minimum(Vertex u)
    {
      return Disconnectivity_forest_traits::is_leaf(this->m_vertices_map[u].first, this->m_forest);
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
      return Disconnectivity_forest_traits::is_internal_vertex(this->m_vertices_map[u].first, this->m_forest);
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
    unsigned
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_number_of_minima(void)const
    {
      return Disconnectivity_forest_traits::get_number_of_leaves(this->m_forest);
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
      return  Disconnectivity_forest_traits::get_number_of_internal_vertices(this->m_forest);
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
    unsigned
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_basin_size_of(Vertex u)
    {
      std::list<Vertex> basin;
      this->get_basin_of(u, std::back_inserter(basin));
      return basin.size();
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
    typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::FT
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_persistence_of_minimum(Vertex u)
    {
      assert(this->m_vertices_map[u].second);
      return  Disconnectivity_forest_traits::get_persistence_of_leaf(this->m_vertices_map[u].first, this->m_forest);
    }

    template <class ElevatedGraphTraits>
    const typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::FT&
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_persistence_threshold(void)const
    {
      return boost::get_property(this->m_forest, boost::graph_name).persistence_threshold;
    }

    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_critical_thresholds(OutputIterator out)const
    {
      return Disconnectivity_forest_traits::get_critical_persistences(this->m_forest, out);
    }
    
    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_minima(OutputIterator out)
    {
      for(typename Disconnectivity_forest_traits::Leaves_iterator it = Disconnectivity_forest_traits::leaves(this->m_forest).first;
	  it != Disconnectivity_forest_traits::leaves(this->m_forest).second; it++)
	{
	  if(Disconnectivity_forest_traits::get_data(*it, this->m_forest).empty())
	    std::cerr << "WARNING: leaf without minimum" << std::endl;
	  if(Disconnectivity_forest_traits::get_data(*it, this->m_forest).front() >= boost::num_vertices(*this->m_graph))
	    std::cerr << "WARNING: Out Of Range Index" << std::endl;
	  *out = Disconnectivity_forest_traits::get_data(*it, this->m_forest).front();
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
      for(typename Disconnectivity_forest_traits::Internal_vertices_iterator 
	    it = Disconnectivity_forest_traits::internal_vertices(this->m_forest).first;
	  it != Disconnectivity_forest_traits::internal_vertices(this->m_forest).second; it++)
	*out = Disconnectivity_forest_traits::get_data(*it, this->m_forest).front();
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
    typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::Vertex
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_minimum_of(Vertex u)
    {
      std::set<Vertex, Is_lower_vertex> basin(*this->m_is_lower_vertex);
      this->get_basin_of(u, std::inserter(basin, basin.begin()));
      return *basin.begin();
    }

    template <class ElevatedGraphTraits>
    typename T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::Vertex
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_minimum_of(Vertex u, const FT& threshold)
    {
      FT p = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      Vertex v = this->get_minimum_of(u);
      this->update_persistence_threshold(p);
      return v;
    }

    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_basin_of(Vertex u, OutputIterator out)
    {
      //the problem here is the following:
      
      //when merging by persistence, in the union-find structure some
      //leaves may be blocked in persistent internal vertices. So
      //visiting only the cc of u is not sufficient to obtain all the
      //leaves in the basin of u.

      //two possibilities:

      //-- first, merge the non persistent leaves and internal
      //vertices only with leaves. The problem here is to decide which
      //leaf will receive the non persistent vertices

      //-- second, find all the persistent saddles and decide the
      //leaves that are in the basin of the input vertex: problem is
      //same as before.

      std::vector<typename Disconnectivity_forest_traits::Vertex> leaves;
      Disconnectivity_forest_traits::get_leaves_gathered_with(this->m_vertices_map[u].first, this->m_forest, std::back_inserter(leaves));
      for(unsigned i = 0; i < leaves.size(); i++)
	std::copy(Disconnectivity_forest_traits::get_data(leaves[i], this->m_forest).begin(),
		  Disconnectivity_forest_traits::get_data(leaves[i], this->m_forest).end(),
		  out);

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
    get_incident_minima_of(Vertex saddle, OutputIterator out)
    {
      std::vector<typename Disconnectivity_forest_traits::Vertex> leaves;
      Disconnectivity_forest_traits::leaves(this->m_vertices_map[saddle].first, this->m_forest, std::back_inserter(leaves));
      for(unsigned i = 0; i < leaves.size(); i++)
	*out = Disconnectivity_forest_traits::get_data(leaves[i], this->m_forest).front();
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
    get_finite_persistence_intervals(OutputIterator out)
    {
      return Disconnectivity_forest_traits::get_finite_persistence_intervals(this->m_forest, out);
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

    template <class ElevatedGraphTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_minima<ElevatedGraphTraits>::
    get_paths(OutputIterator out)
    {
      for(typename std::multimap<Vertex, std::pair<Vertex, Vertex>, Is_lower_vertex>::const_iterator it = this->m_bifurcations_1_to_minima->begin(); it != this->m_bifurcations_1_to_minima->end(); it++)
	if(this->m_forest[this->m_vertices_map[(*it).first].first].is_persistent_internal_vertex)
	  *out = boost::make_tuple((*it).second.first, (*it).first, (*it).second.second);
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
    const typename T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::Graph&
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_graph(void)const
    {
      return this->m_transform_base.get_graph();
    }

    template <class ElevatedGraphTraitsBase>
    typename T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::Disconnectivity_forest_traits::Vertex
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_disconnectivity_vertex(Vertex u)const
    {
      return this->m_transform_base.get_disconnectivity_vertex(u);
    }

    template <class ElevatedGraphTraitsBase>
    typename T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::Disconnectivity_forest&
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_disconnectivity_forest(void)
    {
      return this->m_transform_base.get_disconnectivity_forest();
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
    typename T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::FT
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_persistence_of_maximum(Vertex u)
    {
      return this->m_transform_base.get_persistence_of_minimum(u);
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
    typename T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::Vertex
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_maximum_of(Vertex u)
    {
      return this->m_transform_base.get_minimum_of(u);
    }

    template <class ElevatedGraphTraitsBase>
    typename T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::Vertex
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_maximum_of(Vertex u, const FT& threshold)
    {
      return this->m_transform_base.get_minimum_of(u, threshold);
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


    template <class ElevatedGraphTraitsBase>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_watershed_transform_for_maxima<ElevatedGraphTraitsBase>::
    get_paths(OutputIterator out)
    {
      return this->m_transform_base.get_paths(out);
    }


  }//end namespace GT

}//end namespace SBL


#endif

