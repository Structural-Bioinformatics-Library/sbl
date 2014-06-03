#ifndef _SBL_GT_PERSISTENCE_DIAGRAM_FOR_CONNECTED_COMPONENTS_HPP_
#define _SBL_GT_PERSISTENCE_DIAGRAM_FOR_CONNECTED_COMPONENTS_HPP_

/**
   \file Persistence_diagram_for_connected_components.hpp
   \brief Persistence diagram based on Union-Find operations.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 

   \li SBL/CADS/Union_find
 
   <b>External Dependency list</b> : None
*/

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif

namespace SBL
{

  namespace GT
  {

    //List of classes
    template <class UnionFind>
    class T_Get_birth_date_default;
    template <class UnionFind, class GetBirthDate>
    class T_Persistence_diagram_for_connected_components;

    /**
       \addPackageInternalComponent{Persistence_diagram, 

       \class T_Get_birth_date_default

       \brief Access to the birth date of a singleton, that is the index of the union-find vertex representing it.

       \tparam UnionFind Union-Find engine that could be any of the engines defined in the package \refPackage{Union_find}
       }
    */
    template <class UnionFind>
    class T_Get_birth_date_default
    {

      // Types

    public:

      typedef T_Get_birth_date_default<UnionFind> Self;

      typedef typename UnionFind::Vertex          Vertex;

      typedef typename Vertex::Index_type         result_type;

      //! \name Functor
      //! @{

    public:

      inline const result_type& operator()(const Vertex& u)const;

      inline const result_type& operator()(const Vertex& u, const Vertex& v)const;

      //! @}
      

    };//end class Get_birth_date_default

    /**
       \addPackageComponent{Persistence_diagram,  T_Persistence_diagram_for_connected_components,

       Persistence diagram based on Union-Find operations.,

       \tparam UnionFind Union-Find engine that could be any of the engines defined in the package \refPackage{Union_find}

       \tparam GetBirthDate Access to the birth date of a singleton (default is the order of insertion)
       }
    */
    template <class UnionFind = SBL::CADS::Union_find_default,
	      class GetBirthDate = T_Get_birth_date_default<UnionFind> >
    class T_Persistence_diagram_for_connected_components
    {

      // Types

    public:

      typedef T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>  Self;

      typedef typename GetBirthDate::FT                                                FT;

    private:

      typedef typename UnionFind::Vertex                                               Vertex;

      typedef typename UnionFind::Leaders_iterator                                     Leaders_iterator;
 
      typedef typename UnionFind::Independent_set_iterator                             Independent_set_iterator;

      struct Is_lower_vertex;

      typedef std::map<Vertex*, Vertex*, Is_lower_vertex>                              Leader_to_anchor_map;

      typedef std::multiset<Vertex*, Is_lower_vertex>                                  Vertices_set;

      //the tree representation
      struct Coalescence_tree_vertex_property;

      typedef T_Directed_acyclic_graph<Coalescence_tree_vertex_property>               Coalescence_tree; 
  
      typedef typename Coalescence_tree::Vertex                                        Coalescence_tree_vertex;

      typedef typename Coalescence_tree::Edge                                          Coalescence_tree_edge;

      typedef typename Coalescence_tree::Vertices_iterator                             Coalescence_tree_vertices_iterator;

      typedef typename Coalescence_tree::Children_iterator                             Coalescence_tree_children_iterator;
    
      typedef std::multimap<FT, Vertex*>                                               Persistence_to_saddles_map;
    
      typedef typename Persistence_to_saddles_map::const_iterator                      Persistence_to_saddles_iterator;
  
    
      //! \name Attributes
      //! @{  

    private:  

      const GetBirthDate*            m_birth_date;

      bool                           m_is_internal_birth_date;
    
      // persistence threshold to merge basins
      FT                             m_persistence_threshold;

      Union_find                     m_union_find;

      Is_lower_vertex*               m_is_lower_vertex;

      Vertices_set*                  m_sorted_vertices;

      Leader_to_anchor_map*          m_leaders_to_anchors;

      //Output Tree
      Coalescence_tree               m_coalescence_tree;

      //Map from vertices to Morse Tree vertices
      std::vector<std::pair<bool, Coalescence_tree_vertex> > m_coalescence_tree_vertices;

      Persistence_to_saddles_map     m_sorted_saddles;
    
      //! @}
      //! \name Constructors
      //! @{  

    public:  
  
      inline T_Persistence_diagram_for_connected_components(void);
  
      inline T_Persistence_diagram_for_connected_components(const GetBirthDate& birth_date);
  
      inline ~T_Persistence_diagram_for_connected_components(void);
    
      //! @}
      //! \name Build the tree
      //! @{  

    private:

      inline void add_vertex_to_tree(Vertex* u, bool is_minimum);

      inline void add_minimum_to_tree(Vertex* u);

      inline void add_saddle_to_tree(Vertex* u);

      inline void add_edge_to_tree(Vertex* u, Vertex* v);

    private:  

      //simple check of the tag of u in the Morse_coalescence_tree
      inline bool is_minimum_at_persistence_threshold_0(Vertex* u)const;

      //check that u is a saddle by checking if there is a neighbor in another basin than the lowest neighbor
      template <class InputIterator, class OutputIterator>
      inline OutputIterator get_other_minima_merging_at(Vertex* u, Vertex* lowest_neighbor, 
							InputIterator begin, InputIterator end, OutputIterator out);
    
      template <class OutputIterator>
      inline OutputIterator get_other_minima_merging_at(Vertex* u, Vertex* lowest_neighbor, OutputIterator out);
    
      //access from the Morse Function Graph to the gradient of u
      inline Vertex* get_lowest_neighbor(Vertex* u);

      //access to the vertex in the basin of u having the lowest Morse value.
      inline Vertex* get_minimum_of_connected_component(Vertex* u);

      //access to the vertex of acritical point in the basin of u having the highest Morse value, that is not v.
      inline Vertex* get_highest_critical_point_in_basin_of_but_not(Vertex* u, Vertex* v);

      //merge the basins of the input minima linked by the input
      //saddle. This method updates the Union-Find structure and the
      //Morse tree
      inline void merge_basins_linked_by(Vertex* saddle, Vertex* minimum_1, Vertex* minimum_2);

      template <class InputIterator>
      inline void merge_basins_linked_by(Vertex* saddle, InputIterator begin, InputIterator end);

      //check if u is a minimum or a saddle. If it is, add u to the
      //Morse tree and update the Union-Find structure
      inline void build_basin(Vertex* u);

      //build the union-find structure and the Morse tree by parsing all
      //vertices in the input graph in increasing order of Morse value
      template <class InputIterator>
      inline void build_basins(InputIterator begin, InputIterator end);

      //return the persistence of the highest minimum linked by the saddle
      inline std::pair<FT, FT> get_persistence_interval_of_highest_incident_minimum_of(Vertex* saddle);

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

      inline void clear(void);

      inline void reset(void);

      inline void make_new_connected_component(Vertex* u);

      //merge the c.cs of u and v in the Union-Find structure.
      inline void merge_connected_components(Vertex* u, Vertex* v);
    
      //! @}
      //! \name Queries on the Tree structure
      //! @{  

    public: 
    
      //Do the same job, but for the current threshold
      inline bool is_minimum(Vertex* u);
    
      //True iff u is a minimum for the given threshold
      inline bool is_minimum(Vertex* u, const FT& threshold);
    
      //Do the same job, but for the current threshold
      inline bool is_saddle(Vertex* u)const;
    
      //True iff u is a saddle for the given threshold
      inline bool is_saddle(Vertex* u, const FT& threshold);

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
      inline Vertex* get_minimum_of_basin_of(Vertex* u);
    
      //Return the minimum of the basin containing u for the current
      //threshold.
      inline Vertex* get_minimum_of_basin_of(Vertex* u, const FT& threshold);
    
      //Do the same job, but for the current threshold
      inline bool are_in_same_basin(Vertex* u, Vertex* v);

      //True iff the vertices are not saddles and in the same basin for the given threshold
      inline bool are_in_same_basin(Vertex* u, Vertex* v, const FT& threshold);
    
      //Return the number of vertices in the basin containing u for the
      //current threshold.
      inline unsigned get_basin_size_of(Vertex* u);

      //Return the number of vertices in the basin containing u for the
      //given threshold.
      inline unsigned get_basin_size_of(Vertex* u, const FT& threshold);

      //return the persistence of the minimum where u flows
      inline std::pair<FT, FT> get_persistence_interval_of_minimum_of(Vertex* u);

      inline std::pair<FT, FT> get_persistence_interval_of_minimum_of(Vertex* u, const FT& threshold);

      inline FT get_persistence_of_minimum_of(Vertex* u);

      inline FT get_persistence_of_minimum_of(Vertex* u, const FT& threshold);
        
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
      inline OutputIterator get_incident_minima_of(Vertex* saddle, OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator get_incident_minima_of(Vertex* saddle, OutputIterator out, const FT& threshold);  
    
      //u is not a saddle
      template <class OutputIterator>
      inline OutputIterator get_basin_of(Vertex* u, OutputIterator out);
    
      //u is not a saddle
      template <class OutputIterator>
      inline OutputIterator get_basin_of(Vertex* u, OutputIterator out, const FT& threshold);

      //better to return intervals of remaining minima
      template <class OutputIterator>
      inline OutputIterator get_finite_persistence_intervals(OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator get_finite_persistence_intervals(OutputIterator out, const FT& threshold);  

      //! @}      

    };//end class T_Persistence_diagram_for_connected_components

    template <class UnionFind, class GetBirthDate>
    struct T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
      Is_lower_vertex
    { 

    private:

      const GetBirthDate* m_birth_date;

    public:

      inline Is_lower_vertex(const GetBirthDate* birth_date = NULL)
	: m_birth_data(birth_date)
      { 
      }
      inline bool operator()(const Vertex* u, const Vertex* v)const
      { 
	return (*this->m_birth_date)(u) < (*this->m_birth_date)(v);
      }
    };//end struct Is_lower_vertex

    template <class UnionFind, class GetBirthDate>
    struct T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
      Coalescence_tree_vertex_property : public Directed_acyclic_graph_default_property
    {
      Vertex* vertex;   
      bool   is_minimum;
      bool   is_saddle;
      Vertices_set merged_minima;
      Coalescence_tree_vertex_property(void)
	: merged_minima()
      {
      }
      Coalescence_tree_vertex_property(const Is_lower_vertex& is_lower_vertex)
	: merged_minima(is_lower_vertex)
      {
      }
    };//end struct Coalescence_tree_vertex_property
    
    template <class UnionFind>
    const typename T_Get_birth_date_default<UnionFind>::result_type&
    T_Get_birth_date_default<UnionFind>::
    operator()(const Vertex& u)
    {
      return u.get_union_find_index();
    }
    
    template <class UnionFind>
    const typename T_Get_birth_date_default<UnionFind>::result_type&
    T_Get_birth_date_default<UnionFind>::
    operator()(const Vertex& u, const Vertex& v)
    {
      return u.get_union_find_index();
    }

    template <class UnionFind, class GetBirthDate>
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    T_Persistence_diagram_for_connected_components(void)
      : m_persistence_threshold(0),
	m_birth_date(new GetBirthDate()),
	m_is_internal_birth_date(true),
	m_is_lower_vertex(NULL),
	m_sorted_vertices(NULL),
	m_leaders_to_anchors(NULL)
    {
    }

    template <class UnionFind, class GetBirthDate>
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    T_Persistence_diagram_for_connected_components(const GetBirthDate& birth_date)
      : m_persistence_threshold(0),    
	m_birth_date(&birth_date),
	m_is_internal_birth_date(false),
	m_is_lower_vertex(NULL),
	m_sorted_vertices(NULL),
	m_leaders_to_anchors(NULL)
    {
    }

    template <class UnionFind, class GetBirthDate>
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    ~T_Persistence_diagram_for_connected_components(void)
    {
      this->clear();
      if(this->m_is_internal_birth_date)
	delete this->m_birth_date;
    }

    template <class UnionFind, class GetBirthDate>
    void 
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    add_vertex_to_tree(Vertex* u, bool is_minimum)
    {
      Coalescence_tree_vertex v = this->m_coalescence_tree.add_vertex(*this->m_is_lower_vertex);
      this->m_coalescence_tree[v].vertex   = u;
      this->m_coalescence_tree[v].is_minimum = is_minimum;
      this->m_coalescence_tree[v].is_saddle = false;
      this->m_coalescence_tree_vertices[u].first = true;
      this->m_coalescence_tree_vertices[u].second = v;
    }

    template <class UnionFind, class GetBirthDate>
    void 
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    add_minimum_to_tree(Vertex* u)
    {
      this->add_vertex_to_tree(u, true);
    }

    template <class UnionFind, class GetBirthDate>
    void 
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    add_saddle_to_tree(Vertex* u)
    {
      this->add_vertex_to_tree(u, false);
    }

    template <class UnionFind, class GetBirthDate>
    void 
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    add_edge_to_tree(Vertex* u, Vertex* v)
    {
      assert(this->m_coalescence_tree_vertices[u].first);
      assert(this->m_coalescence_tree_vertices[v].first);
      if(!this->m_coalescence_tree.is_parent(this->m_coalescence_tree_vertices[u].second, this->m_coalescence_tree_vertices[v].second))
	this->m_coalescence_tree.add_edge(this->m_coalescence_tree_vertices[u].second, this->m_coalescence_tree_vertices[v].second);
    }

    template <class UnionFind, class GetBirthDate>
    bool
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    is_minimum_at_persistence_threshold_0(Vertex* u)const
    {
      return this->m_coalescence_tree_vertices[u].first && this->m_coalescence_tree[this->m_coalescence_tree_vertices[u].second].is_minimum;
    }

    template <class UnionFind, class GetBirthDate>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_other_minima_merging_at(Vertex* u, Vertex* lowest_neighbor, InputIterator begin, InputIterator end, OutputIterator out)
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
    template <class UnionFind, class GetBirthDate>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_other_minima_merging_at(Vertex* u, Vertex* lowest_neighbor, OutputIterator out)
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

    template <class UnionFind, class GetBirthDate>
    typename T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::Vertex
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_lowest_neighbor(Vertex* u)
    {
      FT min = 0;
      Vertex* v_min = u;
      for(Out_edges_iterator it = boost::out_edges(u, *this->m_graph).first;
	  it != boost::out_edges(u, *this->m_graph).second; it++)
	{
	  FT pseudo_gradient = (*this->m_birth_date)(*it, *this->m_graph);
	  if(pseudo_gradient < min)
	    {
	      min = pseudo_gradient;
	      v_min = boost::target(*it, *this->m_graph);
	    }
	}
      return v_min;
    }

    template <class UnionFind, class GetBirthDate>
    typename T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::Vertex
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_minimum_of_connected_component(Vertex* u)
    {
      Vertex* minimum = u;

      Union_find_vertex* leader = this->m_union_find.find_set(this->m_union_find[u]);
      for(Independent_set_iterator it = this->m_union_find.independent_set_begin(leader);
	  it != this->m_union_find.independent_set_end(leader); it++)
	if((*this->m_is_lower_vertex)((*it)->get_union_find_index(), minimum))
	  minimum =  (*it)->get_union_find_index();
      return minimum;
    }

    template <class UnionFind, class GetBirthDate>
    typename T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::Vertex
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_highest_critical_point_in_basin_of_but_not(Vertex* u, Vertex* v)
    {
      Vertex* maximum = u;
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

    template <class UnionFind, class GetBirthDate>
    void
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    merge_basins_linked_by(Vertex* saddle, Vertex* minimum_1, Vertex* minimum_2)
    {
      if((*this->m_is_lower_vertex)(minimum_2, minimum_1))
	std::swap(minimum_1, minimum_2);

      this->m_coalescence_tree[this->m_coalescence_tree_vertices[saddle].second].merged_minima.insert(minimum_2);

      this->add_edge_to_tree(saddle,  this->get_highest_critical_point_in_basin_of_but_not(minimum_1, saddle));
      this->add_edge_to_tree(saddle,  this->get_highest_critical_point_in_basin_of_but_not(minimum_2, saddle));
      std::pair<FT, FT> p = this->get_persistence_interval_of_highest_incident_minimum_of(saddle);
      this->m_sorted_saddles.insert(std::make_pair(p.second - p.first, saddle));
      this->merge_connected_components(minimum_1, minimum_2);        
    }

    template <class UnionFind, class GetBirthDate>
    template <class InputIterator>
    void
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    merge_basins_linked_by(Vertex* saddle, InputIterator begin, InputIterator end)
    {
      this->add_saddle_to_tree(saddle);
    
      for(InputIterator it = begin; it != end; it++)
	this->merge_basins_linked_by(saddle,
				     this->get_minimum_of_connected_component(saddle),
				     this->get_minimum_of_connected_component(*it));        
    }

    template <class UnionFind, class GetBirthDate>
    void
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    build_basin(Vertex* u)
    {
      Vertex* lowest_neighbor = this->get_lowest_neighbor(u);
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

    template <class UnionFind, class GetBirthDate>
    template <class InputIterator>
    void
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    build_basins(InputIterator begin, InputIterator end)
    {
      for(InputIterator it = begin; it != end; it++)
	this->build_basin(*it);
    }

    template <class UnionFind, class GetBirthDate>
    template <class InputIterator>
    void
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    initialize_with_persistence_threshold_0(InputIterator begin, InputIterator end)
    {
      this->m_union_find.reset();

      //make all saddles be saddles
      for(InputIterator it = begin; it != end; it++)
	if(this->m_coalescence_tree_vertices[*it].first)
	  if(this->is_minimum(*it))
	    this->m_coalescence_tree[this->m_coalescence_tree_vertices[*it].second].is_saddle = true;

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

    template <class UnionFind, class GetBirthDate>
    std::pair<typename T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::FT, typename T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::FT>
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_persistence_interval_of_highest_incident_minimum_of(Vertex* saddle)
    {
      assert(this->m_coalescence_tree_vertices[saddle].first);

      const FT&  v_saddle = (*this->m_birth_date)(saddle, *this->m_graph);
      const FT&  v_min = (*this->m_birth_date)(*this->m_coalescence_tree[this->m_coalescence_tree_vertices[saddle].second].merged_minima.rbegin(), *this->m_graph);
      return std::make_pair(v_min, v_saddle);
    }

    template <class UnionFind, class GetBirthDate>
    void
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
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
	  this->m_coalescence_tree[this->m_coalescence_tree_vertices[it->second].second].is_saddle = false;
	  assert(this->m_coalescence_tree_vertices[it->second].first);
	}
    }

    template <class UnionFind, class GetBirthDate>
    void
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    decrease_persistence_threshold(const FT& threshold)
    {
      Persistence_to_saddles_iterator find = this->m_sorted_saddles.upper_bound(threshold);
      if(find != this->m_sorted_saddles.end())
	{
	  Coalescence_tree_vertex u = *this->m_coalescence_tree.children_begin(this->m_coalescence_tree_vertices[find->second].second);
	  Coalescence_tree_vertex v = *++this->m_coalescence_tree.children_begin(this->m_coalescence_tree_vertices[find->second].second);
	  this->m_union_find.rewind_before_union_sets(this->m_union_find[this->m_coalescence_tree[u].vertex],
						      this->m_union_find[this->m_coalescence_tree[v].vertex]);
      
	}

      //set the tag of unmerged saddles as not in a basin 
      Persistence_to_saddles_iterator begin = this->m_sorted_saddles.lower_bound(threshold);
      Persistence_to_saddles_iterator end   = this->m_sorted_saddles.upper_bound(this->m_persistence_threshold);
      for(Persistence_to_saddles_iterator it = begin; it != end; it++)
	this->m_coalescence_tree[this->m_coalescence_tree_vertices[it->second].second].is_saddle = true;
      
    }

    template <class UnionFind, class GetBirthDate>
    void
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    update_persistence_threshold(const FT& threshold)
    {
      if(this->m_persistence_threshold < threshold)
	this->increase_persistence_threshold(threshold);
      else if(this->m_persistence_threshold > threshold)
	this->decrease_persistence_threshold(threshold);
      this->m_persistence_threshold = threshold;
    }

    template <class UnionFind, class GetBirthDate>
    void
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    clear(void)
    { 
      if(this->m_is_lower_vertex != NULL)
	delete this->m_is_lower_vertex;
      this->m_is_lower_vertex = NULL;
      if(this->m_sorted_vertices != NULL)
	delete this->m_sorted_vertices;
      this->m_sorted_vertices = NULL;
      if(this->m_leaders_to_anchors != NULL)
	delete this->m_leaders_to_anchors;
      this->m_leaders_to_anchors = NULL;

      this->m_persistence_threshold = 0;
    
      this->m_union_find.clear();

      this->m_sorted_saddles.clear();

      this->m_coalescence_tree.clear();
      this->m_coalescence_tree_vertices.clear();
    }

    template <class UnionFind, class GetBirthDate>
    void
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    reset(void)
    { 
      if(this->m_sorted_vertices != NULL)
	delete this->m_sorted_vertices;
      this->m_sorted_vertices = new Vertices_set(*this->m_is_lower_vertex);
      if(this->m_leaders_to_anchors != NULL)
	delete this->m_leaders_to_anchors;
      this->m_leaders_to_anchors = new Leader_to_anchor_map(*this->m_is_lower_vertex);

      this->m_persistence_threshold = 0;
    
      this->m_union_find.clear();
      this->m_sorted_saddles.clear();
      this->m_coalescence_tree.clear();
      this->m_coalescence_tree_vertices.clear();
    }

    template <class UnionFind, class GetBirthDate>
    void
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    make_new_connected_component(Vertex* u)
    {
      this->m_union_find.make_set(u);
      this->m_sorted_vertices->insert(u);
      this->m_leaders_to_anchors.insert(std::make_pair(u, u));
    }

    template <class UnionFind, class GetBirthDate>
    typename T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::Vertex*
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_anchor_of_connected_component(Vertex* u)
    {
      Vertex* v = u;
      if(!u->is_valid_union_find_index())
	this->make_new_connected_component(u);
      else
	u = this->m_leaders_to_anchors[this->m_union_find.find_set(u)];

      return u;
    }

    template <class UnionFind, class GetBirthDate>
    void
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    merge_connected_components(Vertex* u, Vertex* v)
    {
      if(this->m_union_find.find_set(u) == this->m_union_find.find_set(v))
	continue;

      u = this->get_anchor_of_connected_component(u);
      v = this->get_anchor_of_connected_component(v);

      this->m_leaders_to_anchors.erase(this->m_union_find.find_set(u));
      this->m_leaders_to_anchors.erase(this->m_union_find.find_set(v));
      Vertex* w = this->m_union_find.union_sets(u, v);

      if((*this->m_is_lower_vertex)(u, v))
	this->m_leaders_to_anchors.insert(std::make_pair(w, u));
      else
	this->m_leaders_to_anchors.insert(std::make_pair(w, v));
    }
    
    template <class UnionFind, class GetBirthDate>
    bool
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    is_minimum(Vertex* u)
    {
      return this->get_minimum_of_connected_component(u) == u;
    }
    
    template <class UnionFind, class GetBirthDate>
    bool
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    is_minimum(Vertex* u, const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      bool b = this->is_minimum(u);
      this->update_persistence_threshold(t);
      return b;
    }

    template <class UnionFind, class GetBirthDate>
    bool
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    is_saddle(Vertex* u)const
    {
      return this->m_coalescence_tree_vertices[u].first && !this->m_coalescence_tree[this->m_coalescence_tree_vertices[u].second].is_saddle;
    }
    
    template <class UnionFind, class GetBirthDate>
    bool
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    is_saddle(Vertex* u, const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      bool b = this->is_saddle(u);
      this->update_persistence_threshold(t);
      return b;
    }
    
    template <class UnionFind, class GetBirthDate>
    bool
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    are_in_same_basin(Vertex* u, Vertex* v)
    {
      return this->m_union_find.find_set(this->m_union_find[u]) == this->m_union_find.find_set(this->m_union_find[v]);
    }
    
    template <class UnionFind, class GetBirthDate>
    bool
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    are_in_same_basin(Vertex* u, Vertex* v, const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      bool b = this->are_in_same_basin(u, v);
      this->update_persistence_threshold(t);
      return b;
    }

    template <class UnionFind, class GetBirthDate>
    unsigned
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_number_of_minima(void)const
    {
      return this->m_union_find.get_number_of_independent_sets();
    }

    template <class UnionFind, class GetBirthDate>
    unsigned
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_number_of_minima(const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      unsigned n = this->get_number_of_minima();
      this->update_persistence_threshold(t);
      return n;
    }

    template <class UnionFind, class GetBirthDate>
    unsigned
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_number_of_saddles(void)const
    {
      return std::distance(this->m_sorted_saddles.upper_bound(this->m_persistence_threshold),
			   this->m_sorted_saddles.end());
    }

    template <class UnionFind, class GetBirthDate>
    unsigned
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_number_of_saddles(const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      unsigned n = this->get_number_of_saddles();
      this->update_persistence_threshold(t);
      return n;
    }
    
    template <class UnionFind, class GetBirthDate>
    typename T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::Vertex
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_minimum_of_basin_of(Vertex* u)
    {
      return this->get_minimum_of_connected_component(u);
    }
    
    template <class UnionFind, class GetBirthDate>
    typename T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::Vertex
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_minimum_of_basin_of(Vertex* u, const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      Vertex* v = this->get_minimum_of_basin_of(u);
      this->update_persistence_threshold(t);
      return v;
    }

    template <class UnionFind, class GetBirthDate>
    unsigned
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_basin_size_of(Vertex* u)
    {
      Union_find_vertex* basin = this->m_union_find.find_set(this->m_union_find[u]);
      return this->m_union_find.get_size_of_independent_set(basin);
    }

    template <class UnionFind, class GetBirthDate>
    unsigned
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_basin_size_of(Vertex* u, const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      unsigned n = this->get_basin_size_of(u);
      this->update_persistence_threshold(t);
      return n;
    }

    template <class UnionFind, class GetBirthDate>
    std::pair<typename T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::FT, typename T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::FT>
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_persistence_interval_of_minimum_of(Vertex* u)
    {
      Vertex* min = this->get_minimum_of_basin_of(u);
    
      //find the saddle where this min merge will merge into another more persistent min 
      Coalescence_tree_vertex v = this->m_coalescence_tree_vertices[min].second;
      if(!this->m_coalescence_tree.is_maximal_element(v))
	do
	  {
	    v = *this->m_coalescence_tree.parents_begin(v);
	  }
	while(!this->m_coalescence_tree.is_maximal_element(v) &&
	      this->m_coalescence_tree[v].merged_minima.find(min) == this->m_coalescence_tree[v].merged_minima.end());

      Vertex* max = this->m_coalescence_tree[v].vertex;
      if(this->m_coalescence_tree[this->m_coalescence_tree_vertices[max].second].merged_minima.find(min) == 
	 this->m_coalescence_tree[this->m_coalescence_tree_vertices[max].second].merged_minima.end())
	if(std::numeric_limits<FT>::has_infinity)
	  return std::make_pair((*this->m_birth_date)(min, *this->m_graph), std::numeric_limits<FT>::infinity());
	else
	  return std::make_pair((*this->m_birth_date)(min, *this->m_graph), std::numeric_limits<FT>::max());
      else
	return std::make_pair((*this->m_birth_date)(min, *this->m_graph), (*this->m_birth_date, *this->m_graph)(max));

    }

    template <class UnionFind, class GetBirthDate>
    std::pair<typename T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::FT, typename T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::FT>
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_persistence_interval_of_minimum_of(Vertex* u, const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      std::pair<FT, FT> interval = this->get_persistence_interval_of_minimum_of(u);
      this->update_persistence_threshold(t);
      return interval;
    }

    template <class UnionFind, class GetBirthDate>
    typename T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::FT
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_persistence_of_minimum_of(Vertex* u)
    {
      std::pair<FT, FT> p = this->get_persistence_interval_of_minimum_of(u);
      if(!std::numeric_limits<FT>::has_infinity && p.second == std::numeric_limits<FT>::max())
	return p.second;
      else
	return p.second - p.first;
    }

    template <class UnionFind, class GetBirthDate>
    typename T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::FT
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_persistence_of_minimum_of(Vertex* u, const FT& threshold)
    {
      FT t = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      FT p = this->get_persistence_of_minimum_of(u);
      this->update_persistence_threshold(t);
      return p;
    }

    template <class UnionFind, class GetBirthDate>
    const typename T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::FT&
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_persistence_threshold(void)const
    {
      return this->m_persistence_threshold;
    }

    template <class UnionFind, class GetBirthDate>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_critical_thresholds(OutputIterator out)const
    {
      for(Persistence_to_saddles_iterator it = this->m_sorted_saddles.begin(); it != this->m_sorted_saddles.end(); it = this->m_sorted_saddles.upper_bound(it->first))
	{
	  *out = it->first;
	  out++;
	}
      return out;
    }
    
    template <class UnionFind, class GetBirthDate>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_minima(OutputIterator out)
    {
      for(Leaders_iterator it = this->m_union_find.leaders_begin(); it != this->m_union_find.leaders_end(); it++)
	{
	  *out = this->get_minimum_of_connected_component((*it)->get_union_find_index());
	  out++;
	}
      return out;
    }

    template <class UnionFind, class GetBirthDate>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_minima(OutputIterator out, const FT& threshold)
    {
      FT p = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      out = this->get_minima(out);
      this->update_persistence_threshold(p);
      return out;
    }


    template <class UnionFind, class GetBirthDate>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_saddles(OutputIterator out)
    {
      for(Persistence_to_saddles_iterator it = this->m_sorted_saddles.upper_bound(this->m_persistence_threshold); it != this->m_sorted_saddles.end(); it++)
	{
	  *out = it->second;
	  out++;
	}
      return out;
    }

    template <class UnionFind, class GetBirthDate>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_saddles(OutputIterator out, const FT& threshold)
    {
      FT p = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      out = this->get_saddles(out);
      this->update_persistence_threshold(p);
      return out;
    }

    template <class UnionFind, class GetBirthDate>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_incident_minima_of(Vertex* saddle, OutputIterator out)
    {
      Coalescence_tree_vertex u = this->m_coalescence_tree_vertices[saddle].second;
      for(Coalescence_tree_children_iterator 
	    it = this->m_coalescence_tree.children_begin(u);
	  it != this->m_coalescence_tree.children_end(u); it++)
	{
	  *out = this->get_minimum_of_connected_component(this->m_coalescence_tree[*it].vertex);
	  out++;
	}
      return out;
    }

    template <class UnionFind, class GetBirthDate>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_incident_minima_of(Vertex* saddle, OutputIterator out, const FT& threshold)
    {
      FT p = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      out = this->get_incident_minima_of(saddle, out);
      this->update_persistence_threshold(p);
      return out;
    }

    template <class UnionFind, class GetBirthDate>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_basin_of(Vertex* u, OutputIterator out)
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

    template <class UnionFind, class GetBirthDate>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_basin_of(Vertex* u, OutputIterator out, const FT& threshold)
    {
      FT p = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      out = this->get_basin_of(u, out);
      this->update_persistence_threshold(p);
      return out;
    }

    template <class UnionFind, class GetBirthDate>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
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

    template <class UnionFind, class GetBirthDate>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    get_finite_persistence_intervals(OutputIterator out, const FT& threshold)
    {
      FT p = this->get_persistence_threshold();
      this->update_persistence_threshold(threshold);
      out = this->get_finite_persistence_intervals(out);
      this->update_persistence_threshold(p);
      return out;
    }

  }//end namespace GT

}//end namespace SBL

#endif
