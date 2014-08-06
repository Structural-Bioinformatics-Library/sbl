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

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _STL_LIMITS_
#define _STL_LIMITS_
#include <limits>
#endif

namespace SBL
{

  namespace GT
  {

    //List of classes
    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    class T_Persistence_diagram_for_connected_components;

    /**
       \addPackageComponent{Persistence_diagram,  T_Persistence_diagram_for_connected_components,

       Persistence diagram based on Union-Find operations.,

       \tparam UnionFind Union-Find engine that could be any of the engines defined in the package \refPackage{Union_find}
       }
    */
    template <class DateType, bool IsIncreasingOrder = true, class UnionFind = SBL::CADS::Union_find_default>
    class T_Persistence_diagram_for_connected_components
    {

      // Types

    public:

      typedef T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>      Self;

      typedef typename UnionFind::Vertex                                               Vertex;

      typedef DateType                                                                 Date_type;

      typedef DateType                                                                 FT;

      typedef boost::adjacency_list<boost::listS, boost::listS, boost::bidirectionalS, 
				    boost::property<boost::vertex_index_t, int, FT>,
				    boost::property<boost::edge_weight_t, FT> >        Disconnectivity_tree;

    private:

      typedef boost::graph_traits<Disconnectivity_tree>                                Disconnectivity_tree_traits;

      typedef typename Disconnectivity_tree_traits::vertex_descriptor                  Disconnectivity_vertex;

      typedef typename Disconnectivity_tree_traits::edge_descriptor                  Disconnectivity_edge;

      typedef std::vector<Disconnectivity_vertex>                                      Union_find_to_disconnectivity_vertex_map;

      typedef typename UnionFind::Leaders_iterator                                     Leaders_iterator;
 
      typedef typename UnionFind::Independent_set_iterator                             Independent_set_iterator;

      typedef typename Vertex::UF_index_type                                           UF_index_type;

      typedef std::map<UF_index_type, UF_index_type>                                   Leader_to_anchor_map;

      typedef std::vector<DateType>                                                    Vertices_to_birth_date_map;
 
      typedef typename std::map<UF_index_type, std::pair<DateType, UF_index_type> >    Vertices_to_death_date_map;
    
      //! \name Attributes
      //! @{  

    private: 

      UnionFind                      m_union_find; 

      Disconnectivity_tree           m_tree;

      Union_find_to_disconnectivity_vertex_map m_leaders_to_tree_vertices;

      Leader_to_anchor_map           m_leaders_to_anchors;

      Vertices_to_birth_date_map     m_vertices_to_birth;

      Vertices_to_death_date_map     m_vertices_to_death;

      std::vector<UF_index_type>     m_basin_map;
    
      //! @}
      //! \name Constructors
      //! @{  

    public:  
  
      inline T_Persistence_diagram_for_connected_components(void);
        
      //! @}
      //! \name Modifying the Union-Find Structure.
      //! @{  

    public: 

      inline void clear(void);

      template <class T>
      inline Vertex* make_new_connected_component(T& u, const DateType& birth_date);

      //merge the c.cs of u and v in the Union-Find structure.
      template <class T>
      inline Vertex* merge_connected_components(T& u, T& v, const DateType& merge_date);

      inline void simplify(const DateType& threshold);
    
      //! @}
      //! \name Queries for basins
      //! @{  

    public: 

      template <class T>
      inline bool is_basin(T& u);

      template <class T>
      inline bool are_in_same_basin(T& u, T& v);

      inline unsigned get_number_of_basins(void)const;

      template <class T>
      inline Vertex* get_bottom_of_basin(T& u);

      template <class T>
      inline unsigned get_basin_size(T& u);

      template <class OutputIterator>
      inline OutputIterator get_persistent_basins(OutputIterator out);

      template <class T, class OutputIterator>
      inline OutputIterator get_basin(T& u, OutputIterator out);
    
      //! @}
      //! \name Queries
      //! @{  

    public: 

      template <class T>
      inline bool is_existing(T& u);
    
      //Do the same job, but for the current threshold
      template <class T>
      inline bool is_anchor(T& u);
    
      //Do the same job, but for the current threshold
      template <class T>
      inline bool are_in_same_connected_component(T& u, T& v);

      //Return the number of anchors for the current threshold
      inline unsigned get_number_of_anchors(void)const;
    
      //Return the minimum of the basin containing u for the current
      //threshold.
      template <class T>
      inline Vertex* get_anchor_of_connected_component(T& u);
        
      //Return the number of vertices in the basin containing u for the
      //current threshold.
      template <class T>
      inline unsigned get_connected_component_size(T& u);

      //return the persistence of the minimum where u flows
      template <class T>
      inline std::pair<DateType, DateType> get_persistence_interval(T& u);

      template <class T>
      inline DateType get_persistence(T& u);
        
      //! @}
      //! \name Accessors on data
      //! @{  

    public: 

      inline const Disconnectivity_tree& get_disconnectivity_tree(void)const;

      template <class OutputIterator>
      inline OutputIterator get_persistent_anchors(OutputIterator out);
    
      //u is not a saddle
      template <class T, class OutputIterator>
      inline OutputIterator get_connected_component(T& u, OutputIterator out);

      //better to return intervals of remaining minima
      template <class OutputIterator>
      inline OutputIterator get_finite_persistence_intervals(OutputIterator out);

      //! @}      

    };//end class T_Persistence_diagram_for_connected_components

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    T_Persistence_diagram_for_connected_components(void)
      :	m_leaders_to_anchors(),
	m_vertices_to_death(),
	m_vertices_to_birth()
    {
      
    }

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    void
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    clear(void)
    { 
      this->m_tree.clear();
      this->m_leaders_to_tree_vertices.clear();
      this->m_leaders_to_anchors.clear();
      this->m_union_find.clear();
      this->m_vertices_to_death.clear();
      this->m_vertices_to_birth.clear();
    }

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class T>
    typename T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::Vertex*
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    make_new_connected_component(T& u, const DateType& birth_date)
    {
      Vertex* v_u = this->m_union_find.make_set(u);
      this->m_leaders_to_anchors.insert(std::make_pair(v_u->get_union_find_index(), v_u->get_union_find_index()));
      this->m_vertices_to_birth.push_back(birth_date);

      Disconnectivity_vertex d_u = boost::add_vertex(this->m_tree);
      this->m_tree[d_u] = birth_date;
      boost::put(boost::vertex_index, this->m_tree, d_u, v_u->get_union_find_index());
      this->m_leaders_to_tree_vertices.push_back(d_u);


      this->m_basin_map.push_back(v_u->get_union_find_index());

      return v_u;
    }

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class T>
    typename T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::Vertex*
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    merge_connected_components(T& u, T& v, const DateType& merge_date)
    {
      assert(this->m_union_find.find_vertex(u) != NULL && this->m_union_find.find_vertex(v) != NULL);

      Vertex* v_u = this->m_union_find.find_vertex(u);	
      Vertex* v_v = this->m_union_find.find_vertex(v);


      if(this->m_union_find.find_set(v_u) == this->m_union_find.find_set(v_v))
	{
	  // UF_index_type i_anchor = this->get_anchor_of_connected_component(v_u)->get_union_find_index();
	  // if(this->m_vertices_to_death.find(i_anchor) == this->m_vertices_to_death.end())
	  //   i_anchor = this->get_anchor_of_connected_component(v_v)->get_union_find_index();
	  // assert(this->m_vertices_to_death.find(i_anchor) != this->m_vertices_to_death.end());

	  // DateType date = this->m_vertices_to_death[i_anchor].first;

	  // assert(date == merge_date || (date < merge_date) == IsIncreasingOrder);
	  return this->get_anchor_of_connected_component(v_u);
	}
	
      Vertex* u_anchor = this->get_anchor_of_connected_component(v_u);
      Vertex* v_anchor = this->get_anchor_of_connected_component(v_v);
      assert(u_anchor != NULL && v_anchor != NULL);

      if((this->m_vertices_to_birth[v_anchor->get_union_find_index()] < this->m_vertices_to_birth[u_anchor->get_union_find_index()]) == IsIncreasingOrder)
	{
	  std::swap(v_u, v_v);
	  std::swap(u_anchor, v_anchor);
	}

      this->m_leaders_to_anchors.erase(this->m_union_find.find_set(v_u)->get_union_find_index());
      this->m_leaders_to_anchors.erase(this->m_union_find.find_set(v_v)->get_union_find_index());
      Vertex* v_w = this->m_union_find.union_sets(v_u, v_v);
      this->m_leaders_to_anchors.insert(std::make_pair(v_w->get_union_find_index(), u_anchor->get_union_find_index()));

      this->m_vertices_to_death.insert(std::make_pair(v_anchor->get_union_find_index(), std::make_pair(merge_date, u_anchor->get_union_find_index())));

      Disconnectivity_vertex d_u = this->m_leaders_to_tree_vertices[u_anchor->get_union_find_index()];
      Disconnectivity_vertex d_v = this->m_leaders_to_tree_vertices[v_anchor->get_union_find_index()];
      assert(boost::in_degree(d_v, this->m_tree) == 0);
      assert(boost::in_degree(d_u, this->m_tree) == 0);

      Disconnectivity_vertex d_w = boost::add_vertex(this->m_tree);
      this->m_tree[d_w] = merge_date;
      boost::put(boost::vertex_index, this->m_tree, d_w, -boost::num_vertices(this->m_tree));
      Disconnectivity_edge e = boost::add_edge(d_w, d_u, this->m_tree).first;
      boost::put(boost::edge_weight, this->m_tree, e, merge_date);
      e = boost::add_edge(d_w, d_v, this->m_tree).first;
      boost::put(boost::edge_weight, this->m_tree, e, merge_date);

      this->m_leaders_to_tree_vertices[u_anchor->get_union_find_index()] = d_w;
      this->m_leaders_to_tree_vertices[v_anchor->get_union_find_index()] = d_w;

      
      return v_u;
    }

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    void
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    simplify(const DateType& threshold)
    {
      bool find_simplification = true;
      while(find_simplification)
	{

	  find_simplification = false;
	  for(typename Disconnectivity_tree_traits::edge_iterator it = boost::edges(this->m_tree).first; it != boost::edges(this->m_tree).second && !find_simplification; it++)
	    {
	      Disconnectivity_vertex u = boost::source(*it, this->m_tree);
	      Disconnectivity_vertex v = boost::target(*it, this->m_tree);
	      if(boost::get(boost::vertex_index, this->m_tree, u) >= 0 ||
		 boost::get(boost::vertex_index, this->m_tree, v) < 0)
		continue;
	      
	      DateType persistence;
	      if(this->m_tree[u] > this->m_tree[v])
		persistence = this->m_tree[u] - this->m_tree[v];
	      else
		persistence = this->m_tree[v] - this->m_tree[u];
	      
	      if(persistence > threshold)
		continue;
	      
	      find_simplification = true;
	      
	      assert(boost::in_degree(u, this->m_tree) <= 1);
	      assert(boost::out_degree(u, this->m_tree) >= 2);
	      
	      if(boost::in_degree(u, this->m_tree) == 1)
		{
		  Disconnectivity_vertex s = boost::source(*boost::in_edges(u, this->m_tree).first, this->m_tree);

		  for(typename Disconnectivity_tree_traits::adjacency_iterator
			jt = boost::adjacent_vertices(u, this->m_tree).first; jt != boost::adjacent_vertices(u, this->m_tree).second; jt++)
		    {		  
		      Disconnectivity_edge e = boost::add_edge(s, *jt, this->m_tree).first;
		      boost::put(boost::edge_weight, this->m_tree, e, this->m_tree[s]);
		    }
		}


	      this->m_basin_map[boost::get(boost::vertex_index, this->m_tree, v)] = boost::get(boost::vertex_index, this->m_tree, v);

	      
	      //removing the not persistent saddle
	      boost::clear_vertex(u, this->m_tree);
	      boost::remove_vertex(u, this->m_tree);

	      //removing the not persistent minimum
	      boost::clear_vertex(v, this->m_tree);
	      boost::remove_vertex(v, this->m_tree);
	    }
	}
    }
    
    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class T>
    bool
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    is_basin(T& u)
    {
      Vertex* v_u = this->m_union_find.find_vertex(u);
      return this->m_basin_map[v_u->get_union_find_index()] == v_u->get_union_find_index();
    }
    
    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class T>
    bool
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    are_in_same_basin(T& u, T& v)
    {
      Vertex* v_u = this->m_union_find.find_vertex(u);
      Vertex* v_v = this->m_union_find.find_vertex(v);
      return this->m_basin_map[v_u->get_union_find_index()] == this->m_basin_map[v_v->get_union_find_index()];
    }

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    unsigned
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    get_number_of_basins(void)const
    {
      std::vector<UF_index_type> basins(this->m_basin_map.begin(), this->m_basin_map.end());
      std::sort(basins.begin(), basins.end());
      std::unique(basins.begin(), basins.end());
      return basins.size();
    }

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class T>
    typename T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::Vertex*
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    get_bottom_of_basin(T& u)
    {
      Vertex* v_u = this->m_union_find.find_set(u); 
      if(v_u == NULL)
	return NULL;
      else
	return this->m_union_find[this->m_basin_map[v_u->get_union_find_index()] ];
    }

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class T>
    unsigned
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    get_basin_size(T& u)
    {
      Vertex* v_u = this->m_union_find.find_set(u); 
      UF_index_type basin = this->m_basin_map[v_u->get_union_find_index()];
      return std::count(this->m_basin_map.begin(), this->m_basin_map.end(), basin);
    }
    
    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    get_persistent_basins(OutputIterator out)
    {
      for(unsigned i = 0; i < this->m_basin_map.size(); i++)
	if(this->m_basin_map[i] == i)
	  *out = this->m_union_find[i];
      return out;
    }

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class T, class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    get_basin(T& u, OutputIterator out)
    {
      Vertex* v_u = this->m_union_find.find_set(u); 
      UF_index_type basin = this->m_basin_map[v_u->get_union_find_index()];
      for(unsigned i = 0; i < this->m_basin_map.size(); i++)
	if(this->m_basin_map[i] == basin)
	  *out = this->m_union_find[i];
      return out;
    }

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class T>
    bool
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    is_existing(T& u)
    {
      return this->m_union_find.find_vertex(u) != NULL;
    }
    
    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class T>
    bool
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    is_anchor(T& u)
    {
      Vertex* v_u = this->m_union_find.find_vertex(u);
      return this->get_anchor_of_connected_component(v_u) == v_u;
    }
    
    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class T>
    bool
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    are_in_same_connected_component(T& u, T& v)
    {
      return this->m_union_find.find_set(u) == this->m_union_find.find_set(v);
    }

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    unsigned
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    get_number_of_anchors(void)const
    {
      return this->m_union_find.get_number_of_independent_sets();
    }

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class T>
    typename T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::Vertex*
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    get_anchor_of_connected_component(T& u)
    {
      Vertex* v_u = this->m_union_find.find_set(u); 
      if(v_u == NULL)
	{
	  return NULL;
	}
      else
	return this->m_union_find[this->m_leaders_to_anchors[this->m_union_find.find_set(v_u)->get_union_find_index()]];

    }

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class T>
    unsigned
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    get_connected_component_size(T& u)
    {
      Vertex* v_u = this->m_union_find.find_set(u);
      return this->m_union_find.get_size_of_independent_set(v_u);
    }

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class T>
    std::pair<DateType, DateType>
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    get_persistence_interval(T& u)
    {
      Vertex* v_u = this->m_union_find.find_vertex(u);
      typename Vertices_to_death_date_map::iterator find = this->m_vertices_to_death.find(v_u->get_union_find_index());
      assert(v_u != NULL);
      if(find != this->m_vertices_to_death.end())
	return std::make_pair(this->m_vertices_to_birth[v_u->get_union_find_index()], find->second.first);
      else if(IsIncreasingOrder)
	return  std::make_pair(this->m_vertices_to_birth[v_u->get_union_find_index()], std::numeric_limits<DateType>::max());
      else
	return  std::make_pair(this->m_vertices_to_birth[v_u->get_union_find_index()], std::numeric_limits<DateType>::min());
    }

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class T>
    DateType
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    get_persistence(T& u)
    {
      std::pair<DateType, DateType> p = this->get_persistence_interval(u);
      if((IsIncreasingOrder && p.second == std::numeric_limits<DateType>::max()) ||
	 (!IsIncreasingOrder && p.second == std::numeric_limits<DateType>::min()))
	return p.second;
      else
	return p.second - p.first;
    }
    
    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    const typename T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::Disconnectivity_tree&
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    get_disconnectivity_tree(void)const
    {
      return this->m_tree;
    }
    
    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    get_persistent_anchors(OutputIterator out)
    {
      for(Leaders_iterator it = this->m_union_find.leaders_begin(); it != this->m_union_find.leaders_end(); it++)
	{
	  *out = this->get_anchor_of_connected_component(*it);
	  out++;
	}
      return out;
    }

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class T, class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    get_connected_component(T& u, OutputIterator out)
    {
      Vertex* v_u = this->m_union_find.find_set(u);
      for(Independent_set_iterator it = this->m_union_find.independent_set_begin(v_u); 
	  it != this->m_union_find.independent_set_end(v_u); it++)
	{
	  *out = *it;
	  out++;
	}
      return out;
    }

    template <class DateType, bool IsIncreasingOrder, class UnionFind>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<DateType, IsIncreasingOrder, UnionFind>::
    get_finite_persistence_intervals(OutputIterator out)
    {
      std::multimap<DateType, DateType> persistence_intervals;
      for(typename Vertices_to_death_date_map::iterator it = this->m_vertices_to_death.begin();
	  it != this->m_vertices_to_death.end(); it++)
	{
	  Vertex* v_u = this->m_union_find[(*it).first];
	  *out = this->get_persistence_interval(v_u);
	  out++;
	}
      return out;
    }

  }//end namespace GT

}//end namespace SBL

#endif
