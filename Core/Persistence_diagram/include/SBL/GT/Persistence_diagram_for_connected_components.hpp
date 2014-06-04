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

#ifndef _STL_LIMITS_
#define _STL_LIMITS_
#include <limits>
#endif

namespace SBL
{

  namespace GT
  {

    //List of classes
    template <class GetBirthDate, class UnionFind>
    class T_Persistence_diagram_for_connected_components;

    /**
       \addPackageComponent{Persistence_diagram,  T_Persistence_diagram_for_connected_components,

       Persistence diagram based on Union-Find operations.,

       \tparam UnionFind Union-Find engine that could be any of the engines defined in the package \refPackage{Union_find}

       \tparam GetBirthDate Access to the birth date of a singleton (default is the order of insertion)
       }
    */
    template <class GetBirthDate, class UnionFind = SBL::CADS::Union_find_default>
    class T_Persistence_diagram_for_connected_components
    {

      // Types

    public:

      typedef T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>  Self;

      typedef typename GetBirthDate::FT                                                FT;

      typedef typename UnionFind::Vertex                                               Vertex;

    private:

      typedef typename UnionFind::Leaders_iterator                                     Leaders_iterator;
 
      typedef typename UnionFind::Independent_set_iterator                             Independent_set_iterator;

      typedef typename Vertex::UF_index_type                                           UF_index_type;

      typedef std::map<UF_index_type, UF_index_type>                                   Leader_to_anchor_map;

      typedef typename std::map<UF_index_type, std::pair<FT, UF_index_type> >          Vertices_to_date_map;
    
      //! \name Attributes
      //! @{  

    private: 

      UnionFind                      m_union_find; 

      const GetBirthDate*            m_birth_date;

      bool                           m_is_internal_birth_date;

      Leader_to_anchor_map           m_leaders_to_anchors;

      Vertices_to_date_map           m_vertices_to_death;
    
      //! @}
      //! \name Constructors
      //! @{  

    public:  
  
      inline T_Persistence_diagram_for_connected_components(void);
  
      inline T_Persistence_diagram_for_connected_components(const GetBirthDate& birth_date);
  
      inline ~T_Persistence_diagram_for_connected_components(void);
        
      //! @}
      //! \name Modifying the Union-Find Structure.
      //! @{  

    public: 

      inline void clear(void);

      template <class T>
      inline Vertex* make_new_connected_component(T& u);

      //merge the c.cs of u and v in the Union-Find structure.
      template <class T>
      inline void merge_connected_components(T& u, T& v, const FT& merge_date);
    
      //! @}
      //! \name Queries
      //! @{  

    public: 
    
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
      inline std::pair<FT, FT> get_persistence_interval(T& u);

      template <class T>
      inline FT get_persistence(T& u);
        
      //! @}
      //! \name Accessors on data
      //! @{  

    public: 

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

    template <class GetBirthDate, class UnionFind>
    T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::
    T_Persistence_diagram_for_connected_components(void)
      : m_birth_date(new GetBirthDate()),
	m_is_internal_birth_date(true),
	m_leaders_to_anchors(),
	m_vertices_to_death()
    {
      
    }

    template <class GetBirthDate, class UnionFind>
    T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::
    T_Persistence_diagram_for_connected_components(const GetBirthDate& birth_date)
      : m_birth_date(&birth_date),
	m_is_internal_birth_date(false),
	m_leaders_to_anchors(),
	m_vertices_to_death()
    {
    }

    template <class GetBirthDate, class UnionFind>
    T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::
    ~T_Persistence_diagram_for_connected_components(void)
    {
      this->clear();
      if(this->m_is_internal_birth_date)
	delete this->m_birth_date;
      this->m_birth_date = NULL;
    }

    template <class GetBirthDate, class UnionFind>
    void
    T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::
    clear(void)
    { 
      this->m_leaders_to_anchors.clear();
      this->m_union_find.clear();
      this->m_vertices_to_death.clear();
    }

    template <class GetBirthDate, class UnionFind>
    template <class T>
    typename T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::Vertex*
    T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::
    make_new_connected_component(T& u)
    {
      Vertex* v_u = this->m_union_find.make_set(u);
      this->m_leaders_to_anchors.insert(std::make_pair(v_u->get_union_find_index(), v_u->get_union_find_index()));
      return v_u;
    }

    template <class GetBirthDate, class UnionFind>
    template <class T>
    void
    T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::
    merge_connected_components(T& u, T& v, const FT& merge_date)
    {
      Vertex* v_u = this->m_union_find.find_vertex(u);
      if(v_u == NULL)
	v_u = this->make_new_connected_component(u);
	
      Vertex* v_v = this->m_union_find.find_vertex(v);
      if(v_v == NULL)
	v_v = this->make_new_connected_component(v);

      assert(v_u != NULL && v_v != NULL);

      if(this->m_union_find.find_set(v_u) == this->m_union_find.find_set(v_v))
	return;
	
      Vertex* u_anchor = this->get_anchor_of_connected_component(v_u);
      Vertex* v_anchor = this->get_anchor_of_connected_component(v_v);
      assert(u_anchor != NULL && v_anchor != NULL);

      if((*this->m_birth_date)(v_anchor) < (*this->m_birth_date)(u_anchor))
	{
	  std::swap(v_u, v_v);
	  std::swap(u_anchor, v_anchor);
	}

      this->m_leaders_to_anchors.erase(this->m_union_find.find_set(v_u)->get_union_find_index());
      this->m_leaders_to_anchors.erase(this->m_union_find.find_set(v_v)->get_union_find_index());
      Vertex* v_w = this->m_union_find.union_sets(v_u, v_v);
      this->m_leaders_to_anchors.insert(std::make_pair(v_w->get_union_find_index(), u_anchor->get_union_find_index()));

      this->m_vertices_to_death.insert(std::make_pair(v_anchor->get_union_find_index(), std::make_pair(merge_date, u_anchor->get_union_find_index())));
    }
    
    template <class GetBirthDate, class UnionFind>
    template <class T>
    bool
    T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::
    is_anchor(T& u)
    {
      Vertex* v_u = this->m_union_find.find_vertex(u);
      return this->get_anchor_of_connected_component(v_u) == v_u;
    }
    
    template <class GetBirthDate, class UnionFind>
    template <class T>
    bool
    T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::
    are_in_same_connected_component(T& u, T& v)
    {
      return this->m_union_find.find_set(u) == this->m_union_find.find_set(v);
    }

    template <class GetBirthDate, class UnionFind>
    unsigned
    T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::
    get_number_of_anchors(void)const
    {
      return this->m_union_find.get_number_of_independent_sets();
    }

    template <class GetBirthDate, class UnionFind>
    template <class T>
    typename T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::Vertex*
    T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::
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

    template <class GetBirthDate, class UnionFind>
    template <class T>
    unsigned
    T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::
    get_connected_component_size(T& u)
    {
      Vertex* v_u = this->m_union_find.find_set(u);
      return this->m_union_find.get_size_of_independent_set(v_u);
    }

    template <class GetBirthDate, class UnionFind>
    template <class T>
    std::pair<typename T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::FT, typename T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::FT>
    T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::
    get_persistence_interval(T& u)
    {
      Vertex* v_u = this->m_union_find.find_vertex(u);
      typename Vertices_to_date_map::iterator find = this->m_vertices_to_death.find(v_u->get_union_find_index());
      assert(v_u != NULL);
      if(find != this->m_vertices_to_death.end())
	return std::make_pair((*this->m_birth_date)(v_u), find->second.first);
      else if(std::numeric_limits<FT>::has_infinity)
	return  std::make_pair((*this->m_birth_date)(v_u), std::numeric_limits<FT>::infinity());
      else
	return  std::make_pair((*this->m_birth_date)(v_u), std::numeric_limits<FT>::max());
    }

    template <class GetBirthDate, class UnionFind>
    template <class T>
    typename T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::FT
    T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::
    get_persistence(T& u)
    {
      std::pair<FT, FT> p = this->get_persistence_interval(u);
      if(!std::numeric_limits<FT>::has_infinity && p.second == std::numeric_limits<FT>::max())
	return p.second;
      else
	return p.second - p.first;
    }
    
    template <class GetBirthDate, class UnionFind>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::
    get_persistent_anchors(OutputIterator out)
    {
      for(Leaders_iterator it = this->m_union_find.leaders_begin(); it != this->m_union_find.leaders_end(); it++)
	{
	  *out = this->get_anchor_of_connected_component(*it);
	  out++;
	}
      return out;
    }

    template <class GetBirthDate, class UnionFind>
    template <class T, class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::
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

    template <class GetBirthDate, class UnionFind>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<GetBirthDate, UnionFind>::
    get_finite_persistence_intervals(OutputIterator out)
    {
      std::multimap<FT, FT> persistence_intervals;
      for(typename Vertices_to_date_map::iterator it = this->m_vertices_to_death.begin();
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
