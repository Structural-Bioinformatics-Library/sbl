#ifndef _SBL_CSB_TRANSITION_GRAPH_TRAITS_STANDARD_HPP_
#define _SBL_CSB_TRANSITION_GRAPH_TRAITS_STANDARD_HPP_

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#define _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#include <boost/iterator/filter_iterator.hpp>
#endif

namespace SBL
{

  namespace CSB
  {
   

    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>  class T_Transition_graph_traits_standard;

<<<<<<< HEAD
/**
   \sbl_add_package_main_class{SBL::CSB::Transition_graph_traits, T_Transition_graph_traits_standard, TG representation with explicit storage of the saddles as vertices of the TG,
   
   \details A std TG traits means that minima and saddles are explicitely represented as vertices of the graph so
   that each transition state yields two edges to the connected minina.
   
   \tparam SampleRep
   \tparam  SampleWeight
   \tparam VertexContainer
   \tparam EdgeContainer
}
*/
=======
    //! Standard means that the vertices are the minima and transitions, and the edges link minima to transitions    
    //! Note that all methods are static -- no member data
>>>>>>> origin/develop
    template <class SampleRep, class SampleWeight, class VertexContainer = boost::vecS, class EdgeContainer = boost::vecS>
    class T_Transition_graph_traits_standard
    {
    public:

      typedef SampleRep       Sample_rep;
      typedef SampleWeight    Sample_weight;
      typedef VertexContainer Vertex_container;
      typedef EdgeContainer   Edge_container;
      typedef T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>            Self;

      enum Sample_type
	{
	  MINIMUM_TYPE,
	  TRANSITION_TYPE
	};

      struct Vertex_property_base
	{
	  bool is_sample;
	  Sample_type type;
	  SampleWeight weight;
	  friend class access;
	  template <class Archive>
	  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
	  {
	    ar & boost::serialization::make_nvp("is_sample", is_sample);
	    ar & boost::serialization::make_nvp("type", type);
	    ar & boost::serialization::make_nvp("weight", weight);
	  }
	};

      typedef boost::property<boost::vertex_name_t, Vertex_property_base, SampleRep> Vertex_property;
      typedef boost::adjacency_list<EdgeContainer, VertexContainer, boost::undirectedS, Vertex_property>   Graph;
      typedef boost::graph_traits<Graph>                                                             Graph_traits;
      typedef typename Graph_traits::vertex_descriptor                                               Vertex;
      typedef typename Graph_traits::vertex_descriptor                                               Minimum;
      typedef typename Graph_traits::vertex_descriptor                                               Transition_state;

      struct Is_minimum;
      struct Is_transition_state;

      typedef typename Graph_traits::vertex_iterator                                                 Minima_iterator_base;
      typedef boost::filter_iterator<Is_minimum, Minima_iterator_base>                               Minima_iterator;
      typedef typename Graph_traits::vertex_iterator                                                 Transition_states_iterator_base;
      typedef boost::filter_iterator<Is_transition_state, Transition_states_iterator_base>           Transition_states_iterator;
      typedef typename Graph_traits::adjacency_iterator                                              Incident_transition_states_iterator;

      static inline Minimum add_minimum(Graph& G);
      static inline Minimum add_minimum(SampleRep& sample, Graph& G);
      static inline bool remove_minimum(Minimum u, Graph& G);
      static inline unsigned num_minima(Graph& G);

      static inline std::pair<Transition_state, bool> add_transition_state(Minimum u, Minimum v, Graph& G);
      static inline std::pair<Transition_state, bool> add_transition_state(Minimum u, Minimum v, SampleRep& sample, Graph& G);
<<<<<<< HEAD
=======

      static inline unsigned num_minima(Graph& G);
      static inline unsigned num_transition_states(Graph& G);

      static inline bool remove_minimum(Minimum u, Graph& G);
>>>>>>> origin/develop
      static inline bool remove_transition_state(Transition_state t, Graph& G);
      static inline unsigned num_transition_states(Graph& G);

      static inline const SampleWeight& get_weight(Graph& G, Minimum u);
      static inline void set_weight(Graph& G, Minimum u, const SampleWeight& w);

      static inline bool has_sample(Graph& G, Vertex u);
      static inline SampleRep& get_sample(Graph& G, Vertex u);

      static inline std::pair<Minimum, Minimum> minima(Transition_state t, Graph& G);
      static inline std::pair<Minima_iterator, Minima_iterator> minima(Graph& G);

      static inline std::pair<Transition_states_iterator, Transition_states_iterator> transition_states(Graph& G);
      static inline std::pair<Incident_transition_states_iterator, Incident_transition_states_iterator> transition_states(Minimum u, Graph& G);

      static inline bool is_minimum(Vertex u, Graph& G);
    };//end class T_Transition_graph_traits_standard

    //Implementation

    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    struct T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
      Is_minimum
    {

    private:
      
      Graph* m_G;

    public:

      inline Is_minimum(Graph& G) : m_G(&G) {}

      inline bool operator()(Minimum u)const {return boost::get(boost::vertex_name, *this->m_G, u).type == MINIMUM_TYPE;}
      
    };//end struct Is_minimum

    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    struct T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
      Is_transition_state
    {

    private:
      
      Graph* m_G;

    public:

      inline Is_transition_state(Graph& G) : m_G(&G) {}

      inline bool operator()(Minimum u)const {return boost::get(boost::vertex_name, *this->m_G, u).type == TRANSITION_TYPE;}
      
    };//end struct Is_transition_state
    
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    typename T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minimum
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    add_minimum(Graph& G)
    {
      Minimum u = boost::add_vertex(G);
      Vertex_property_base vpb;
      vpb.is_sample = false;
      vpb.type =  MINIMUM_TYPE;
      vpb.weight = 0;
      boost::put(boost::vertex_name, G, u, vpb);
      return u;
    }
    
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    typename T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minimum
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    add_minimum(SampleRep& sample, Graph& G)
    {
      Minimum u = boost::add_vertex(G);
      Vertex_property_base vpb;
      vpb.is_sample = true;
      vpb.type =  MINIMUM_TYPE;
      vpb.weight = 0;
      boost::put(boost::vertex_name, G, u, vpb);
      G[u] = sample;
      return u;
    }
    
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Transition_state, bool>
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    add_transition_state(Minimum u, Minimum v, Graph& G)
    {
      assert(boost::get(boost::vertex_name, G, u).type == MINIMUM_TYPE && boost::get(boost::vertex_name, G, v).type == MINIMUM_TYPE);
      if(boost::get(boost::vertex_name, G, u).type != MINIMUM_TYPE || boost::get(boost::vertex_name, G, v).type != MINIMUM_TYPE)
	return std::make_pair(Transition_state(), false);

      Transition_state t = boost::add_vertex(G);
      Vertex_property_base vpb;
      vpb.is_sample = false;
      vpb.type =  TRANSITION_TYPE;
      vpb.weight = 0;
      boost::put(boost::vertex_name, G, t, vpb);
      bool b1 = boost::add_edge(u, t, G).second;
      bool b2 = boost::add_edge(v, t, G).second;
      return std::make_pair(t, b1 && b2);
    }
    
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Transition_state, bool>
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    add_transition_state(Minimum u, Minimum v, SampleRep& sample, Graph& G)
    {
      assert(boost::get(boost::vertex_name, G, u).type == MINIMUM_TYPE && boost::get(boost::vertex_name, G, v).type == MINIMUM_TYPE);
      if(boost::get(boost::vertex_name, G, u).type != MINIMUM_TYPE || boost::get(boost::vertex_name, G, v).type != MINIMUM_TYPE)
	return std::make_pair(Transition_state(), false);

      Transition_state t = boost::add_vertex(G);
      Vertex_property_base vpb;
      vpb.is_sample = true;
      vpb.type =  TRANSITION_TYPE;
      vpb.weight = 0;
      boost::put(boost::vertex_name, G, t, vpb);
      G[t] = sample;
      bool b1 = boost::add_edge(u, t, G).second;
      bool b2 = boost::add_edge(v, t, G).second;
      return std::make_pair(t, b1 && b2);
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    unsigned
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    num_minima(Graph& G)
    {
      return std::distance(Self::minima(G).first, Self::minima(G).second);
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    unsigned
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    num_transition_states(Graph& G)
    {
      return std::distance(Self::transition_states(G).first, Self::transition_states(G).second);
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    bool
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    remove_minimum(Minimum u, Graph& G)
    {
      assert(boost::get(boost::vertex_name, G, u).type == MINIMUM_TYPE);
      if(boost::get(boost::vertex_name, G, u).type != MINIMUM_TYPE)
	return false;

      while(Self::transition_states(u, G).first != Self::transition_states(u, G).second)
	{
	  Transition_state t = *Self::transition_states(u, G).first;
	  Self::remove_transition_state(t, G);
	}
      boost::clear_vertex(u, G);
      boost::remove_vertex(u, G);

      return true;
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    bool
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    remove_transition_state(Transition_state t, Graph& G)
    {
      assert(boost::get(boost::vertex_name, G, t).type == TRANSITION_TYPE);
      if(boost::get(boost::vertex_name, G, t).type != TRANSITION_TYPE)
	return false;
      boost::clear_vertex(t, G);
      boost::remove_vertex(t, G);
      return true;
    }

    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    bool
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    has_sample(Graph& G, Vertex u)
    {     
      return boost::get(boost::vertex_name, G, u).is_sample;
    }

    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    SampleRep&
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    get_sample(Graph& G, Vertex u)
    {     
      assert(boost::get(boost::vertex_name, G, u).is_sample);
      return G[u];
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    const SampleWeight&
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    get_weight(Graph& G, Minimum u)
    {
      assert(boost::get(boost::vertex_name, G, u).type == MINIMUM_TYPE);
      return boost::get(boost::vertex_name, G, u).weight;
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    void
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    set_weight(Graph& G, Minimum u, const SampleWeight& w)
    {
      assert(boost::get(boost::vertex_name, G, u).type == MINIMUM_TYPE);
      boost::get(boost::vertex_name, G, u).weight = w;
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minimum, 
	      typename T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minimum>
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    minima(Transition_state t, Graph& G)
    {
      assert(boost::get(boost::vertex_name, G, t).type == TRANSITION_TYPE);
      assert(std::distance(boost::adjacent_vertices(t, G).first,boost::adjacent_vertices(t, G).second) == 2);
      typename Graph_traits::adjacency_iterator it = boost::adjacent_vertices(t, G).first;
      typename Graph_traits::adjacency_iterator jt = it; jt++;
      return std::make_pair(*it, *jt);
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minima_iterator, 
	      typename T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minima_iterator>
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    minima(Graph& G)
    {
      return std::make_pair(Minima_iterator(Is_minimum(G), boost::vertices(G).first, boost::vertices(G).second),
			    Minima_iterator(Is_minimum(G), boost::vertices(G).second, boost::vertices(G).second));
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Transition_states_iterator, 
	      typename T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Transition_states_iterator>
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    transition_states(Graph& G)
    {
      return std::make_pair(Transition_states_iterator(Is_transition_state(G), boost::vertices(G).first, boost::vertices(G).second),
			    Transition_states_iterator(Is_transition_state(G), boost::vertices(G).second, boost::vertices(G).second));
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Incident_transition_states_iterator, 
	      typename T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Incident_transition_states_iterator>
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    transition_states(Minimum u, Graph& G)
    {
      assert(boost::get(boost::vertex_name, G, u).type == MINIMUM_TYPE);
      return boost::adjacent_vertices(u, G);
    }  

    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    bool
    T_Transition_graph_traits_standard<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    is_minimum(Vertex u, Graph& G)
    {
      return boost::get(boost::vertex_name, G, u).type == MINIMUM_TYPE;
    }

  }
  
}


#endif
