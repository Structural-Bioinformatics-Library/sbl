#ifndef _SBL_CSB_TRANSITION_GRAPH_TRAITS_WITH_VERTEX_TRANSITIONS_HPP_
#define _SBL_CSB_TRANSITION_GRAPH_TRAITS_WITH_VERTEX_TRANSITIONS_HPP_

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
   

    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    class T_Transition_graph_traits_with_vertex_transitions;
    
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    class T_Transition_graph_traits_with_vertex_transitions
    {

    public:

      typedef T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>            Self;

      enum Sample_type
	{
	  MINIMUM_TYPE,
	  TRANSITION_TYPE
	};

      typedef boost::property<boost::vertex_name_t, boost::tuple<bool, Sample_type, SampleWeight>, SampleRep>Vertex_property;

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

      static inline std::pair<Transition_state, bool> add_transition_state(Minimum u, Minimum v, Graph& G);

      static inline std::pair<Transition_state, bool> add_transition_state(SampleRep& sample, Minimum u, Minimum v, Graph& G);

      static inline unsigned num_minima(Graph& G);

      static inline unsigned num_transition_states(Graph& G);

      static inline bool remove_minimum(Minimum u, Graph& G);

      static inline bool remove_transition_state(Transition_state t, Graph& G);

      static inline const SampleWeight& get_weight(Graph& G, Minimum u);

      static inline void set_weight(Graph& G, Minimum u, const SampleWeight& w);

      static inline SampleRep& get_sample(Graph& G, Vertex u);

      static inline std::pair<Minimum, Minimum> minima(Transition_state t, Graph& G);

      static inline std::pair<Minima_iterator, Minima_iterator> minima(Graph& G);

      static inline std::pair<Transition_states_iterator, Transition_states_iterator> transition_states(Graph& G);

      static inline std::pair<Incident_transition_states_iterator, Incident_transition_states_iterator> transition_states(Minimum u, Graph& G);

    };//end class T_Transition_graph_traits_with_vertex_transitions

    //Implementation

    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    struct T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
      Is_minimum
    {

    private:
      
      Graph* m_G;

    public:

      inline Is_minimum(Graph& G) : m_G(&G) {}

      inline bool operator()(Minimum u)const {return boost::get(boost::vertex_name, *this->m_G, u).get<1>() == MINIMUM_TYPE;}
      
    };//end struct Is_minimum

    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    struct T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
      Is_transition_state
    {

    private:
      
      Graph* m_G;

    public:

      inline Is_transition_state(Graph& G) : m_G(&G) {}

      inline bool operator()(Minimum u)const {return boost::get(boost::vertex_name, *this->m_G, u).get<1>() == TRANSITION_TYPE;}
      
    };//end struct Is_transition_state
    
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    typename T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minimum
    T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    add_minimum(Graph& G)
    {
      Minimum u = boost::add_vertex(G);
      boost::put(boost::vertex_name, G, u, boost::make_tuple(false, MINIMUM_TYPE, 0));
      return u;
    }
    
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    typename T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minimum
    T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    add_minimum(SampleRep& sample, Graph& G)
    {
      Minimum u = boost::add_vertex(G);
      boost::put(boost::vertex_name, G, u, boost::make_tuple(true, MINIMUM_TYPE, 0));
      G[u] = sample;
      return u;
    }
    
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Transition_state, bool>
    T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    add_transition_state(Minimum u, Minimum v, Graph& G)
    {
      assert(boost::get(boost::vertex_name, G, u).get<1>() == MINIMUM_TYPE && boost::get(boost::vertex_name, G, v).get<1>() == MINIMUM_TYPE);
      if(boost::get(boost::vertex_name, G, u).get<1>() != MINIMUM_TYPE || boost::get(boost::vertex_name, G, v).get<1>() != MINIMUM_TYPE)
	return std::make_pair(Transition_state(), false);

      Transition_state t = boost::add_vertex(G);
      boost::put(boost::vertex_name, G, t, boost::make_tuple(false, TRANSITION_TYPE, 0));
      bool b1 = boost::add_edge(u, t, G).second;
      bool b2 = boost::add_edge(v, t, G).second;
      return std::make_pair(t, b1 && b2);
    }
    
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Transition_state, bool>
    T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    add_transition_state(SampleRep& sample, Minimum u, Minimum v, Graph& G)
    {
      assert(boost::get(boost::vertex_name, G, u).get<1>() == MINIMUM_TYPE && boost::get(boost::vertex_name, G, v).get<1>() == MINIMUM_TYPE);
      if(boost::get(boost::vertex_name, G, u).get<1>() != MINIMUM_TYPE || boost::get(boost::vertex_name, G, v).get<1>() != MINIMUM_TYPE)
	return std::make_pair(Transition_state(), false);

      Transition_state t = boost::add_vertex(G);
      boost::put(boost::vertex_name, G, t, boost::make_tuple(true, TRANSITION_TYPE, 0));
      G[t] = sample;
      bool b1 = boost::add_edge(u, t, G).second;
      bool b2 = boost::add_edge(v, t, G).second;
      return std::make_pair(t, b1 && b2);
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    unsigned
    T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    num_minima(Graph& G)
    {
      return std::distance(Self::minima(G).first, Self::minima(G).second);
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    unsigned
    T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    num_transition_states(Graph& G)
    {
      return std::distance(Self::transition_states(G).first, Self::transition_states(G).second);
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    bool
    T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    remove_minimum(Minimum u, Graph& G)
    {
      assert(boost::get(boost::vertex_name, G, u).get<1>() == MINIMUM_TYPE);
      if(boost::get(boost::vertex_name, G, u).get<1>() != MINIMUM_TYPE)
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
    T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    remove_transition_state(Transition_state t, Graph& G)
    {
      assert(boost::get(boost::vertex_name, G, t).get<1>() == TRANSITION_TYPE);
      if(boost::get(boost::vertex_name, G, t).get<1>() != TRANSITION_TYPE)
	return false;
      boost::clear_vertex(t, G);
      boost::remove_vertex(t, G);
      return true;
    }

    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    SampleRep&
    T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    get_sample(Graph& G, Vertex u)
    {     
      assert(boost::get(boost::vertex_name, G, u).get<0>());
      return G[u];
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    const SampleWeight&
    T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    get_weight(Graph& G, Minimum u)
    {
      assert(boost::get(boost::vertex_name, G, u).get<1>() == MINIMUM_TYPE);
      return boost::get(boost::vertex_name, G, u).get<2>();
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    void
    T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    set_weight(Graph& G, Minimum u, const SampleWeight& w)
    {
      assert(boost::get(boost::vertex_name, G, u).get<1>() == MINIMUM_TYPE);
      boost::get(boost::vertex_name, G, u).get<2>() = w;
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minimum, 
	      typename T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minimum>
    T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    minima(Transition_state t, Graph& G)
    {
      assert(boost::get(boost::vertex_name, G, t).get<1>() == TRANSITION_TYPE);
      assert(std::distance(boost::adjacent_vertices(t, G).first,boost::adjacent_vertices(t, G).second) == 2);
      typename Graph_traits::adjacency_iterator it = boost::adjacent_vertices(t, G).first;
      typename Graph_traits::adjacency_iterator jt = it; jt++;
      return std::make_pair(*it, *jt);
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minima_iterator, 
	      typename T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minima_iterator>
    T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    minima(Graph& G)
    {
      return std::make_pair(Minima_iterator(Is_minimum(G), boost::vertices(G).first, boost::vertices(G).second),
			    Minima_iterator(Is_minimum(G), boost::vertices(G).second, boost::vertices(G).second));
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Transition_states_iterator, 
	      typename T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Transition_states_iterator>
    T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    transition_states(Graph& G)
    {
      return std::make_pair(Transition_states_iterator(Is_transition_state(G), boost::vertices(G).first, boost::vertices(G).second),
			    Transition_states_iterator(Is_transition_state(G), boost::vertices(G).second, boost::vertices(G).second));
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Incident_transition_states_iterator, 
	      typename T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Incident_transition_states_iterator>
    T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    transition_states(Minimum u, Graph& G)
    {
      assert(boost::get(boost::vertex_name, G, u).get<1>() == MINIMUM_TYPE);
      return boost::adjacent_vertices(u, G);
    }  

  }
  
}


#endif
