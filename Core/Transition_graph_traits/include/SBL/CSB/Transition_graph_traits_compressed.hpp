#ifndef _SBL_CSB_TRANSITION_GRAPH_TRAITS_COMPRESSED_HPP_
#define _SBL_CSB_TRANSITION_GRAPH_TRAITS_COMPRESSED_HPP_

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

namespace SBL
{

  namespace CSB
  {
   
    //List of classes
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    class T_Transition_graph_traits_compressed;
    
    //! Compressed means that vertices are the minima and edges are the transitions
<<<<<<< HEAD
/**
   \sbl_add_package_main_class{SBL::CSB::Transition_graph_traits, T_Transition_graph_traits_compressed, TG representation without explicit storage  of the transitions as vertices of the TG,
   
   \details A std TG traits means that minima and saddles are explicitely represented as vertices of the graph so    that each transition state yields two edges to the connected minina.
   
   \tparam SampleRep
   \tparam  SampleWeight
   \tparam VertexContainer
   \tparam EdgeContainer
}
*/

=======
    //! Note that all methods are static -- no member data
>>>>>>> origin/develop
    template <class SampleRep, class SampleWeight, class VertexContainer = boost::vecS, class EdgeContainer = boost::vecS>
    class T_Transition_graph_traits_compressed
    {

    public:

      typedef SampleRep       Sample_rep;
      typedef SampleWeight    Sample_weight;

      typedef VertexContainer Vertex_container;
      typedef EdgeContainer   Edge_container;

      typedef T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>            Self;

      typedef boost::property<boost::vertex_name_t, std::pair<bool, SampleWeight>,  SampleRep>    Vertex_property;
      typedef boost::property<boost::edge_name_t, bool,  SampleRep>                               Edge_property;
      typedef boost::adjacency_list<EdgeContainer, VertexContainer, boost::undirectedS, Vertex_property, Edge_property>  Graph;

      typedef boost::graph_traits<Graph>                 Graph_traits;
      typedef typename Graph_traits::vertex_descriptor   Vertex;
      typedef typename Graph_traits::vertex_descriptor   Minimum;
      typedef typename Graph_traits::edge_descriptor     Transition_state;
      typedef typename Graph_traits::vertex_iterator     Minima_iterator;
      typedef typename Graph_traits::edge_iterator       Transition_states_iterator;
      typedef typename Graph_traits::out_edge_iterator   Incident_transition_states_iterator;

      static inline Minimum add_minimum(Graph& G);
      static inline Minimum add_minimum(SampleRep& sample, Graph& G);
      static inline void remove_minimum(Minimum u, Graph& G);
      static inline unsigned num_minima(Graph& G);

      static inline std::pair<Transition_state, bool> add_transition_state(Minimum u, Minimum v, Graph& G);
      static inline std::pair<Transition_state, bool> add_transition_state(Minimum u, Minimum v, SampleRep& sample, Graph& G);
<<<<<<< HEAD
=======

      static inline unsigned num_minima(Graph& G);
      static inline unsigned num_transition_states(Graph& G);

      static inline void remove_minimum(Minimum u, Graph& G);
>>>>>>> origin/develop
      static inline void remove_transition_state(Transition_state t, Graph& G);
      static inline unsigned num_transition_states(Graph& G);

      static inline const SampleWeight& get_weight(Graph& G, Minimum u);
      static inline void set_weight(Graph& G, Minimum u, const SampleWeight& w);

      static inline bool has_sample(Graph& G, Minimum u);
      static inline bool has_sample(Graph& G, Transition_state t);

      static inline SampleRep& get_sample(Graph& G, Minimum u);
      static inline SampleRep& get_sample(Graph& G, Transition_state t);

      static inline std::pair<Minimum, Minimum> minima(Transition_state t, Graph& G);
      static inline std::pair<Minima_iterator, Minima_iterator> minima(Graph& G);

      static inline std::pair<Transition_states_iterator, Transition_states_iterator> transition_states(Graph& G);
      static inline std::pair<Incident_transition_states_iterator, Incident_transition_states_iterator> transition_states(Minimum u, Graph& G);

      static inline bool is_minimum(Vertex u, Graph& G);

    };//end class T_Transition_graph_traits_compressed

    //Implementation
    
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    typename T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minimum
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    add_minimum(Graph& G)
    {
      Minimum u = boost::add_vertex(G);
      boost::put(boost::vertex_name, G, u, std::make_pair(false, 0));
      return u;
    }
    
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    typename T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minimum
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    add_minimum(SampleRep& sample, Graph& G)
    {
      Minimum u = boost::add_vertex(G);
      G[u] = sample;
      boost::put(boost::vertex_name, G, u, std::make_pair(true, 0));
      return u;
    }
    
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Transition_state, bool>
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    add_transition_state(Minimum u, Minimum v, Graph& G)
    {
      std::pair<Transition_state, bool> e = boost::add_edge(u, v, G);
      if(e.second)
	boost::put(boost::edge_name, G, e.first, false);
      return e;
    }
    
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Transition_state, bool>
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    add_transition_state(Minimum u, Minimum v, SampleRep& sample, Graph& G)
    {
      std::pair<Transition_state, bool> e = boost::add_edge(u, v, G);
      if(e.second)
	{
	  G[e.first] = sample;
	  boost::put(boost::edge_name, G, e.first, true);
	}
      return e;
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    unsigned
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    num_minima(Graph& G)
    {
      return boost::num_vertices(G);
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    unsigned
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    num_transition_states(Graph& G)
    {
      return boost::num_edges(G);
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    void
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    remove_minimum(Minimum u, Graph& G)
    {
      boost::clear_vertex(u, G);
      boost::remove_vertex(u, G);
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    void
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    remove_transition_state(Transition_state t, Graph& G)
    {
      boost::remove_edge(t, G);
    }

    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    bool
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    has_sample(Graph& G, Minimum u)
    {
      return boost::get(boost::vertex_name, G, u).first;
    }

    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    bool
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    has_sample(Graph& G, Transition_state t)
    {
      return boost::get(boost::edge_name, G, t);
    }

    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    SampleRep&
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    get_sample(Graph& G, Minimum u)
    {
      assert(boost::get(boost::vertex_name, G, u).first);
      return G[u];
    }

    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    SampleRep&
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    get_sample(Graph& G, Transition_state t)
    {
      assert(boost::get(boost::edge_name, G, t));
      return G[t];
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    const SampleWeight&
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    get_weight(Graph& G, Minimum u)
    {
      return boost::get(boost::vertex_name, G, u).second;
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    void
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    set_weight(Graph& G, Minimum u, const SampleWeight& w)
    {
      boost::get(boost::vertex_name, G, u).second = w;
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minimum, 
	      typename T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minimum>
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    minima(Transition_state t, Graph& G)
    {
      return std::make_pair(boost::source(t, G), boost::target(t, G));
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minima_iterator, 
	      typename T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Minima_iterator>
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    minima(Graph& G)
    {
      return boost::vertices(G);
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Transition_states_iterator, 
	      typename T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Transition_states_iterator>
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    transition_states(Graph& G)
    {
      return boost::edges(G);
    }
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    std::pair<typename T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Incident_transition_states_iterator, 
	      typename T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Incident_transition_states_iterator>
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    transition_states(Minimum u, Graph& G)
    {
      return boost::out_edges(u, G);
    }
    
        
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer>
    bool
    T_Transition_graph_traits_compressed<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::
    is_minimum(Minimum u, Graph& G)
    {
      return true;
    }
    
  }
  
}


#endif
