#ifndef _SBL_CSB_TRANSITION_GRAPH_TRAITS_WITH_EDGE_TRANSITIONS_HPP_
#define _SBL_CSB_TRANSITION_GRAPH_TRAITS_WITH_EDGE_TRANSITIONS_HPP_


namespace SBL
{

  namespace CSB
  {
   

    template <class SampleRep>
    class T_Transition_graph_traits_with_edge_transitions;
    
    template <class SampleRep>
    class T_Transition_graph_traits_with_edge_transitions
    {

    public:

      typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, SampleRep, SampleRep>  Graph;

      typedef boost::graph_traits<Graph>                 Graph_traits;

      typedef typename Graph_traits::vertex_descriptor   Minimum;

      typedef typename Graph_traits::edge_descriptor     Transition_state;

      typedef typename Graph_traits::vertex_iterator     Minima_iterator;

      typedef typename Graph_traits::edge_iterator       Transition_states_iterator;

      static inline Minimum add_minimum(Graph& G);

      static inline Minimum add_minimum(SampleRep& sample, Graph& G);

      static inline std::pair<bool, Transition_state> add_transition_state(Minimum u, Minimum v, Graph& G);

      static inline std::pair<bool, Transition_state> add_transition_state(SampleRep& sample, Minimum u, Minimum v, Graph& G);

      static inline std::pair<Minima_iterator, Minima_iterator> minima(Graph& G);

      static inline std::pair<Transition_states_iterator, Transition_states_iterator> transition_states(Graph& G);

    };//end class T_Transition_graph_traits_with_edge_transitions

    //Implementation
    


  }
  
}


#endif
