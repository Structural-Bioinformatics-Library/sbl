#ifndef _SBL_CSB_TRANSITION_GRAPH_TRAITS_WITH_VERTEX_TRANSITIONS_HPP_
#define _SBL_CSB_TRANSITION_GRAPH_TRAITS_WITH_VERTEX_TRANSITIONS_HPP_


namespace SBL
{

  namespace CSB
  {
   

    template <class SampleRep, class SampleWeight>
    class T_Transition_graph_traits_with_vertex_transitions;
    
    template <class SampleRep, class SampleWeight>
    class T_Transition_graph_traits_with_vertex_transitions
    {

    public:

      enum Sample_type
	{
	  MINIMUM_TYPE,
	  TRANSITION_TYPE
	};

      typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, std::pair<SampleRep, Sample_type> >  Graph;

      typedef boost::graph_traits<Graph>                 Graph_traits;

      typedef typename Graph_traits::vertex_descriptor   Minimum;

      typedef typename Graph_traits::vertex_descriptor   Transition_state;

      typedef typename Graph_traits::vertex_iterator     Minima_iterator;

      typedef typename Graph_traits::vertex_iterator     Transition_states_iterator;

      static inline add_minimum(SampleRep& sample, Graph& G);

      static inline add_transition_state(SampleRep& sample, Minimum u, Minimum v, Graph& G);

    };//end class T_Transition_graph_traits_with_vertex_transitions

    //Implementation
    


  }
  
}


#endif
