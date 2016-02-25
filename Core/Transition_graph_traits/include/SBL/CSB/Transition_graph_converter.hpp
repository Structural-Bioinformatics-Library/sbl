#ifndef _SBL_CSB_TRANSITION_GRAPH_CONVERTER_HPP_
#define _SBL_CSB_TRANSITION_GRAPH_CONVERTER_HPP_

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

namespace SBL
{

  namespace CSB
  {
   
    //List of classes
    template <class TransitionGraphTraits1, class TransitionGraphTraits2>
    struct T_Transition_graph_converter;
    
    template <class TransitionGraphTraits1, class TransitionGraphTraits2>
    struct T_Transition_graph_converter
    {
      inline void operator()(typename TransitionGraphTraits1::Graph& G1, typename TransitionGraphTraits2::Graph& G2)const;
    };//end struct T_Transition_graph_converter

    //Implementation
    
    template <class TransitionGraphTraits1, class TransitionGraphTraits2>
    void
    T_Transition_graph_converter<TransitionGraphTraits1, TransitionGraphTraits2>::
    operator()(typename TransitionGraphTraits1::Graph& G1, typename TransitionGraphTraits2::Graph& G2)const
    {
      std::map<typename TransitionGraphTraits1::Minimum, 
	       typename TransitionGraphTraits2::Minimum> mins_map;

      for(typename TransitionGraphTraits1::Minima_iterator 
	    it = TransitionGraphTraits1::minima(G1).first;
	  it != TransitionGraphTraits1::minima(G1).second; it++)
	{
	  typename TransitionGraphTraits2::Minimum min;
	  if(TransitionGraphTraits1::has_sample(G1, *it))
	    min = TransitionGraphTraits2::add_minimum(G1[*it], G2);
	  else
	    min = TransitionGraphTraits2::add_minimum(G2);
	  
	  mins_map.insert(std::make_pair(*it, min));
	  TransitionGraphTraits2::set_weight(G2, min, TransitionGraphTraits1::get_weight(G1, *it));
	}

      for(typename TransitionGraphTraits1::Transition_states_iterator 
	    it = TransitionGraphTraits1::transition_states(G1).first;
	  it != TransitionGraphTraits1::transition_states(G1).second; it++)
	{
	  std::pair<typename TransitionGraphTraits1::Minimum, 
		    typename TransitionGraphTraits1::Minimum> 
	    minima = TransitionGraphTraits1::minima(*it, G1);
	  if(TransitionGraphTraits1::has_sample(G1, *it))
	    TransitionGraphTraits2::add_transition_state(mins_map[minima.first], mins_map[minima.second], G1[*it], G2);
	  else
	    TransitionGraphTraits2::add_transition_state(mins_map[minima.first], mins_map[minima.second], G2);
	}
      
    }
    
  }
  
}


#endif
