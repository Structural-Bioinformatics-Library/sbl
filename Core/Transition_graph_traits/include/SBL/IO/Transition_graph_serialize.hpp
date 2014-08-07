#ifndef _SBL_CSB_TRANSITION_GRAPH_SERIALIZE_HPP_
#define _SBL_CSB_TRANSITION_GRAPH_SERIALIZE_HPP_

#include <boost/serialization/utility.hpp>

#ifndef _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#define _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#include <boost/graph/adj_list_serialize.hpp>
#endif

#ifndef _SBL_CSB_TRANSITION_GRAPH_CONVERTER_HPP_
#include <SBL/CSB/Transition_graph_converter.hpp>
#endif

#ifndef _SBL_CSB_TRANSITION_GRAPH_TRAITS_WITH_EDGE_TRANSITIONS_HPP_
#include <SBL/CSB/Transition_graph_traits_with_edge_transitions.hpp>
#endif

#ifndef _SBL_CSB_TRANSITION_GRAPH_TRAITS_WITH_VERTEX_TRANSITIONS_HPP_
#include <SBL/CSB/Transition_graph_traits_with_vertex_transitions.hpp>
#endif

namespace SBL
{

  namespace IO
  {
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer, class Archive>
    inline void save(Archive& ar,
		     typename SBL::CSB::T_Transition_graph_traits_with_edge_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Graph& G)
    {
      ar & boost::serialization::make_nvp("transition_graph", G);
    }
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer, class Archive>
    inline void load(Archive& ar,
		     typename SBL::CSB::T_Transition_graph_traits_with_edge_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Graph& G)
    {
      ar & boost::serialization::make_nvp("transition_graph", G);
    }
    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer, class Archive>
    inline void save(Archive& ar,
		     typename SBL::CSB::T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Graph& G)
    {
      typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer> TGT1;
      typedef SBL::CSB::T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer> TGT2;
      SBL::CSB::T_Transition_graph_converter<TGT2, TGT1> converter;
      typename TGT1::Graph G1;
      converter(G, G1);
      ar & boost::serialization::make_nvp("transition_graph", G1);
    }

    template <class SampleRep, class SampleWeight, class VertexContainer, class EdgeContainer, class Archive>
    inline void load(Archive& ar,
    		     typename SBL::CSB::T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer>::Graph& G)
    {
      typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer> TGT1;
      typedef SBL::CSB::T_Transition_graph_traits_with_vertex_transitions<SampleRep, SampleWeight, VertexContainer, EdgeContainer> TGT2;
      SBL::CSB::T_Transition_graph_converter<TGT1, TGT2> converter;
      typename TGT1::Graph G1;
      ar & boost::serialization::make_nvp("transition_graph", G1);
      converter(G1, G);
    }
    
  }

}
   
#endif
