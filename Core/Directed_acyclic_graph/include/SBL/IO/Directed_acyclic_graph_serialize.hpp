#ifndef _SBL_IO_DIRECTED_ACYCLIC_GRAPH_SERIALIZE_HPP_
#define _SBL_IO_DIRECTED_ACYCLIC_GRAPH_SERIALIZE_HPP_

/**
   \file Directed_acyclic_graph_serialize.hpp
   \brief Serialization of the directed acyclic graph.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: boost/serialization\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : \n

   \li SBL/CADS/Directed_acyclic_graph.hpp
 
   <b>External Dependency list</b> : 

   \li boost/graph

   \li boost/serialize
*/

#ifndef _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_HPP_
#include <SBL/CADS/Directed_acyclic_graph.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#define _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#include <boost/graph/adj_list_serialize.hpp>
#endif

namespace boost
{

  namespace serialization
  {

    template <class Archive>
    void serialize(Archive& ar, SBL::CADS::Directed_acyclic_graph_default_property& P, const unsigned BOOST_PFTO int version)
    {

    }

    template <class Archive, class VertexProperty, class EdgeProperty>
    void serialize(Archive& ar, SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>& G, const unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("graph", G.get_graph());
      ar & boost::serialization::make_nvp("orientation", G.get_orientation());
    }

  }

}

#endif
