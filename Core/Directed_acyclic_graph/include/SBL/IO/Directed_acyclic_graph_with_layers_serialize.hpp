#ifndef _SBL_IO_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_SERIALIZE_HPP_
#define _SBL_IO_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_SERIALIZE_HPP_

/**
   \file Directed_acyclic_graph_with_layers_serialize.hpp
   \brief Serialization of the directed acyclic graph with layers.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: boost/serialization\n

   <b>Dependency level</b>: 2\n
 
   <b>Dependency list</b> : \n

   \li SBL/CADS/Directed_acyclic_graph_with_layers.hpp

   \li SBL/CADS/Directed_acyclic_graph_serialize.hpp
*/

#ifndef _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_HPP_
#include <SBL/CADS/Directed_acyclic_graph_with_layers.hpp>
#endif

#ifndef _SBL_IO_DIRECTED_ACYCLIC_GRAPH_SERIALIZE_HPP_
#include <SBL/IO/Directed_acyclic_graph_serialize.hpp>
#endif

namespace boost
{

  namespace serialization
  {

    template <class Archive, class VertexProperty, class EdgeProperty>
    void serialize(Archive& ar, SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>& G, const unsigned BOOST_PFTO int version)
    {
      boost::serialization::serialize(ar, 
				      boost::serialization::base_object<typename SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Base>(G),
				      version);
      for(typename boost::graph_traits<typename SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Graph>::vertex_iterator
	    it = boost::vertices(G.get_graph()).first; it != boost::vertices(G.get_graph()).second; it++)
	{
	  unsigned h;
	  if(G.has_height(*it))
	    h = G.get_height(*it);
	  ar & boost::serialization::make_nvp("height", h);
	  if(!G.has_height(*it))
	    G.set_height(*it, h);
	}
    }

  }

}

#endif
