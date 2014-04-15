#ifndef _SBL_IO_DIRECTED_ACYCLIC_GRAPH_SERIALIZE_HPP_
#define _SBL_IO_DIRECTED_ACYCLIC_GRAPH_SERIALIZE_HPP_

/**
   \file Directed_acyclic_graph_serialize.hpp
   \brief Serialization of the eponym data structure.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: boost::serialization\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : \n

   \li Directed_acyclic_graph

   <b>External Dependency list</b> : 

   \li boost/serialization
   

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
    void serialize(Archive& ar, SBL::CADS::Directed_acyclic_graph_default_property& property, const unsigned int version)
    {
    }

    template <class Archive, class VertexProperty, class EdgeProperty>
    void save(Archive& ar, const SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>& dag, const unsigned int version)
    {
      typename SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Orientation_type orientation = dag.get_orientation();
      ar << boost::serialization::make_nvp("orientation", orientation);
      ar << boost::serialization::make_nvp("graph", dag.get_graph());
    }

    template <class Archive, class VertexProperty, class EdgeProperty>
    void load(Archive& ar, SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>& dag, const unsigned int version)
    {
      typename SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Orientation_type orientation;
      typename SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Graph graph;
      std::map<typename SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Vertex,
	       typename SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Vertex> vertex_to_vertex;

      ar >> boost::serialization::make_nvp("orientation", orientation);
      ar >> boost::serialization::make_nvp("graph", graph);

      for(typename SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Vertices_iterator 
	    it = boost::vertices(graph).first; it != boost::vertices(graph).second; it++)
	vertex_to_vertex.insert(std::make_pair(*it, dag.add_vertex(graph[*it])));

      for(typename SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Edges_iterator 
	    it = boost::edges(graph).first; it != boost::edges(graph).second; it++)
	dag.add_edge(vertex_to_vertex[boost::source(*it, graph)], vertex_to_vertex[boost::target(*it, graph)], graph[*it]);

    }

    template <class Archive, class VertexProperty, class EdgeProperty>
    void serialize(Archive& ar, SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>& dag, const unsigned int version)
    {
      boost::serialization::split_free(ar, dag, version);
    }
    
  }//end namespace serialization
  
}//end namespace boost

#endif
