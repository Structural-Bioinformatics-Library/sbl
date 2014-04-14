#ifndef _SBL_IO_DIRECTED_ACYCLIC_GRAPH_DOT_HPP_
#define _SBL_IO_DIRECTED_ACYCLIC_GRAPH_DOT_HPP_

/**
   \file Directed_acyclic_graph_dot.hpp
   \brief Serialization of the eponym data structure.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: SBL::IO\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : \n

   \li Directed_acyclic_graph

   <b>External Dependency list</b> : 

   \li boost/serialization
   

*/

#ifndef _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_HPP_
#include <SBL/CADS/Directed_acyclic_graph.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    void save_in_dot_format(std::ostream& out, const boost::no_property& property)
    {
      out << "label=\"\"";
    }

    template <class VertexProperty, class EdgeProperty>
    void save_in_dot_format(std::ostream& out, const SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>& dag,
			    typename SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Vertex v)
    {
      void save_in_dot_format(std::ostream& out, const VertexProperty& property);
      save_in_dot_format(out, dag[v]);
    }

    template <class VertexProperty, class EdgeProperty>
    void save_in_dot_format(std::ostream& out, const SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>& dag,
			    typename SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Edge e)
    {
      void save_in_dot_format(std::ostream& out, const EdgeProperty& property);
      save_in_dot_format(out, dag[e]);
    }

    template <class VertexProperty, class EdgeProperty>
    void save_in_dot_format(std::ostream& out, const SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>& dag)
    {
      out << "digraph H{" << std::endl;
      out << "splines=false" << std::endl;
      
      if(dag.is_maximal_root_oriented())
	out << "rankdir=TB" << std::endl;
      else
	out << "rankdir=BT" << std::endl;
   
      std::map<typename SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Vertex, unsigned> vertex_indices;
      unsigned i = 0;
      for(typename SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Vertices_iterator 
	    it = dag.vertices_begin(); it != dag.vertices_end(); it++,i++)
	{
	  vertex_indices.insert(std::make_pair(*it, i));
	  out << "V" << i << "[";
	  save_in_dot_format(out, dag, *it);
	  out << "];" << std::endl;
	}
   
      for(typename SBL::CADS::T_Directed_acyclic_graph<VertexProperty, EdgeProperty>::Edges_iterator 
	    it = dag.edges_begin(); it != dag.edges_end(); it++)
	{
	  out << "V" << vertex_indices[dag.get_parent(*it)] 
	      << " -> V" << vertex_indices[dag.get_child(*it)] << "[";
	  save_in_dot_format(out, dag, *it);
	  out << "];" << std::endl;
	}
      
      out << "}" << std::endl;
    }
    
  }//end namespace IO

}//end namespace SBL

#endif
