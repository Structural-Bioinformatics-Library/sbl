#ifndef _SBL_IO_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_DOT_HPP_
#define _SBL_IO_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_DOT_HPP_

/**
   \file Directed_acyclic_graph_with_layers_dot.hpp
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

#ifndef _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_HPP_
#include <SBL/CADS/Directed_acyclic_graph_with_layers.hpp>
#endif

#ifndef _SBL_IO_DIRECTED_ACYCLIC_GRAPH_DOT_HPP_
#include <SBL/IO/Directed_acyclic_graph_dot.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    template <class VertexProperty, class EdgeProperty>
    void save_in_dot_format(std::ostream& out, const SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>& dag,
			    typename SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Vertex v)
    {
      void save_in_dot_format(std::ostream& out, const VertexProperty& property);
      save_in_dot_format(out, dag[v]);
    }

    template <class VertexProperty, class EdgeProperty>
    void save_in_dot_format(std::ostream& out, const SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>& dag,
			    typename SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Edge e)
    {
      void save_in_dot_format(std::ostream& out, const EdgeProperty& property);
      save_in_dot_format(out, dag[e]);
    }

    template <class VertexProperty, class EdgeProperty>
    void save_in_dot_format(std::ostream& out, const SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>& dag, bool enforce_rank = true)
    {
      out << "digraph H{" << std::endl;
      out << "splines=false" << std::endl;

      out << "rankdir=TB" << std::endl;
   
      std::map<typename SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Vertex, unsigned> vertex_indices;
      unsigned i = 0;
      for(typename SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Vertices_iterator
	    it = dag.vertices_begin(); it != dag.vertices_end(); it++,i++)
	{
	  vertex_indices.insert(std::make_pair(*it, i));
	  out << "V" << i << "[rank=" << dag.get_height(*it) << ", ";
	  save_in_dot_format(out, dag, *it);
	  out << "];" << std::endl;
	}    
   
      for(typename SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Vertices_iterator
	    it = dag.vertices_begin(); it != dag.vertices_end(); it++)
	for(typename SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Children_iterator
	      jt = dag.children_begin(*it); jt != dag.children_end(*it); jt++)
	  {
	    typename SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Vertex v = *it;
	    typename SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Vertex u = *jt;
	    out << "V" << vertex_indices[v] 
		<< " -> V" << vertex_indices[u] << "[";
	    save_in_dot_format(out, dag, *it);
	    out << "];" << std::endl;
	  }    

      if(enforce_rank)
	{
	  for(unsigned i = 0; i < dag.get_number_of_layers(); i++)
	    for(typename SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Layer_iterator
		  it = dag.layer_begin(i); it != dag.layer_end(i); it++)
	      for(unsigned j = i + 1; j < dag.get_number_of_layers(); j++)
		for(typename SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Layer_iterator
		      jt = dag.layer_begin(j); jt != dag.layer_end(j); jt++)
		  {
		    typename SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Vertex u = *it;
		    typename SBL::CADS::T_Directed_acyclic_graph_with_layers<VertexProperty, EdgeProperty>::Vertex v = *jt;
		    if(!dag.is_maximal_root_oriented())
		      std::swap(u, v);
		    if(!dag.is_parent(v, u))
		      out << "V" << vertex_indices[v] << " -> V" << vertex_indices[u]
			  << "[style=invis];" << std::endl;
		  }
	}
		
      out << "}" << std::endl;
    }
    
  }//end namespace IO

}//end namespace SBL

#endif
