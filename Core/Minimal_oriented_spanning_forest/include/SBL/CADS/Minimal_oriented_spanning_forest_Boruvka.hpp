// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                 Dorian Mazauric <dorian.mazauric@gmail.com>
//                
//                
#ifndef _SBL_CADS_MINIMAL_ORIENTED_SPANNING_FOREST_BORUVKA_HPP_
#define _SBL_CADS_MINIMAL_ORIENTED_SPANNING_FOREST_BORUVKA_HPP_

/**
   \file Minimal_oriented_spanning_forest_Boruvka.hpp
   \brief Minimal Spanning Forest algorithm
   \details
   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _STL_ALGORITHM_
#define _STL_ALGORITHM_
#include <algorithm>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

namespace SBL
{ 

  namespace CADS
  { 

    //List of classes
    template <class Graph>
    class T_Minimal_oriented_spanning_forest_Boruvka;

    /**
       \sbl_add_package_main_class{Maximum_clique, T_Minimal_oriented_spanning_forest_Boruvka,
       Minimal Spanning Forest algorithm,

       \details
       Computes  a covering forest of overall minimum weight -- weight = sum of edge weights.
       This algorithm is one step of Boruvka's algorithm to compute a MST.
       
       The edge weighted graph. NB: the graph may not be connected.

       \tparam Graph Model of a bipartite boost graph.

       }
    */
    template <class GraphType>
    class T_Minimal_oriented_spanning_forest_Boruvka
    {

    public:

      typedef T_Minimal_oriented_spanning_forest_Boruvka<GraphType> Self;

      typedef GraphType                                    Graph;

      typedef boost::graph_traits<Graph>                   Graph_traits;
    
      typedef typename Graph_traits::vertex_descriptor     Vertex;
    
      typedef typename Graph_traits::edge_descriptor       Edge;

      typedef typename boost::property_map<Graph,boost::edge_weight_t>::type::value_type Edge_weight;

      //! Undirected forest: when an edge is twice selected, only one edge is added to the MSF.
      typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, Vertex, 
				    boost::property<boost::edge_weight_t, Edge_weight> >  Minimal_oriented_spanning_forest;

      //! Directed forest: when an edge is twice selected, both edgesare added to the MSG.
      typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::directedS, Vertex, 
				    boost::property<boost::edge_weight_t, Edge_weight> >  Minimal_spanning_graph;

    private:

      typedef typename Graph_traits::vertex_iterator       Vertices_iterator;

      typedef typename Graph_traits::out_edge_iterator     Out_edges_iterator;
    
    public:

      //Output is a container of edges
      template <class OutputIterator>
      inline OutputIterator operator()(const Graph& G, OutputIterator out);

      //Output is the Graph where properties of vertices are the vertices of G
      template <class OutEdgesContainer, class VerticesContainer, class DirectedTag, class VertexProperties, class EdgeProperties> 
      inline void operator()(const Graph& G,  
			     boost::adjacency_list<OutEdgesContainer, VerticesContainer, DirectedTag, VertexProperties, EdgeProperties>& H);  

    };//end class T_Minimal_oriented_spanning_forest_Boruvka

    //Implementation

    template <class GraphType>
    template <class OutputIterator>
    OutputIterator T_Minimal_oriented_spanning_forest_Boruvka<GraphType>::
    operator()(const Graph& G, OutputIterator out)
    {
      std::pair<Vertices_iterator, Vertices_iterator>
	iter_graph_vertex = vertices(G);
      // for each vertex, choose the incident edge with the minimum weight    
      for(Vertices_iterator it_vertex = iter_graph_vertex.first; it_vertex != iter_graph_vertex.second; it_vertex++){
	Vertex v = *it_vertex;
	Out_edges_iterator itb = out_edges(v,G).first, ite = out_edges(v,G).second;

	Edge e = *itb; itb++;

	// initilisation of the minimum weight and the associated edge
	Edge_weight minimum_weight = boost::get(boost::edge_weight,G,e);
	Edge minimum_weight_edge = e;

	// find the adjacent edge of v with the minimum weight
	for(; itb != ite; itb++) {
	  e = *itb;
	  // printf("verif poids %f\n",boost::get(boost::edge_weight,G,e));
	  if(boost::get(boost::edge_weight,G,e) < minimum_weight) {
	    minimum_weight = boost::get(boost::edge_weight,G,e);
	    minimum_weight_edge = e;
	  }
	}
	*out = minimum_weight_edge;
      }
      return out;
    }

    template <class GraphType>
    template <class OutEdgesContainer, class VerticesContainer, class DirectedTag, class VertexProperties, class EdgeProperties> 
    void T_Minimal_oriented_spanning_forest_Boruvka<GraphType>::
    operator()(const Graph& G,  
	       boost::adjacency_list<OutEdgesContainer, VerticesContainer, DirectedTag, VertexProperties, EdgeProperties>& H)
    {
      H.clear(); 

      std::set<Edge> edges;
      Self::operator()(G, std::inserter(edges, edges.begin()));

      //Problem, weights are not copied, and if something with the vertices, not copied too
      std::map<Vertex, Vertex> vertices_map;
      for(Vertices_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	vertices_map.insert(std::make_pair(*it, boost::add_vertex(*it, H)));

      for(typename std::set<Edge>::const_iterator it = edges.begin(); it != edges.end(); it++)
	{
	  Vertex u = vertices_map[boost::source(*it, G)];
	  Vertex v = vertices_map[boost::target(*it, G)];
	  if(!boost::edge(u, v, H).second)
	    boost::put(boost::edge_weight, H, boost::add_edge(u, v, H).first, boost::get(boost::edge_weight, G, *it));
	}
    }

  }//end namespace CADS

}//end namespace SBL

#endif
