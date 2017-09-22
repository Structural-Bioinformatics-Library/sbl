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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
//                 Romain Tetley
// Contact       : sbl-contact@inria.fr
//                
//                
#ifndef _D_FAMILY_MATCHING_PROBLEM_HPP_
#define _D_FAMILY_MATCHING_PROBLEM_HPP_

/**
\file D_Family_matching_problem_traits.hpp

   \brief  Traits class for instantiating the workflow.

 */

//Requirements for modules

#ifndef _LIMITS_
#define _LIMITS_
#include <limits>       // std::numeric_limits
#endif

#ifndef _BOOST_SERIALIZATION_SPLIT_FREE_HPP_
#define _BOOST_SERIALIZATION_SPLIT_FREE_HPP_
#include <boost/serialization/split_free.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#include <boost/serialization/base_object.hpp>
#include <boost/graph/visitors.hpp>
#include <boost/graph/breadth_first_search.hpp>
#include <boost/graph/connected_components.hpp>

#ifndef _BOOST_SERIALIZATION_VECTOR_HPP_
#define _BOOST_SERIALIZATION_VECTOR_HPP_
#include <boost/serialization/vector.hpp>
#endif

#ifndef _STL_ALGORITHM_
#define _STL_ALGORITHM_
#include <algorithm>    // std::max
#endif

#ifndef _SBL_IO_CLUSTERING_LOADER_WITH_GRAPH_HPP_
#include <SBL/IO/Clustering_loader_with_graph.hpp>
#endif

//List of classes
struct D_Family_matching_problem_traits;

struct D_Family_matching_problem_traits
{
  
  // An individual element of a cluster
  struct Cluster_element
  {
    unsigned m_element_number;
    
    Cluster_element(){};
    
    Cluster_element(unsigned number) : m_element_number(number) {};
    
    unsigned element_number() {return this->m_element_number; };

    unsigned element_number() const {return this->m_element_number; };
    
    template <class Archive>
    void serialize(Archive &ar, const unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("element", this->m_element_number);
    };

  };


  // A cluster type
  typedef std::vector<Cluster_element> Cluster;

  // A clustering
  typedef std::vector<Cluster> Clustering;
  
  
  // Property for the vertices of the graph
  struct Vertex_property
  {
    //cluster associated with the vertex
    Cluster* cluster;

    //index of the cluster (in the given clustering)
    unsigned cluster_index;
    
    //index of the meta cluster
    int meta_index;

    //part of the graph which this vertex belongs to
    unsigned part;
  };

  // The weights correspond to the size of the cluster intersections
  typedef boost::property<boost::edge_weight_t, int>                   Edge_weight_property;
  
  //Weighted graph of intersections 
  typedef boost::adjacency_list<boost::vecS, 
				boost::vecS, 
				boost::undirectedS,
				Vertex_property,
				Edge_weight_property>                       Graph;
  
  typedef typename boost::graph_traits<Graph>::vertex_descriptor            Graph_vertex;
  
  typedef typename boost::graph_traits<Graph>::edge_descriptor              Graph_edge;
  
  typedef typename boost::property_map<Graph, boost::edge_weight_t>::type   Edge_weight_map;
  
  // Writer for the main graph
  class Cluster_writer
  {
    
  private:
    Graph m_g;

  public:
    Cluster_writer(Graph g) : m_g(g) {}
    
    template <class Vertex>
    void operator()(std::ostream& out, const Vertex& v) const
    {
      Cluster* c = m_g[v].cluster;
      int meta_index = m_g[v].meta_index;
      unsigned rank =  m_g[v].part;
      unsigned cluster_index = m_g[v].cluster_index;
      //typename Cluster::const_iterator it = c->begin();
      if(meta_index != -1) 
	out << "[color=\"red\", label=\"" << cluster_index + 1  << "\", rank= " << rank << "]";
      else
	out << "[label=\"" << cluster_index << "\"]";

      //old stuff
      
      // if(meta_index != -1) 
      // 	out << "[color=\"red\", label=\" C: " << cluster_index  << " MC: " << meta_index << "\", rank= " << rank << "]";
      // else
      // 	out << "[label=\" C: " << cluster_index << " MC: Unassigned \"]";
      
      //out << "C: {" << it->element_number();
      // it++;
      // for(; it != c->end(); it++)
      // 	out << ", " << it->element_number();
      // out << "}\"]";
	
    }
    
  };
  //end Cluster_writer

  // Writer for the main graph
  class Edge_weight_writer
  {

  private:
    Edge_weight_map m_ewm;
    Graph m_g;

  public:
    Edge_weight_writer(Graph g) : m_g(g) {m_ewm = boost::get(boost::edge_weight, g); }

    template <class Edge>
    void operator()(std::ostream& out, const Edge& e) const
    {
      Graph_vertex u = boost::source(e, m_g);
      Graph_vertex v = boost::target(e, m_g);
      if((m_g[u].meta_index == m_g[v].meta_index) & (m_g[u].meta_index != -1))
	out << "[color = \"red\", label=\"" << m_ewm(e) << "\"]";
      else
	out << "[label=\"" << m_ewm(e) << "\"]";
    };
    
  };
  //end Edge_weight_writer


  struct Diameter_computer
  {

    template <class Graph>
    unsigned operator()(const Graph& g)
    {
      std::vector<unsigned> components(boost::num_vertices(g));
      if (boost::connected_components(g, &components[0]) > 1)
 	  return std::numeric_limits<unsigned>::max();
      
      // Initialization
      typename boost::graph_traits <Graph>::vertex_iterator vi, vend;
      unsigned diameter = 0;      
      
      // For each vertex
      for (boost::tie(vi, vend) = boost::vertices(g); vi != vend; ++vi) {
	typename boost::graph_traits<Graph>::vertices_size_type d[boost::num_vertices(g)];
	std::fill_n(d, boost::num_vertices(g), 0);
    
	// Use BFS to compute the shortest path towards each of its neighbors
	boost::breadth_first_search
	  (g, *vi,
	   boost::visitor(boost::make_bfs_visitor
			  (boost::record_distances
			   (d, boost::on_tree_edge())
			   )
			  )
	   );
	
	for(unsigned i = 0; i < boost::num_vertices(g); i++)
	  {
	    // Record the maximum
	    if (d[i] > diameter) diameter = d[i];
	  }
      }
      return diameter;
    };
    
  };
  //end Diameter_computer
  
  typedef SBL::IO::T_Clustering_loader<Graph, Clustering> Graph_loader;
  
};//end Traits class 


#endif
