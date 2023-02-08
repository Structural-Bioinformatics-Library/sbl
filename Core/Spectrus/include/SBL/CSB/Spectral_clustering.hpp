// Copyright (c) 2008-2018 Inria Sophia Antipolis - Méditerranée (France).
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
//                 Edoardo Sarti  <edoardo.sarti@inria.fr>
//                
//                

#ifndef _SBL_SPECTRAL_CLUSTERING_HPP_
#define _SBL_SPECTRAL_CLUSTERING_HPP_

#include <boost/graph/graph_traits.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/dijkstra_shortest_paths.hpp>
#include <boost/property_map/property_map.hpp>

// Implementation of the method by Ng, Jordan et al:
// On Spectral Clustering: Analysis and an algorithm, NeurIPS 2001

// An edge weighted graph for which we can compute vertex degrees, and therefore
// the matrices D and W -- whence L and L_s

// Steps
// 1. compute symmetryc laplacian
// 2. find lowest eigenvalues and associated eigenvectors
// 3. normalise the top k vectors
// 4. clustering: k-means on S^k as a first attempt
// 5. deliver clusters


using namespace boost;

/* DESIGN ATTEMPT WITH PROPERTY MAPS 
//https://valelab4.ucsf.edu/svn/3rdpartypublic/boost/libs/graph/doc/quick_tour.html
// https://www.boost.org/doc/libs/1_55_0/libs/graph/doc/PropertyTag.html
// vertex prop: index of a.a. and generalized degree
typedef boost::property<boost::vertex_index_t, unsigned,
			boost::property<boost::vertex_degree_t, double> >   Vertex_property; 
// Edge prop: weight
typedef boost::property<boost::edge_weight_t, double>    Edge_property;

// Graph
typedef boost::adjacency_list <vecS, vecS, undirectedS,  Vertex_property, Edge_property> SC_graph_type;

// property maps for vertices and edges

typedef property_map<SC_graph_type, vertex_index_t>::type   SCG_vertex_index_pmap;
typedef property_map<SC_graph_type, vertex_degree_t>::type SCG_vertex_degree_pmap;
typedef property_map<SC_graph_type, edge_weight_t>::type   SCG_edge_weight_pmap;

HOWEVER, problem with the property vertex_index: impossible to set it: not an lvalue
 // KO FOR THE vertex_index_t PROPERTY
  v1 = add_vertex(g);   
  vi_pm[v1] = 0; 
  boost::put(vi_pm, v1, 0);

  // OK FOR THE vertex_degree_t PROPERTY
  SCG_vertex_degree_pmap vd_pm = get(vertex_degree_t(), g);  
  boost::put(vertex_degree_t(), g, v1, 2);  vd_pm[v1]=2;

=> interplay with the vecS / listS type????
=> switching to bundled properties, which are easier to use
*/


// Spectral clustering graph type: design with bundled properties
// https://www.boost.org/doc/libs/1_55_0/libs/graph/doc/bundles.html
struct  Vertex_props{
  unsigned index;
  double degree;
};
struct  Edge_props{
  double weight;
};
typedef boost::adjacency_list <vecS, vecS, undirectedS,  Vertex_props, Edge_props> SC_graph_type;

typedef graph_traits<SC_graph_type>::vertex_descriptor  SCG_vertex;
typedef graph_traits<SC_graph_type>::edge_descriptor    SCG_edge;

typedef graph_traits<SC_graph_type>::vertex_iterator     SCG_vertex_iterator;
typedef graph_traits<SC_graph_type>::adjacency_iterator  SCG_aadjacency_iterator;
typedef graph_traits<SC_graph_type>::edge_iterator       SCG_edge_iterator;
typedef graph_traits<SC_graph_type>::out_edge_iterator   SCG_out_edge_iterator;

typedef graph_traits<SC_graph_type>::adjacency_iterator SCG_incident_vertices_iterator;
typedef graph_traits<SC_graph_type>::out_edge_iterator  SCG_incident_edges;

//i===============================================================================

// Constraints the graph type must provide:
// Vertices: index, weight/degree as property
template <class GraphType>
class T_Spectral_clustering{
public:
  typedef GraphType Graph_type;

private:
  Graph_type m_graph;
  double m_volume; // sum of the (generalized) degree of all verices

public:
  void compute_degrees_and_graph_volume();
  void compute_symmetric_laplacian();
  
public:
  T_Spectral_clustering(Graph_type& g) : m_graph(g) {}
  
  // for a fixed value of the num of clusters k
  void cluster(unsigned k);
  // estimate best k from the Elbow curve
  unsigned best_k_from_elbow_curve();
  // cluster for all values of k in the range low_k, high_k
  void cluster_for_k_in_range(unsigned low_k, unsigned high_k);
};


// Compute the generalized degree of each vertex and the volume of the graph
template <class GraphType>
void T_Spectral_clustering<GraphType>::compute_degrees_and_graph_volume()
{  
  unsigned N = num_vertices(m_graph);
  
  SCG_vertex_iterator vi, vi_end;
  for (boost::tie(vi, vi_end) = boost::vertices(m_graph); vi != vi_end; ++vi) {
    std::cout << "Vertex descriptor #" << *vi  << " degree:" << boost::degree(*vi, m_graph);

    SCG_incident_edges ei, ei_end;
    double v_degree = 0.;
    for (boost::tie(ei, ei_end) = out_edges(*vi, m_graph); ei != ei_end; ++ei){
      v_degree += m_graph[ *ei ].weight;
    }
    m_graph[*vi].degree = v_degree;
    m_volume += v_degree;
    
    std::cout << m_graph[*vi].index << " " << m_graph[*vi].degree << "\n";
  }
   std::cout << "Graph volume: " << m_volume << "\n";
}





#endif
