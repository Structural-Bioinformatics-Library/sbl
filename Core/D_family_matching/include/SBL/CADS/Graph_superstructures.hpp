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
//                 Romain Tetley <romain.tetley@inria.fr>
//                
//
#ifndef _SUB_GRAPH_HPP
#define _SUB_GRAPH_HPP

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#include <boost/graph/visitors.hpp>
#include <boost/graph/breadth_first_search.hpp>
#include <boost/graph/connected_components.hpp>
#include <boost/graph/kruskal_min_spanning_tree.hpp>





template <class Graph>
struct T_Tree
{
public:
  
  typedef T_Tree<Graph>                        Tree;

  typedef typename Graph::vertex_descriptor    Graph_vertex;

  typedef typename Graph::edge_descriptor      Graph_edge;
      
  struct Tree_vertex
  {
    
    Graph_vertex father;
    
    std::vector<Graph_vertex> children;
    
    Tree_vertex() {};
    
    Tree_vertex(Graph_vertex f) : father(f) {}; 
    
    Tree_vertex(const Tree_vertex& other)
    {
      this->father = other.father;
      std::copy(other.children.begin(), other.children.end(), std::back_inserter(this->children));
    };
    
    void set_father(Graph_vertex father){this->father = father; }
  };
  
  typedef typename std::map<Graph_vertex, Tree_vertex>                        Tree_map;

public:

  Graph_vertex root;

  std::vector<Graph_vertex> vertices;

  Tree_map t;

public:
  
  Tree_vertex& operator[](Graph_vertex u) {return t[u]; };
  
  void insert(Graph_vertex v) {vertices.push_back(v); t.insert(std::make_pair(v, Tree_vertex(v))); };   

}//end class T_Tree
  

template <class Graph>
class T_Sub_graph
{

public:

  typedef T_Sub_graph<Graph>                                                Sub_graph;

  typedef typename Graph::vertex_descriptor                                 Graph_vertex;

  typedef typename Graph::edge_descriptor                                   Graph_edge;

  typedef typename Graph::vertex_property_type                              Vertex_property;

  typedef typename Graph::edge_property_type                                Edge_weight_property;
  
  typedef typename boost::property_map<Graph, boost::edge_weight_t>::type   Edge_weight_map;
  

  // All the necessary definitions for a subgraph
  struct Sub_vertex_property
  {
    Graph_vertex parent_vertex;

    unsigned rank;
  };
  
  typedef boost::adjacency_list<boost::vecS, 
				boost::vecS, 
				boost::undirectedS,
				Sub_vertex_property,
				Edge_weight_property> Sub_graph_type;
  
  typedef typename Sub_graph_type::vertex_descriptor  Sub_graph_vertex;
  
  typedef typename Sub_graph_type::edge_descriptor    Sub_graph_edge;
  
  //! A map from the graph vertices to the sub graph vertices
  typedef std::map<Graph_vertex, Sub_graph_vertex>    Sub_vertex_map;
  
  // Writer for the main graph
  class Vertex_writer
  {
    
  private:

    Sub_graph_type m_g;
    
  public:
    Vertex_writer(Sub_graph_type g) : m_g(g) {}
    
    template <class Vertex>
    void operator()(std::ostream& out, const Vertex& v) const
    {
      out << "subgraph cluster_" << m_g[v].rank << "{" << std::endl << v << "[label=\" Id: " << m_g[v].parent_vertex << "\"]" << std::endl << "}";   
    }
  };
    
  
  class Edge_weight_writer
  {
    
  private:
    Edge_weight_map m_ewm;
    Sub_graph_type m_g;
    
  public:
    Edge_weight_writer(Sub_graph_type g) : m_g(g) {m_ewm = boost::get(boost::edge_weight, g); }
    
    template <class Edge>
    void operator()(std::ostream& out, const Edge& e) const
    {
      Graph_vertex u = boost::source(e, m_g);
      Graph_vertex v = boost::target(e, m_g);
      out << "[label=\"" << m_ewm(e) << "\"]";
    }
    
  };   
    
private:

    //! A pointer to the original graph
    Graph* m_graph;

    //! The sub-graph itself
    Sub_graph_type m_sub_graph;

    //! The map from the original vertices to the new vertices
    Sub_vertex_map m_map;
    
  public:
    
    T_Sub_graph(Graph& g) : m_graph(&g) {};
    
    T_Sub_graph(Graph* g = NULL) : m_graph(g) {};

    T_Sub_graph(const Sub_graph& other)  
    {
      this->m_graph = other.m_graph;
      std::vector<Graph_edge> other_edges;
      other.get_edges(std::back_inserter(other_edges));
      for(typename std::vector<Graph_edge>::iterator it = other_edges.begin();
	  it != other_edges.end();
	  it++)
	this->add_edge(*it);
    };
    
    Vertex_property& operator[](Graph_vertex v) 
    {
      return (*this->m_graph)[v];
    };


    unsigned num_vertices()
    {
      return boost::num_vertices(this->m_sub_graph);
    };
  
    void add_vertex(Graph_vertex v)
    {
      if(this->m_map.find(v) == this->m_map.end())
	{
	  Sub_graph_vertex sv = boost::add_vertex(this->m_sub_graph);
	  m_sub_graph[sv].parent_vertex = v;
	  m_sub_graph[sv].rank = (*this->m_graph)[v].part;
	  this->m_map.insert(std::make_pair(v, sv));
	}
    };

    bool has_vertex(Graph_vertex v) const
    {
      return (this->m_map.find(v) != this->m_map.end());
    };

    void add_vertex_with_induced_edges(Graph_vertex v)
    {
      this->add_vertex(v);
      this->add_induced_edges(v);
    };

    void add_induced_edges(Graph_vertex v)
    {
      assert(this->m_map.find(v) != this->m_map.end());
      typename boost::graph_traits <Graph>::adjacency_iterator vi, vend;
      boost::tie(vi, vend) = boost::adjacent_vertices(v, *this->m_graph);
      for(; vi != vend; vi++)
	if(this->m_map.find(*vi) != this->m_map.end())
	  this->add_edge(v, *vi);
    };

    void add_edge(Graph_edge e)
    {
      Graph_vertex u = boost::source(e, *this->m_graph);
      Graph_vertex v = boost::target(e, *this->m_graph);
      this->add_vertex(u);
      this->add_vertex(v);
      this->add_edge(u, v);
    };

    void add_edge(Graph_vertex u, Graph_vertex v)
    {
      assert((this->m_map.find(u) != this->m_map.end()) & (this->m_map.find(v) != this->m_map.end()));
      assert(boost::edge(u, v, *this->m_graph).second);
      Graph_edge e = boost::edge(u, v, *this->m_graph).first;
      Edge_weight_map ewm = boost::get(boost::edge_weight, *this->m_graph);
	
      Sub_graph_vertex su = this->m_map[u];
      Sub_graph_vertex sv = this->m_map[v];
      if(!boost::edge(su, sv, this->m_sub_graph).second)
	boost::add_edge(su, sv, ewm(e), this->m_sub_graph);
    };
    
    template <class OutputIterator>
    void get_adjacent_vertices(Graph_vertex u, OutputIterator out) 
    {
      
      typename boost::graph_traits <Sub_graph_type>::adjacency_iterator vi, vend;
      boost::tie(vi, vend) = boost::adjacent_vertices(this->m_map[u], this->m_sub_graph);
      for(; vi != vend; vi++)
	{
	  *out = this->m_sub_graph[*vi].parent_vertex;
	  out++;
	}
    };

    unsigned get_degree(const Graph_vertex& v)
    {
      return boost::out_degree(this->m_map[v], this->m_sub_graph);
    };

    
    template <class OutputIterator>
    void get_vertices(OutputIterator out) const
    {
      
      typename boost::graph_traits <Sub_graph_type>::vertex_iterator vi, vend;
      boost::tie(vi, vend) = boost::vertices(this->m_sub_graph);
      for(; vi != vend; vi++)
	{
	  *out = this->m_sub_graph[*vi].parent_vertex;
	  out++;
	}
    };

    template <class OutputIterator>
    void get_edges(OutputIterator out) const
    {
      typename boost::graph_traits <Sub_graph_type>::edge_iterator ei, eend;
      boost::tie(ei, eend) = boost::edges(this->m_sub_graph);
      for(; ei != eend; ei++)
	{
	  Graph_vertex u = this->m_sub_graph[boost::source(*ei, this->m_sub_graph)].parent_vertex;
	  Graph_vertex v = this->m_sub_graph[boost::target(*ei, this->m_sub_graph)].parent_vertex;
	  assert(boost::edge(u, v, *this->m_graph).second);
	  *out = boost::edge(u, v, *this->m_graph).first;
	  out++;
	}
    };

    unsigned compute_current_score() const
    {
      std::vector<Graph_edge> edges;
      unsigned score = 0;
      //const Edge_weight_map& ewm = boost::get(boost::edge_weight, *this->m_graph);
      this->get_edges(std::back_inserter(edges));
      for(typename std::vector<Graph_edge>::iterator it = edges.begin();
	  it != edges.end();
	  it++)
	score += boost::get(boost::edge_weight, *this->m_graph, *it);
      return score;
    };

    template <class OutputIterator>
    unsigned get_connected_components(OutputIterator out) const
    {
      //Compute the cc
      std::vector<unsigned> components(boost::num_vertices(this->m_sub_graph));
      unsigned num_components = boost::connected_components(this->m_sub_graph, &components[0]);

      //Preapre the output
      std::vector<std::vector<Graph_vertex> > cc;
      cc.assign(num_components, std::vector<Graph_vertex>());

      // Instantiate the components correctly
      typename boost::graph_traits <Graph>::vertex_iterator vi, vend;
      for (boost::tie(vi, vend) = boost::vertices(this->m_sub_graph);
	   vi != vend;
	   vi++)
	cc[components[*vi]].push_back(this->m_sub_graph[*vi].parent_vertex);

      // Instantiate the output
      for(unsigned i = 0; i < num_components; i++)
	{
	  *out = cc[i];
	  out++;
	}
      
      return num_components;
    };

  void add_free_edges()
    {
      std::vector<std::vector<Graph_vertex> > cc;
      unsigned num_components = this->get_connected_components(std::back_inserter(cc));
      for(unsigned i = 0; i < num_components; i++)
	for(typename std::vector<Graph_vertex>::iterator it = cc[i].begin();
	    it != cc[i].end(); it++)
	  for(typename std::vector<Graph_vertex>::iterator jt = cc[i].begin();
	      jt != cc[i].end(); jt++)
	    if(boost::edge(*it, *jt, *this->m_graph).second)
	      this->add_edge(boost::edge(*it, *jt, *this->m_graph).first);
    };


  unsigned get_max_degree()
  {
    unsigned max_degree = 0;
    std::vector<Graph_vertex> vertices;
    this->get_vertices(std::back_inserter(vertices));
    
    for(typename std::vector<Graph_vertex>::iterator it = vertices.begin();
	it != vertices.end();
	it++)
      if(this->get_degree(*it) > max_degree)
	max_degree = this->get_degree(*it);
    return max_degree;
  };

  void print_sub_graph(std::ofstream& out)
  {
    Vertex_writer vw(this->m_sub_graph);
    Edge_weight_writer eww(this->m_sub_graph);
    boost::write_graphviz(out, this->m_sub_graph, vw, eww);   
  };
    
};

#endif
