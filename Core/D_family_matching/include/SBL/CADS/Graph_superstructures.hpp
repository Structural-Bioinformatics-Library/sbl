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
#ifndef _SBL_CADS_SUPERSTRUCTURES_HPP_
#define _SBL_CADS_SUPERSTRUCTURES_HPP_

/**
   \file Graph_superstructures.hpp

   \brief Classes designed to represent particular types of graphs (namely trees and non-induced sub-graphs) based on boost::graph 

   \author Frederic Cazals, Romain Tetley

   \details 

   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_GRAPH_BREADTH_FIRST_SEARCH_HPP_
#define _BOOST_GRAPH_BREADTH_FIRST_SEARCH_HPP_
#include <boost/graph/breadth_first_search.hpp>
#endif

#ifndef _BOOST_GRAPH_VISITORS_HPP_
#define _BOOST_GRAPH_VISITORS_HPP_
#include <boost/graph/visitors.hpp>
#endif

namespace SBL
{
  namespace CADS
  {

    template <class Graph>
    struct T_Tree;

    template <class Graph>
    class T_Sub_graph;
             
    /**
       \sbl_add_package_internal_class{D_family_matching, 
       \class T_Tree
       \brief A superstructure over the Graph used to represent trees. 
       \tparam Graph Representation of a graph.

       }
    */   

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
      
    }; //end class T_Tree

    
    /**
       \sbl_add_package_internal_class{D_family_matching, 
       \class T_Sub_graph
       \brief A superstructure over the Graph used to represent non-induced sub-graphs. 
       \tparam Graph Representation of a graph.

       }
    */   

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
  

      //! Sub graph vertex property (wee link it to the vertex it represents in the Graph) 
      struct Sub_vertex_property
      {
        Graph_vertex parent_vertex;
      };

      //! The basic sub-graph type is defined using boost::graph
      typedef boost::adjacency_list<boost::vecS, 
				    boost::vecS, 
				    boost::undirectedS,
				    Sub_vertex_property,
				    Edge_weight_property> Sub_graph_type;
  
      typedef typename Sub_graph_type::vertex_descriptor  Sub_graph_vertex;
  
      typedef typename Sub_graph_type::edge_descriptor    Sub_graph_edge;
  
      //! A map from the graph vertices to the sub graph vertices
      typedef std::map<Graph_vertex, Sub_graph_vertex>    Sub_vertex_map;

      //! \name Attributes
      //! @{
  
    private:
      
      //! A pointer to the original graph
      Graph* m_graph;

      //! The sub-graph itself
      Sub_graph_type m_sub_graph;

      //! The map from the original vertices to the new vertices
      Sub_vertex_map m_map;
          
      //! @}
      //! \name Constructors
      //! @{
      
    public:

      T_Sub_graph(Graph& g) : m_graph(&g) {};
    
      T_Sub_graph(Graph* g = NULL) : m_graph(g) {};

      T_Sub_graph(const Sub_graph& other)  
      {
        this->m_graph = other.m_graph;

        std::vector<Graph_vertex> other_vertices;
        other.get_vertices(std::back_inserter(other_vertices));
        for(typename std::vector<Graph_vertex>::iterator it = other_vertices.begin();
            it != other_vertices.end();
            it++)
          this->add_vertex(*it);

        std::vector<Graph_edge> other_edges;
        other.get_edges(std::back_inserter(other_edges));
        for(typename std::vector<Graph_edge>::iterator it = other_edges.begin();
            it != other_edges.end();
            it++)
          this->add_edge(*it);
      };
      
      //! @}
      //! \name Operator
      //! @{

    public:

      //! Overloading the [] operator allows us to operate only on the original graph vertices
      Vertex_property& operator[](Graph_vertex v) 
      {
        return (*this->m_graph)[v];
      };
      
      //! @}
      //! \name Accessors
      //! @{

    public:

      //! Returns the number of vertices in the Sub graph
      unsigned num_vertices()
      {
        return boost::num_vertices(this->m_sub_graph);
      };

      //! Check if the sub-graph contains a certain vertex
      bool has_vertex(Graph_vertex v) const
      {
        return (this->m_map.find(v) != this->m_map.end());
      };

      //! Returns the degree of v in the sub-graph
      unsigned get_degree(const Graph_vertex& v)
      {
        return boost::out_degree(this->m_map[v], this->m_sub_graph);
      };

      //! Returns the adjacent vertices of u in the sub-graph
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
      
      //! Add a connected component (given as a vector of vertices)
      void add_connected_component(const std::vector<Graph_vertex>& cc)
      {
        typename std::vector<Graph_vertex>::const_iterator vi_one, vi_two;
        for(vi_one = cc.begin(); vi_one != cc.end(); vi_one++)
          for(vi_two = cc.begin(); vi_two != cc.end(); vi_two++)
            {
              //For all edges, if they are in the parent graph, add them in the sub-graph.
              if(boost::edge(*vi_one, *vi_two, *this->m_graph).second)
                this->add_edge(boost::edge(*vi_one, *vi_two, *this->m_graph).first);
            }
      };

      //! Returns the vertices of the sub-graph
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

      //! Returns the edges of the sub-graph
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


      //! Return the connected components of the sub-graph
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
      
      //! Return the max degree of the sub-graph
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
      
      
      //! @}
      //! \name Modifiers
      //! @{

    public:

      //! Add a vertex to the Sub-graph
      void add_vertex(Graph_vertex v)
      {
        if(this->m_map.find(v) == this->m_map.end())
          {
            Sub_graph_vertex sv = boost::add_vertex(this->m_sub_graph);
            m_sub_graph[sv].parent_vertex = v;
            //m_sub_graph[sv].rank = (*this->m_graph)[v].part;
            this->m_map.insert(std::make_pair(v, sv));
          }
      };
      
      //! Add a vertex and its induced edges 
      void add_vertex_with_induced_edges(Graph_vertex v)
      {
        this->add_vertex(v);
        this->add_induced_edges(v);
      };
      
      //! Scans the neighborhood of v in the sub-graph and adds any induced edges.
      void add_induced_edges(Graph_vertex v)
      {
        assert(this->m_map.find(v) != this->m_map.end());
        typename boost::graph_traits <Graph>::adjacency_iterator vi, vend;
        boost::tie(vi, vend) = boost::adjacent_vertices(v, *this->m_graph);
        for(; vi != vend; vi++)
          if(this->m_map.find(*vi) != this->m_map.end())
            this->add_edge(v, *vi);
      };
      
      //! Add an edge to the sub-graph (adds the vertices if necessary)
      void add_edge(Graph_edge e)
      {
        Graph_vertex u = boost::source(e, *this->m_graph);
        Graph_vertex v = boost::target(e, *this->m_graph);
        this->add_vertex(u);
        this->add_vertex(v);
        this->add_edge(u, v);
      };
      
      //! Adds an edge between u and v in the sub-graph (assumes it exists in the graph)
      void add_edge(Graph_vertex u, Graph_vertex v)
      {
        assert((this->m_map.find(u) != this->m_map.end()) && (this->m_map.find(v) != this->m_map.end()));
        assert(boost::edge(u, v, *this->m_graph).second);
        Graph_edge e = boost::edge(u, v, *this->m_graph).first;
        Edge_weight_map ewm = boost::get(boost::edge_weight, *this->m_graph);
        
        Sub_graph_vertex su = this->m_map[u];
        Sub_graph_vertex sv = this->m_map[v];
        if(!boost::edge(su, sv, this->m_sub_graph).second)
          boost::add_edge(su, sv, ewm(e), this->m_sub_graph);
      };
      
      //! Add the "free" edges (the ones in the original graph that haven't been considered and do not fuse two connected components in the sub-graph).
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

      //! Return the score of the current sub-graph (weights of the connected-components)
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

      int compute_current_diameter() const
      {
        std::vector<Sub_graph_vertex> p(boost::num_vertices(this->m_sub_graph));
        std::vector<unsigned> w(boost::num_edges(this->m_sub_graph), 1);
        typename boost::graph_traits <Sub_graph_type>::vertex_iterator vi, vend;
        unsigned diameter = 0;
        
        for (boost::tie(vi, vend) = boost::vertices(this->m_sub_graph); vi != vend; ++vi)
          {
          typename boost::graph_traits<Sub_graph_type>::vertices_size_type d[boost::num_vertices(this->m_sub_graph)];
          std::fill_n(d, boost::num_vertices(this->m_sub_graph), 0);
    
          boost::breadth_first_search
            (this->m_sub_graph, *vi,
             boost::visitor(boost::make_bfs_visitor
                            (boost::record_distances
                             (d, boost::on_tree_edge())
                             )
                            )
             );
          
          for(unsigned i = 0; i < boost::num_vertices(this->m_sub_graph); i++)
            {
              if (d[i] > diameter) diameter = d[i];
            }
          }
        
        return diameter; 
      };

      //XRT: Maybe re-write this properly
      // void print_sub_graph(std::ofstream& out)
      // {
      // 	Vertex_writer vw(this->m_sub_graph);
      // 	Edge_weight_writer eww(this->m_sub_graph);
      // 	boost::write_graphviz(out, this->m_sub_graph, vw, eww);   
      // };

      //! @}
    
    };

  }//end namespace CADS
}// end namespace SBL
#endif
