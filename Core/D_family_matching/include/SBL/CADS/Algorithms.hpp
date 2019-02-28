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
#ifndef _SBL_CADS_ALGORITHMS_HPP_
#define _SBL_CADS_ALGORITHMS_HPP_

#ifndef _BOOST_PROGRAM_OPTIONS_OPTIONS_DESCRIPTION_HPP_
#define _BOOST_PROGRAM_OPTIONS_OPTIONS_DESCRIPTION_HPP_
#include <boost/program_options/options_description.hpp>
#endif


/**
   \file Algorithms.hpp

   \brief Dynamic algorithms to solve the D Family matching problem on certain 
   class of bipartite graphs, namely Trees and Paths (yet to be implemented). 

   \author Frederic Cazals, Romain Tetley

   \details 

   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

#ifndef _SBL_CADS_GRAPH_SUPERSTRUCTURES_
#include <SBL/CADS/Graph_superstructures.hpp>
#endif

namespace SBL
{
  namespace CADS
  {

    template <class Graph>
    class T_Tree_solver;
         
    /**
       \sbl_add_package_internal_class{D_family_matching, 
       \class T_Tree_solver
       \brief A dynamic programming algorithm which solves the D family
       matching problem for trees.
       \details The graph must be weighted. 

       \tparam Graph Representation of a graph.

       }
    */   
    template <class Graph>
    class T_Tree_solver
    {

      //Types
      
    public:
  
      typedef T_Tree_solver<Graph>                                                Self;

      typedef T_Sub_graph<Graph>                                                  Sub_graph;

      typedef T_Tree<Graph>                                                       Tree;
      
      typedef typename boost::graph_traits<Graph>::vertex_descriptor              Graph_vertex;

      typedef typename boost::graph_traits<Graph>::edge_descriptor                Edge;

      typedef typename boost::property_map<Graph, boost::edge_weight_t>::type     Edge_weight_map;

      typedef typename std::pair<int, Sub_graph>                                  Result_map_element;
  
      typedef typename std::vector<Result_map_element>                            Result_map;

      
      //! \name Attributes
      //! @{
      
    private:

      //! A pointer to the graph 
      Graph* m_graph;

      //! The dynamic programing result map
      Result_map m_res_map;
      
      //! @}
      //! \name Constructors
      //! @{
      
    public:

      //! Initialize the pointer to the graph 
      T_Tree_solver(Graph* g) : m_graph(g) {};

      //! @}
      //! \name Functor
      //! @{

    public:

      //! A functor that computes a solution to the D family matching problem for a given
      //!  Tree t (that is a spanning tree on m_graph) and a parameter D.
      //! Returns a Sub_graph (which is the optimal constructed solution over the Tree)
      inline Sub_graph operator()(Tree& t, unsigned D);
      
      //! @}
      //! \name Command line options
      //! @{

    public:

      //! Just to add options on the command line
      inline boost::program_options::options_description add_options(void)const;
      
      //! @}
      //! \name Internal functions
      //! @{

    private:

      //! Sub function of the functor which treats one of the three cases from the
      //! dynamic programming algo. (Vertex v is not part of the solution)
      inline void ignore_vertex(Graph_vertex v, Tree& t, unsigned D);

      //! Sub function of the functor which treats one of the three cases from the
      //! dynamic programming algo. (vertex v is added to a new meta-cluster)
      inline void add_vertex_in_separate_meta_cluster(Graph_vertex v, Tree& t, unsigned D);

      //! Sub function of the functor which treats one of the three cases from the
      //! dynamic programming algo. (vertex v fuses with existing meta-clusters)
      inline void add_vertex_and_complete_meta_clusters(Graph_vertex v, Tree& t, unsigned D);

      //! Internal function allowing to merge sub-graphs (if they now belong to the same
      //! meta-cluster)
      inline void merge_sub_graphs(Sub_graph& g1, const Sub_graph& g2);

      //! Sub function of add_vertex_and_complete_meta_clusters, which finds the best solution
      //! rooted in s and adds it to the current best solution.
      inline void add_best_solution(Result_map_element& current_best,
				    Graph_vertex f, Graph_vertex s,  
				    unsigned i, unsigned D);

      //! Sub function of ignore_vertex which finds the best solution by ignoring vertex v. 
      inline unsigned get_best_score(Graph_vertex v, unsigned D);
      
      //! @}
      
    };//end class T_Tree_solver

    //Implementation

    template <class Graph>
    typename T_Tree_solver<Graph>::
    Sub_graph
    T_Tree_solver<Graph>::
    operator()(Tree& t, unsigned D)
    {
      // Initialize the dynamic programming table (note that we do so for all vertices in the graph to avoid problems with indices later on)
      unsigned num_vertices = boost::num_vertices(*this->m_graph);
      this->m_res_map.assign((D + 2) * num_vertices, std::make_pair(0, Sub_graph(this->m_graph)));
      
      //Initialize the b map
      std::map<Graph_vertex, int> b;
      for(typename std::vector<Graph_vertex>::iterator it = t.vertices.begin();
          it != t.vertices.end();
          it++)
        b.insert(std::make_pair(*it, 0));
      
      //Instantiate all the variables
      bool b_condition = true;
      
      //Run the algorithm on the spanning tree
      while(b_condition)
        {
          b_condition = false;
          for(typename std::vector<Graph_vertex>::iterator it = t.vertices.begin(); it != t.vertices.end(); it++)
            if(b[*it] == (t[*it].children).size())
              {
                // The vertex is not part of the final solution
                this->ignore_vertex(*it, t, D);
                
                // The vertex is added in a separate meta cluster
                this->add_vertex_in_separate_meta_cluster(*it, t, D);
                
                // The vertex is added and either fuses several meta clusters, or completes a single meta cluster
                this->add_vertex_and_complete_meta_clusters(*it, t, D);
                
                // update the b vector and condition
                b[t[*it].father]++;
                b[*it] = -1;
                b_condition = true;
              }
        }
      
      unsigned max_index = 1;
      for(unsigned i = 2; i < D + 2; i++)
        if(this->m_res_map[(D + 2) * t.root + i].first > this->m_res_map[(D + 2) * t.root + max_index].first)
          max_index = i;

      return this->m_res_map[(D + 2) * t.root + max_index].second;
    };
    
    
    template <class Graph>
    boost::program_options::options_description
    T_Tree_solver<Graph>::
    add_options(void)const
    {
      boost::program_options::options_description options;
      return options;
    };

    template <class Graph>
    void
    T_Tree_solver<Graph>::
    ignore_vertex(Graph_vertex v, Tree& t, unsigned D)
    {
      // For each of its children, we add the best possible score (and the corresponding sub graph)
      // the index (D + 2) * v + 0 corresponds to the case where the vertex v is ignored

      //This has not been processed, the sub graph should be empty
      assert((this->m_res_map[(D + 2) * v].second).compute_current_diameter() == 0);

      typename std::vector<Graph_vertex>::const_iterator it = (t[v].children).begin();
      for(; it != (t[v].children).end(); it++)
        {
          unsigned max_index = get_best_score(*it, D);
          
          //add the score
          this->m_res_map[(D + 2) * v].first += this->m_res_map[(D + 2) * (*it) + max_index].first;

          // for assert
          int d1 = (this->m_res_map[(D + 2) * v].second).compute_current_diameter();
          int d_added = (this->m_res_map[(D + 2) * (*it) + max_index].second).compute_current_diameter();

          // add the sub graph
          this->merge_sub_graphs(this->m_res_map[(D + 2) * v].second, this->m_res_map[(D + 2) * (*it) + max_index].second);

          //for assert
          int d2 = (this->m_res_map[(D + 2) * v].second).compute_current_diameter();

          //We have now updated the sub graph
          //The max diameter is the max of the previous two
          assert(d2 == std::max(d1, d_added));
          //We also check that the diameter condition isn't violated
          assert(d2 <= D);
        }
    };
    
    template <class Graph>
    void
    T_Tree_solver<Graph>::
    add_vertex_in_separate_meta_cluster(Graph_vertex v, Tree& t, unsigned D)
    {
      // In terms of score, adding a single vertex or not adding it at all is the same (here i = 1)
      this->m_res_map[(D + 2) * v + 1] = this->m_res_map[(D + 2) * v];

      // We add the vertex in the sub graph
      (this->m_res_map[(D + 2) * v + 1].second).add_vertex(v);

      int d = (this->m_res_map[(D + 2) * v + 1].second).compute_current_diameter();
      //The max diameter should be the same as without the vertex
      assert(d == (this->m_res_map[(D + 2) * v].second).compute_current_diameter());

      //check that the diameter condition isn't violated
      assert(d <= D);
    };

    template <class Graph>
    void
    T_Tree_solver<Graph>::
    add_vertex_and_complete_meta_clusters(Graph_vertex v, Tree& t, unsigned D)
    {
      Edge_weight_map ewm = boost::get(boost::edge_weight, *m_graph);
      //Result_map_element current_best; // = std::make_pair(0, Sub_graph(this->m_graph));
  
      // i = 0 and i = 1  have already been treated
      for(unsigned i = 2; i < D + 2; i++)
        {
          if(t[v].children.size() == 0)
            this->m_res_map[(D + 2) * v + i] = this->m_res_map[(D + 2) * v + 1]; 
          typename std::vector<Graph_vertex>::const_iterator it = (t[v].children).begin();
          for(; it != (t[v].children).end(); it++)
            {
              //reinitialize the solution
              Result_map_element current_best = std::make_pair(0, Sub_graph(this->m_graph));

              assert(boost::edge(v, *it, *(this->m_graph)).second);
              Edge e = boost::edge(v, *it, *(this->m_graph)).first;

              //first look at all the other children
              typename std::vector<Graph_vertex>::const_iterator jt = (t[v].children).begin();
              for(; jt != (t[v].children).end(); jt++)
                {
                  // we check the other children
                  if(jt == it) continue;
                  this->add_best_solution(current_best, v, *jt, i, D);	      
                }

              //to make sure the diameter condition won't be violated
              assert((current_best.second).compute_current_diameter() <= D);

              //insert the edge v -- (*it)
              (current_best.second).add_edge(e);

              // update the current best score 
              current_best.first += (this->m_res_map[(D + 2) * (*it) + i - 1].first + ewm(e));

              //if this is not the best result, continue
              if(current_best.first <= this->m_res_map[(D + 2) * v + i].first) continue;

              //merge the solution graphs (only if this solution is the current best)
              this->merge_sub_graphs(current_best.second, this->m_res_map[(D + 2) * (*it) + i - 1].second);
              this->m_res_map[(D + 2) * v + i] = current_best;
            }
        }
    }
  
    template <class Graph>
    void
    T_Tree_solver<Graph>::
    merge_sub_graphs(Sub_graph& g1, const Sub_graph& g2)
    {
      // We add all vertices and edges from g2 that aren't in g1
      // (everything is done within the sub graph class)

      // get the edges
      std::vector<Edge> g2_edges;
      g2.get_edges(std::back_inserter(g2_edges));
      
      std::vector<Graph_vertex> g2_vertices; 
      g2.get_vertices(std::back_inserter(g2_vertices));

      //DEBUG
      int d1 = g1.compute_current_diameter();
      int d2 = g2.compute_current_diameter();

      // add the vertices
      for(typename std::vector<Graph_vertex>::iterator it = g2_vertices.begin();
          it != g2_vertices.end();
          it++)
        g1.add_vertex(*it);

      // add the edges
      for(typename std::vector<Edge>::iterator it = g2_edges.begin();
          it != g2_edges.end();
          it++)
        g1.add_edge(*it);

      int d1_after = g1.compute_current_diameter();
      assert((d1_after <= (d1+d2)));

    }

    template <class Graph>
    void
    T_Tree_solver<Graph>::
    add_best_solution(Result_map_element& current_best,
                      Graph_vertex f, Graph_vertex s, 
                      unsigned i, unsigned D)
    {
      
      Edge_weight_map ewm = boost::get(boost::edge_weight, *m_graph);
      
      // We will need a buffer element
      Result_map_element buffer = std::make_pair(-1, Sub_graph(this->m_graph));
      
      // We look at all the solutions not involving the edge (f -- s)
      // Here the policy is to always have a vertex in solution (even in a different meta-cluster)
      // so j = 1
      for(unsigned j = 1; j < D + 2; j++)
        if(this->m_res_map[s * (D + 2) + j].first > buffer.first)
          buffer = this->m_res_map[s * (D + 2) + j];
      
      // We look at all the solutions involving the edge (f -- s)
      for(unsigned j = 1; j <= std::min((D + 2 - i - 1), i - 1); j++) //XRT: WRITTEN LIKE THIS TO BE EXPLICIT
        {
          
          if(!(this->m_res_map[s * (D + 2) + j].second).has_vertex(s)) continue;
          
          assert(boost::edge(f, s, *(this->m_graph)).second);
          Edge e = boost::edge(f, s, *(this->m_graph)).first;
          
          if(this->m_res_map[s * (D + 2) + j].first + ewm(e) > buffer.first)
            {
              buffer = this->m_res_map[s * (D + 2) + j];

              //DEBUG
              int d1 = (buffer.second).compute_current_diameter();

              buffer.first += ewm(e);
              (buffer.second).add_edge(e);

              int d2 = (buffer.second).compute_current_diameter();

              assert(d1 <= D);
              assert((d2 <= d1 + 1));
              assert((d2 <= D));
            }
        }
      

      //update the current_best
      current_best.first += buffer.first;
      this->merge_sub_graphs(current_best.second, buffer.second);
    };
    
    template <class Graph>
    unsigned
    T_Tree_solver<Graph>::
    get_best_score(Graph_vertex v, unsigned D)
    {
      unsigned max_index = 1;
      
      //i = 0 and i = 1 are special cases thus the D + 2
      for(unsigned i = 2; i < D + 2; i++) 
        if(this->m_res_map[v * (D + 2) + i].first > this->m_res_map[v * (D + 2) + max_index].first)
          max_index = i;
      
      return max_index;
    };
    
  }//end namespace CADS
  
}//end namespace SBL

#endif
