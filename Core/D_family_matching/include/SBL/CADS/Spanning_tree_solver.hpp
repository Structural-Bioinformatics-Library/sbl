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
#ifndef _SBL_CADS_SPANNING_TREE_SOLVER_HPP_
#define _SBL_CADS_SPANNING_TREE_SOLVER_HPP_


/**
   \file Spanning_tree_solver.hpp

   \brief Heuristic solver for the D-Family-matching problem

   \author Frederic Cazals, Tom Dreyfus and Romain Tetley

   \details Builds a spanning tree over the connected components of the graph and computes a solution over the spanning tree. 
   The design very much follows that of the algorithm found in the paper: 
   While(not stop condition) compute a new solution and add it to the solution space. Keep the best solution. 

   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

#include <queue>

#include <iostream>

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif


#ifndef _BOOST_RANDOM_VARIATE_GENERATOR_HPP_
#define _BOOST_RANDOM_VARIATE_GENERATOR_HPP_
#include <boost/random/variate_generator.hpp>
#endif

#ifndef _BOOST_RANDOM_MERSENNE_TWISTER_HPP_
#define _BOOST_RANDOM_MERSENNE_TWISTER_HPP_
#include <boost/random/mersenne_twister.hpp>
#endif


#ifndef _BOOST_RANDOM_UNIFORM_INT_DISTRIBUTION_HPP_
#define _BOOST_RANDOM_UNIFORM_INT_DISTRIBUTION_HPP_
#include <boost/random/uniform_int_distribution.hpp>
#endif


namespace SBL
{
  namespace CADS
  {


    template <class Graph, 
	      class StopCondition,
	      class SpanningTreeGenerator,
	      class Algorithm>
    class T_Spanning_tree_solver; 
         
    /**
       \sbl_add_package_internal_class{D_family_matching, 
       \class T_Spanning_tree_solver
       \brief A heuristic algorithm to solve the D-Family-matching problem by using spanning trees. 
       \details The graph must be weighted. 

       \tparam Graph Representation of the intersection graph.
       \tparam StopCondition A functor to compute if the stop condition is met. Also provides the definitions of the Solution space (which is inherent to a particular stop condition).
       \tparam SpanningTreeGenerator A method to generate a spanning tree over a connected component of the intersection graph
       \tparam Algorithm The algorithm to solve the D-Family-matching problem over a tree. 
       }
    */   

    template <class Graph, 
	      class StopCondition,
	      class SpanningTreeGenerator,
	      class Algorithm>
    class T_Spanning_tree_solver
    {

      //Types
      
    public:
  
      typedef SpanningTreeGenerator                                               ST_computer;

      typedef StopCondition                                                       SC_computer;
  
      typedef T_Spanning_tree_solver<Graph, SC_computer, ST_computer, Algorithm>  Self;
  
      typedef typename boost::graph_traits<Graph>::vertex_descriptor              Graph_vertex;

      typedef typename boost::graph_traits<Graph>::edge_descriptor                Edge;

      typedef typename boost::property_map<Graph, boost::edge_weight_t>::type     Edge_weight_map;

      typedef typename Algorithm::Sub_graph                                       Sub_graph;
  
      typedef typename Algorithm::Tree                                            Tree;

      typedef typename SC_computer::Solution_space                                Solution_type;

      typedef std::vector<Sub_graph>                                              Results;

      //! \name Attributes
      //! @{

    private:

      //! A pointer to the intersection graph.
      Graph* m_graph;

      //! The result map (contains sub-graphs which are solutions). 
      Results m_res_map;

      //! The current best score
      unsigned m_best_score;

      //! A functor to generate a spanning tree over a connected component of the
      //  intersection graph.
      ST_computer m_spanning_tree_generator;

      //! A functor to compute if the stop condition is met. 
      SC_computer m_stop_condition;

      //! A functor to compute a D-Family-matching over a tree
      Algorithm m_solver;

      //! The current best result. 
      Sub_graph m_final_result;
            
      //! @}
      //! \name Constructors
      //! @{

    public:

      //! The best score is always initialized at 0.
      T_Spanning_tree_solver() {this->m_best_score = 0; };
  
      T_Spanning_tree_solver(Graph* g) : m_graph(g), m_spanning_tree_generator(g), m_solver(g) {this->m_best_score = 0; };

      T_Spanning_tree_solver(const Self& other)
      {
        this->m_best_score = 0;
        this->m_graph = other.m_graph;
        this->m_res_map = other.m_res_map;
        this->m_spanning_tree_generator = other.spanning_tree_generator;
        this->m_stop_condition = other.m_stop_condition;
        this->m_solver = other.m_solver;
      };
  
      //! @}
      //! \name Functor
      //! @{
      
    public:
      
      //! A functor to solve the D-Family-matching problem using the heuristic algorithm on the given intersection graph m_graph. Updates the graph if required.
      inline unsigned operator()(unsigned D, Solution_type& solutions);
      
      //! @}
      //! \name Command line options
      //! @{

    public:

      //! Just to add options on the command line
      inline boost::program_options::options_description add_options(void) const;
      
      //! @}
      //! \name Internal functions
      //! @{
  
    private:

      //! Find a solution for D and append it to the solution space
      inline void find_solution(unsigned D, Solution_type& solution_space);
      
      //! Get the connected component component_index as a vector of graph vertices.
      inline void get_component(const std::vector<unsigned>& components,
				std::vector<Graph_vertex>& component,
				unsigned component_index);

      //! Update the graph and solution space
      inline void update_graph_and_solution(const Results& component_results,
					    Solution_type& solution_space, unsigned D);

      //! Update the graph
      inline void update_graph(const Results& component_results);

      //! Create a rooted spanning tree
      inline void create_rooted_spanning_tree(std::vector<Graph_vertex> connected_component, Tree& t);

      //! Merge two sub-graphs (used to keep track of the solutions dynamically).
      inline void merge_sub_graphs(Sub_graph& g1, const Sub_graph& g2);

      //! @}
    
    };//end class T_Spanning_tree_solver

    //Implementation

    template <class Graph, class StopCondition, class SpanningTreeGenerator, class Algorithm>
    unsigned
    T_Spanning_tree_solver<Graph, StopCondition, SpanningTreeGenerator, Algorithm>::
    operator()(unsigned D, Solution_type& solutions)
    {
      // unsigned seed = time(NULL);
      // std::cout << seed << std::endl;
      // this->m_spanning_tree_generator.change_seed(1480437409);
  
      while(!this->m_stop_condition(solutions)) this->find_solution(D, solutions);
      //std::ofstream out("sub_graph_solution.dot");
      //this->m_final_result.print_sub_graph(out);
      //out.close();
      return this->m_best_score;
    };


    template <class Graph, class StopCondition, class SpanningTreeGenerator, class Algorithm>
    boost::program_options::options_description 
    T_Spanning_tree_solver<Graph, StopCondition, SpanningTreeGenerator, Algorithm>::
    add_options(void)const
    {
      boost::program_options::options_description options;
      options.add(this->m_spanning_tree_generator.add_options());
      options.add(this->m_stop_condition.add_options());
      options.add(this->m_solver.add_options());
      return options;
    };

    template <class Graph, class StopCondition, class SpanningTreeGenerator, class Algorithm>
    void
    T_Spanning_tree_solver<Graph, StopCondition, SpanningTreeGenerator, Algorithm>::
    find_solution(unsigned D, Solution_type& solution_space)
    {
      unsigned num_vertices = boost::num_vertices(*this->m_graph);
      std::vector<Sub_graph> component_results;
      std::vector<unsigned> components(num_vertices);
      unsigned num_components = boost::connected_components(*this->m_graph, &components[0]);
      
      
      // solve each connected components individually
      for(unsigned i = 0; i < num_components; i++)
        {
          Sub_graph result;
          std::vector<Graph_vertex> component;
          Tree t;
          
          //Get the connected component and build a spanning tree
          this->get_component(components, component, i);    
          this->create_rooted_spanning_tree(component, t);
          
          //Solve the instance formed by the spanning tree
          result = this->m_solver(t, D);
          component_results.push_back(result);
        }
      
      //Update the graph and add the solution to the solution space
      this->update_graph_and_solution(component_results, solution_space, D);
    };
    
    template <class Graph, class StopCondition, class SpanningTreeGenerator, class Algorithm>
    void
    T_Spanning_tree_solver<Graph, StopCondition, SpanningTreeGenerator, Algorithm>::
    get_component(const std::vector<unsigned>& components, std::vector<Graph_vertex>& component, unsigned component_index)
    {
      typename boost::graph_traits <Graph>::vertex_iterator vi, vend;
      boost::tie(vi, vend) = boost::vertices(*this->m_graph);

      for(; vi != vend; vi++)
        if(components[*vi] == component_index)
          component.push_back(*vi);
    };
    
    
    template <class Graph, class StopCondition, class SpanningTreeGenerator, class Algorithm>
    void
    T_Spanning_tree_solver<Graph, StopCondition, SpanningTreeGenerator, Algorithm>::
    update_graph_and_solution(const Results& component_results, Solution_type& solution_space, unsigned D)
    {
      unsigned score = 0;
      unsigned K = 0;
      std::vector<unsigned> meta_cluster_sizes;
      Sub_graph solution_graph(this->m_graph);
      unsigned num_vertices = boost::num_vertices(*this->m_graph);
      
      for(typename Results::const_iterator it = component_results.begin(); it != component_results.end(); it++)
        {
          Sub_graph component = *it;
          
          //update the score
          component.add_free_edges();
          score += component.compute_current_score();
          
          //get the added meta clusters
          std::vector<std::vector<Graph_vertex> > meta_clusters;
          unsigned num_meta_clusters = component.get_connected_components(std::back_inserter(meta_clusters));
          
          //update the K value
          K += num_meta_clusters;
          
          //other solution statistics
          for(unsigned i = 0; i < num_meta_clusters; i++)
              meta_cluster_sizes.push_back(meta_clusters[i].size());

          this->merge_sub_graphs(solution_graph, component);
        }

      if(score > this->m_best_score)
        {
          this->update_graph(component_results);
          this->m_best_score = score;
          this->m_final_result = solution_graph;
        }
      
      solution_space.update_solution(K, D, score, meta_cluster_sizes);
    };
    
    
    template <class Graph, class StopCondition, class SpanningTreeGenerator, class Algorithm>
    void
    T_Spanning_tree_solver<Graph, StopCondition, SpanningTreeGenerator, Algorithm>::
    update_graph(const Results& component_results)
    {
      unsigned meta_cluster_index = 1;

      for(typename Results::const_iterator it = component_results.begin(); it != component_results.end(); it++)
        {
          Sub_graph component = *it;

          //get the added meta clusters
          std::vector<std::vector<Graph_vertex> > meta_clusters;
          unsigned num_meta_clusters = component.get_connected_components(std::back_inserter(meta_clusters));
          
          for(unsigned i = 0; i < num_meta_clusters; i++)
            {
              //update the graph
              for(typename std::vector<Graph_vertex>::iterator v_it = meta_clusters[i].begin();
                  v_it != meta_clusters[i].end();
                  v_it++)
                component[*v_it].meta_index = meta_cluster_index;
                  
              meta_cluster_index++;
            }
          
        }
      
    };
    
    template <class Graph, class StopCondition, class SpanningTreeGenerator, class Algorithm>
    void
    T_Spanning_tree_solver<Graph, StopCondition, SpanningTreeGenerator, Algorithm>::
    create_rooted_spanning_tree(std::vector<Graph_vertex> connected_component, Tree& t)
    {
      //Compute a spanning tree (just used the provided generator)
      this->m_spanning_tree_generator(connected_component, t);
    };
    
    
    template <class Graph, class StopCondition, class SpanningTreeGenerator, class Algorithm>
    void
    T_Spanning_tree_solver<Graph, StopCondition, SpanningTreeGenerator, Algorithm>::
    merge_sub_graphs(Sub_graph& g1, const Sub_graph& g2)
    {
      // We add all vertices and edges from g2 that aren't in g1
      // (everything is done within the sub graph class)
      
      // get the edges
      std::vector<Edge> g2_edges;
      g2.get_edges(std::back_inserter(g2_edges));
      
      // add the edges
      for(typename std::vector<Edge>::iterator it = g2_edges.begin();
          it != g2_edges.end();
          it++)
        g1.add_edge(*it);
    }
    
  }//end namespace CADS
  
}//end namespace SBL

#endif
