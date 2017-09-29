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
#ifndef _SBL_CADS_SPANNING_TREE_GENERATORS_HPP_
#define _SBL_CADS_SPANNING_TREE_GENERATORS_HPP_


/**
   \file Spanning_tree_generators.hpp

   \brief Different strategies to generate spanning trees over a given graph.

   \author Frederic Cazals, Tom Dreyfus and Romain Tetley

   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */


#ifndef _BOOST_PROGRAM_OPTIONS_OPTIONS_DESCRIPTION_HPP_
#define _BOOST_PROGRAM_OPTIONS_OPTIONS_DESCRIPTION_HPP_
#include <boost/program_options/options_description.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_RANDOM_MERSENNE_TWISTER_HPP_
#define _BOOST_RANDOM_MERSENNE_TWISTER_HPP_
#include <boost/random/mersenne_twister.hpp>
#endif

#ifndef _BOOST_RANDOM_UNIFORM_SMALLINT_HPP_
#define _BOOST_RANDOM_UNIFORM_SMALLINT_HPP_
#include <boost/random/uniform_smallint.hpp>
#endif

#ifndef _BOOST_RANDOM_VARIATE_GENERATOR_HPP_
#define _BOOST_RANDOM_VARIATE_GENERATOR_HPP_
#include <boost/random/variate_generator.hpp>
#endif

#include <boost/graph/connected_components.hpp>
#include <boost/graph/kruskal_min_spanning_tree.hpp>
#include <boost/graph/random_spanning_tree.hpp>
#include <boost/property_map/property_map.hpp>

#ifndef _SBL_GT_BETTI_NUMBERS_1_HPP_
#include <SBL/GT/Betti_numbers_1.hpp>
#endif

#ifndef _SBL_CADS_GRAPH_SUPERSTRUCTURES_HPP_
#include <SBL/CADS/Graph_superstructures.hpp>
#endif

namespace SBL
{
  namespace CADS
  {

    template <class Graph>
    class T_Maximum_spanning_tree_generator;

    template <class Graph>
    class T_Random_spanning_tree_generator;


             
    /**
       \sbl_add_package_internal_class{D_family_matching, 
       \class T_Maximum_spanning_tree_generator
       \brief Generates a Maximum spanning tree over a given graph (using boost::graph). 
       \tparam Graph Representation of the intersection graph.
       }
    */   

    
    template <class Graph>
    class T_Maximum_spanning_tree_generator
    {

    public:

      typedef T_Maximum_spanning_tree_generator<Graph>                          Self;
      
      typedef T_Sub_graph<Graph>                                                Sub_graph;
      
      typedef typename Graph::vertex_descriptor                                 Graph_vertex;

      typedef typename Graph::edge_descriptor                                   Graph_edge;

      //! To compute the Maximum spanning tree, we use a negative version of the original graph
      // and we compute a Minimum spanning tree. To do so we must define a graph type, with links
      // to the original graph but with negative weights
      struct Negative_graph_vertex_property
      {
        Graph_vertex parent_vertex;
      };

      //! In this sub graph, the weights will be negative 
      typedef boost::property<boost::edge_weight_t, int>                              Negative_edge_weight_property;
      
      //! The basic sub-graph type is defined using boost::graph
      typedef boost::adjacency_list<boost::vecS, 
                                    boost::vecS, 
                                    boost::undirectedS,
                                    Negative_graph_vertex_property,
                                    Negative_edge_weight_property>                    Negative_sub_graph_type;
      
      typedef typename boost::graph_traits<Negative_sub_graph_type>::vertex_descriptor Negative_sub_graph_vertex;

      typedef typename boost::graph_traits<Negative_sub_graph_type>::edge_descriptor   Negative_sub_graph_edge;

      typedef typename boost::property_map<Graph, boost::edge_weight_t>::type   Edge_weight_map;

      // Used to check if the graph is not tree (it should have cycles).
      typedef SBL::GT::T_Betti_numbers_1<Negative_sub_graph_type>                        Betti_numbers_1;
      
      //! \name Attributes
      //! @{
      
    private:

      //! A pointer to the original graph
      Graph* m_graph;
            
      //! @}
      //! \name Constructors
      //! @{
  
    public:
  
      T_Maximum_spanning_tree_generator(Graph g) : m_graph(&g) {}

      T_Maximum_spanning_tree_generator(Graph* g) : m_graph(g) {}
            
      //! @}
      //! \name Functor
      //! @{
  
    public:

      //! A functor to compute the spanning tree over a given connected component (it will be stored in the template Tree class object passed as parameter).
      template <class Tree>
      void operator()(std::vector<Graph_vertex> connected_component, Tree& t)
      {
        //The temporary sub graph (used as a buffer for the mst)
        // This is done because there can be several connected components
        // in the original graph and we only wish to process one!
        Negative_sub_graph_type cc;
        
        // We build the subgraph and initialize the tree
        this->initialize_negative_graph_and_tree(connected_component, cc, t);

        //We check if the sub graph is already a tree
        if(!this->has_cycle(cc))
          {
            Sub_graph mst(this->m_graph);
            mst.add_connected_component(connected_component);
            this->create_rooted_spanning_tree(mst, t);
          }

        //Otherwise we return a minimum spanning tree
        else get_kruskal_spanning_tree(cc, t);
        
        
      }
      
      //! @}
      //! \name Command line options
      //! @{

    public:
  
      boost::program_options::options_description add_options(void)const
      {
        boost::program_options::options_description options;
        return options;
      };
      
      //! @}
      //! \name Internal functions
      //! @{

    private:

      template <class Tree>
      void initialize_negative_graph_and_tree(std::vector<Graph_vertex>& connected_component,  Negative_sub_graph_type& cc, Tree& t)
      {
        Edge_weight_map ewm =  boost::get(boost::edge_weight, *m_graph);
        
        //Instantiate the connected component as a sub graph (and prepare the Tree)
        for(typename std::vector<Graph_vertex>::iterator it = connected_component.begin();
            it != connected_component.end();
            it++)
          {
            Negative_sub_graph_vertex sv = boost::add_vertex(cc);
            cc[sv].parent_vertex = *it;
            t.insert(*it);
          }
        
        typename boost::graph_traits <Negative_sub_graph_type>::vertex_iterator vi_one, vi_two, vbegin, vend;

        boost::tie(vbegin, vend) = boost::vertices(cc);

        //We iterate over all pairs of vertices
        for(vi_one = vbegin; vi_one != vend; vi_one++)
          for(vi_two = vbegin; vi_two != vend; vi_two++)
            if(boost::edge(cc[*vi_one].parent_vertex, cc[*vi_two].parent_vertex, *this->m_graph).second)
              {
                //Edges grom the original graph which have not yet been added are added
                // With a negative weight
                Graph_edge e = boost::edge(cc[*vi_one].parent_vertex, cc[*vi_two].parent_vertex, *this->m_graph).first;
                if(!boost::edge(*vi_one, *vi_two, cc).second)
                  boost::add_edge(*vi_one, *vi_two, -ewm(e), cc);
              }
      }
      
      // template <class Tree>
      // void get_tree(Sub_graph_type& cc, Tree& t)
      // {
      //   Sub_graph_vertex root = get_viable_root_candidate(cc);
      //   t.root = cc[root].parent_vertex;
        
      //   std::queue<Graph_vertex> tree_vertices;
      //   tree_vertices.push(t.root);
        
      //   while(!tree_vertices.empty())
      //     {
      //       Graph_vertex current = tree_vertices.front();
      //       typename boost::graph_traits<Graph>::adjacency_iterator vi, vend;
      //       boost::tie(vi, vend) = boost::adjacent_vertices(current, *this->m_graph);
      //       for(; vi != vend; vi++)
      //         {
      //           // We only process the adj vertices which are children
      //           if(t[current].father == *vi) continue;
                
      //           // Instantiate the relationships between vertices
      //           (t[current].children).push_back(*vi);
      //           t[*vi].father = current;
                
      //           // We push the vertex to the queue
      //           tree_vertices.push(*vi);
      //         }
            
      //       tree_vertices.pop();
      //     } 
      // }
      
      template <class Tree>
      void get_kruskal_spanning_tree(const Negative_sub_graph_type& cc, Tree& t)
      {
        // We build a normal subgraph to store the result 
        Sub_graph mst(this->m_graph);

        //Boost returns the solution as a list of edges. 
        std::vector<Negative_sub_graph_edge> mst_edges;
    
        //compute the spanning tree
        boost::kruskal_minimum_spanning_tree(cc, std::back_inserter(mst_edges));

        // For all the edges in the spanning tree, we add them in the sub graph
        for(typename std::vector<Negative_sub_graph_edge>::iterator it = mst_edges.begin();
            it != mst_edges.end();
            it++)
          {
            Graph_vertex u = cc[boost::source(*it, cc)].parent_vertex;
            Graph_vertex v = cc[boost::target(*it, cc)].parent_vertex;
            mst.add_vertex(u);
            mst.add_vertex(v);
            mst.add_edge(u, v);
          }

        //build the rooted spanning tree
        this->create_rooted_spanning_tree(mst, t);
      }
      
      template <class Tree>
      void create_rooted_spanning_tree(Sub_graph& spanning_tree, Tree& t)
      {
        t.root = this->get_viable_root_candidate(spanning_tree);
    
        std::queue<Graph_vertex> tree_vertices;
        tree_vertices.push(t.root);
    
        while(!tree_vertices.empty())
          {
            Graph_vertex current = tree_vertices.front();
            std::vector<Graph_vertex> adjacent_vertices;
            spanning_tree.get_adjacent_vertices(current, std::back_inserter(adjacent_vertices));
            
            for(typename std::vector<Graph_vertex>::iterator it = adjacent_vertices.begin();
                it != adjacent_vertices.end();
                it++)
              {
                // We only process the adj vertices which are children
                if(t[current].father == *it) continue;
                
                // Instantiate the relationships between vertices
                (t[current].children).push_back(*it);
                t[*it].father = current;
                
                // We push the vertex to the queue
                tree_vertices.push(*it);
              }
            
            tree_vertices.pop();
          } 
      }

      Graph_vertex get_viable_root_candidate(Sub_graph& spanning_tree)
      {
        //Written like this to be explicit (I could save going through the full list twice here)
        unsigned delta = spanning_tree.get_max_degree(); 
    
        std::vector<Graph_vertex> vertices;
        spanning_tree.get_vertices(std::back_inserter(vertices));
        
        typename std::vector<Graph_vertex>::iterator it = vertices.begin();
        Graph_vertex root = *it;
        it++;
        
        for(; it != vertices.end(); it++)
          if (spanning_tree.get_degree(*it) < delta)  {root = *it; break; }
        
        return root;
      }

      // Sub_graph_vertex get_viable_root_candidate(const Sub_graph_type& cc)
      // {
      //   //Written like this to be explicit (I could save going through the full list twice here)
      //   unsigned delta = this->compute_max_degree(cc); 
        
      //   typename boost::graph_traits <Sub_graph_type>::vertex_iterator vi, vend;
      //   boost::tie(vi, vend) = boost::vertices(cc);
        
      //   Graph_vertex root = *vi;
      //   vi++;
        
      //   for(; vi != vend; vi++)
      //     if (boost::out_degree(*vi, cc) < delta)  {root = *vi; break; }
        
      //   return root;
      // }
      
      unsigned compute_max_degree(const Negative_sub_graph_type& cc)
      {
        unsigned max_degree = 0;
        typename boost::graph_traits<Negative_sub_graph_type>::vertex_iterator vi, vend;
        boost::tie(vi, vend) = boost::vertices(cc);
        
        for(; vi != vend; vi++)
          if(boost::out_degree(*vi, cc) > max_degree) max_degree = boost::out_degree(*vi, cc);
        return max_degree;
      }
      
      bool has_cycle(Negative_sub_graph_type& cc)
      {
        if(boost::num_vertices(cc) < 4) return false;
        Betti_numbers_1 betti;
        typename Betti_numbers_1::result_type res = betti(cc); 
        return boost::get<1>(res) > 0;
      }
      
      //! @}
      
    }; //end class T_Maximum_spanning_tree_generator
    
    
    /**
       \sbl_add_package_internal_class{D_family_matching, 
       \class T_Random_spanning_tree_generator
       \brief Generates a Random spanning tree over a given graph (using boost::graph). 
       \tparam Graph Representation of the intersection graph.
       }
    */   
    
    template <class Graph>
    class T_Random_spanning_tree_generator
    {

    public:

      typedef T_Random_spanning_tree_generator<Graph>                            Self;

      typedef T_Sub_graph<Graph>                                                Sub_graph;

      typedef typename Sub_graph::Sub_graph_type                                Sub_graph_type;

      typedef typename Sub_graph::Sub_graph_vertex                              Sub_graph_vertex;

      typedef typename Sub_graph::Sub_graph_edge                                Sub_graph_edge;

      typedef typename Graph::vertex_descriptor                                 Graph_vertex;

      typedef typename Graph::edge_descriptor                                   Graph_edge;

      typedef typename boost::property_map<Graph, boost::edge_weight_t>::type   Edge_weight_map;

      typedef typename boost::property_map<Graph, boost::vertex_index_t>::type  Vertex_index_map;

      typedef SBL::GT::T_Betti_numbers_1<Sub_graph_type>                        Betti_numbers_1;

  
    private:
  
      Graph* m_graph;
      static boost::mt19937 s_gen;
  
    public:
  
      T_Random_spanning_tree_generator(Graph g) : m_graph(&g) { }
      T_Random_spanning_tree_generator(Graph* g) : m_graph(g) { }

      template <class Tree>
      void operator()(std::vector<Graph_vertex> connected_component, Tree& t)
      {
        //The temporary sub graph (used as a buffer for the mst)
        Sub_graph_type cc;
        
        //Initialize the sub graph and the tree
        this->initialize_sub_graph_and_tree(connected_component, cc, t);

        //We check if the sub graph is already a tree
        bool cycle = this->has_cycle(cc);
        if(!this->has_cycle(cc)) get_tree(cc, t);
        //Otherwise we return a minimum spanning tree
        else get_random_spanning_tree(cc, t); 
      }

      boost::program_options::options_description add_options(void)const
      {
        boost::program_options::options_description options;
        return options;
      };
      
      void change_seed(unsigned seed)
      {
        this->s_gen.seed(seed);
      };
      
    private:
      
      template <class Tree>
      void initialize_sub_graph_and_tree(std::vector<Graph_vertex>& connected_component,  Sub_graph_type& cc, Tree& t)
      {
        //Edge_weight_map ewm =  boost::get(boost::edge_weight, *m_graph);
        
        //Instantiate the connected component as a sub graph (and prepare the Tree)
        for(typename std::vector<Graph_vertex>::iterator it = connected_component.begin();
            it != connected_component.end();
            it++)
          {
            Sub_graph_vertex sv = boost::add_vertex(cc);
            cc[sv].parent_vertex = *it;
            t.insert(*it);
          }
        
        typename boost::graph_traits <Sub_graph_type>::vertex_iterator vi_one, vi_two, vbegin, vend;
        boost::tie(vbegin, vend) = boost::vertices(cc);
        for(vi_one = vbegin; vi_one != vend; vi_one++)
          for(vi_two = vbegin; vi_two != vend; vi_two++)
            if(boost::edge(cc[*vi_one].parent_vertex, cc[*vi_two].parent_vertex, *this->m_graph).second)
              {
                if(!boost::edge(*vi_one, *vi_two, cc).second)
                  boost::add_edge(*vi_one, *vi_two, cc);
              }
      }

      template <class Tree>
      void get_tree(const Sub_graph_type& cc, Tree& t)
      {
        Sub_graph_vertex root = get_viable_root_candidate(cc);
        t.root = cc[root].parent_vertex;
    
        std::queue<Graph_vertex> tree_vertices;
        tree_vertices.push(t.root);
        
        while(!tree_vertices.empty())
          {
            Graph_vertex current = tree_vertices.front();
            
            typename boost::graph_traits<Graph>::adjacency_iterator vi, vend;
            boost::tie(vi, vend) = boost::adjacent_vertices(current, *this->m_graph);
            for(; vi != vend; vi++)
              {
                // We only process the adj vertices which are children
                if(t[current].father == *vi) continue;
                
                // Instantiate the relationships between vertices
                (t[current].children).push_back(*vi);
                t[*vi].father = current;
                
                // We push the vertex to the queue
                tree_vertices.push(*vi);
              }
            
            tree_vertices.pop();
          } 
      }
      
      template <class Tree>
      void get_random_spanning_tree(const Sub_graph_type& cc, Tree& t)
      {
        Sub_graph_vertex root = get_viable_root_candidate(cc);
        t.root = cc[root].parent_vertex;
        
        //The algo needs an boost read/write property map
        std::map<Sub_graph_vertex, Sub_graph_vertex> mst_map;
        boost::associative_property_map<std::map<Sub_graph_vertex, Sub_graph_vertex> > mst_pred_map(mst_map); 
        
        //compute the spanning tree
        //this->s_gen();
        //create the edge weight map
        // Edge_weight_map ewm =  boost::get(boost::edge_weight, *m_graph);
        
        typename boost::static_property_map<double> wm(1);
        Vertex_index_map vm = boost::get(boost::vertex_index, *this->m_graph);
        typename boost::two_bit_color_map<Vertex_index_map> cm(boost::num_vertices(*this->m_graph),
                                                               vm);
        
        boost::random_spanning_tree(cc, this->s_gen, root, mst_pred_map, wm, cm);   
        
        this->create_rooted_spanning_tree(mst_map, cc, t);
      };
      
      
      template <class Tree>
      void create_rooted_spanning_tree(std::map<Sub_graph_vertex, Sub_graph_vertex>& mst_map, const Sub_graph_type& cc, Tree& t)
      {
        for(typename std::map<Sub_graph_vertex, Sub_graph_vertex>::iterator it = mst_map.begin();
            it != mst_map.end();
            it++)
          {
            Graph_vertex father = cc[(it->second)].parent_vertex;
            Graph_vertex child = cc[(it->first)].parent_vertex;
            if(child == t.root) continue;
            
            // Instantiate the relationships between vertices
            (t[father].children).push_back(child);
            t[child].father = father;
          }
      }
      
      Sub_graph_vertex get_viable_root_candidate(const Sub_graph_type& cc)
      {
        //Written like this to be explicit (I could save going through the full list twice here)
        unsigned delta = this->compute_max_degree(cc); 
        
        boost::uniform_smallint<unsigned> uniform(0, boost::num_vertices(cc) - 1);
        boost::variate_generator< boost::mt19937, boost::uniform_smallint<unsigned> > random_root_generator(this->s_gen, uniform);
        
        Sub_graph_vertex root = random_root_generator();
        
        if(boost::num_vertices(cc) < 3) return root;

        std::set<Sub_graph_vertex> explored_roots; 
        while(!(boost::out_degree(root, cc) < delta))
          {
            //if we have tried all vertices but are still unable to find a viable root candidate
            //it means that all vertices have same degree, so anyone will do. 
            if(explored_roots.size() == boost::num_vertices(cc))
              break;

            root = random_root_generator();
            explored_roots.insert(root);
          }

        return root;
      }
      
      unsigned compute_max_degree(const Sub_graph_type& cc)
      {
        unsigned max_degree = 0;
        typename boost::graph_traits <Sub_graph_type>::vertex_iterator vi, vend;
        boost::tie(vi, vend) = boost::vertices(cc);
        
        for(; vi != vend; vi++)
          if(boost::out_degree(*vi, cc) > max_degree) max_degree = boost::out_degree(*vi, cc);
        return max_degree;
      }
      
      bool has_cycle(Sub_graph_type& cc)
      {
        if(boost::num_vertices(cc) < 4) return false;
        Betti_numbers_1 betti;
        typename Betti_numbers_1::result_type res = betti(cc);
        return boost::get<1>(res) > 0;
      };
      
      
    };
    
    template <class Graph>
    boost::mt19937 T_Random_spanning_tree_generator<Graph>::s_gen(time(NULL));
    
  }//end namespace CADS
}//end namespace SBL
#endif
