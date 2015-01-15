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
//                
//                
#ifndef _SBL_CADS_MAXIMUM_CLIQUE_FINDER_HPP_
#define _SBL_CADS_MAXIMUM_CLIQUE_FINDER_HPP_

/**
   \file Maximum_clique_finder.hpp
   \brief Functor returning the vertices of a maximum clique of an input graph
   \author Noel Malod-Dognin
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

#ifndef _BOOST_GRAPH_GRAPH_TRAITS_HPP_
#define _BOOST_GRAPH_GRAPH_TRAITS_HPP_
#include <boost/graph/graph_traits.hpp>
#endif

#ifndef _BOOST_GRAPH_SEQUENTIAL_VERTEX_COLORING_HPP_
#define _BOOST_GRAPH_SEQUENTIAL_VERTEX_COLORING_HPP_
#include <boost/graph/sequential_vertex_coloring.hpp>
#endif

#ifndef _BOOST_PROPERTY_MAP_PROPERTY_MAP_HPP__
#define _BOOST_PROPERTY_MAP_PROPERTY_MAP_HPP__
#include <boost/property_map/property_map.hpp>
#endif

namespace SBL
{ 

  namespace CADS
  { 

    //List of classes
    template <class Graph>
    class T_Maximum_clique_finder;

    /**
       \addPackageComponent{Maximum_clique,
       \class T_Maximum_clique_finder
     
       \brief Functor returning the vertices of a maximum clique of an input graph.

       \details  Given a boost graph\, will find a maximum cardinality clique using P.R.J Ostergard algorithm.
         
       - Vertex colours are approximated using sequential vertex colouring

       - Time limit is not implemented

       It is inspired from \"A fast algorithm for the maximum clique
       problem\"\, P. R. J. Östergård\, Discrete Applied Mathematics
       120 (2002)\, 197-207.  The only difference is that here the
       number of colours in the neighbourhood of a vertex is crudely
       approximated.

       \tparam Graph Model of an undirected boost graph with vector for storing the vertices and the edges.

       }
    */
    template <class GraphType>
    class T_Maximum_clique_finder
    {  

    public:

      typedef T_Maximum_clique_finder<GraphType>        Self;

      typedef GraphType                                 Graph;

      typedef boost::graph_traits<Graph>                Graph_traits;
    
      typedef typename Graph_traits::vertex_descriptor  Vertex;

    private:

      typedef typename Graph_traits::vertices_size_type Vertices_size_type;

      typedef typename Graph_traits::vertex_iterator    Vertices_iterator;

      typedef typename Graph_traits::out_edge_iterator  Out_edges_iterator;
    
      typedef typename boost::property_map
      <Graph, boost::vertex_index_t>::const_type        Vertex_index_map;

    private:

      std::vector< std::set<Vertex> >  m_successors;

      std::vector<Vertex>              m_ordered_vertices;

      std::vector<Vertices_size_type>  m_vertices_id_colour;

      std::vector<std::size_t>         m_vertices_id_clique_size;

      std::vector<Vertex>              m_maximum_clique;

    
    public:

      template <class OutputIterator>
      inline OutputIterator operator()(const Graph& G, OutputIterator out);

    private:

      inline bool is_clique(const Graph& G);

      template <class OutputIterator>
      inline OutputIterator collect_vertices_per_adjacent_colors(const Graph& G, OutputIterator out)const;

      inline void initialize_vertices_ordering(const Graph& G);

      inline void initialize_successors(const Graph& G);

      inline void initialize(const Graph& G);

      inline void store_maximum_clique(const std::vector<Vertex>& current_clique);

      inline void explore_from_root_of_exploration_tree(const std::set<std::size_t>& candidates, std::vector<Vertex>& current_clique);

      inline void maximum_extension_of_clique_from_candidates(std::size_t depth, const std::set<std::size_t>& candidates, std::vector<Vertex>& current_clique);

      inline void compute_maximum_clique(std::size_t depth, 
					 const std::set<std::size_t>& candidates, 
					 std::vector<Vertex>& current_clique);

    

    };//end class T_Maximum_clique_finder

    //Implementation

    template <class GraphType>
    template <class OutputIterator>
    OutputIterator T_Maximum_clique_finder<GraphType>::
    operator()(const Graph& G, OutputIterator out)
    {  
      this->initialize(G);

      std::vector<std::size_t> current_clique;
      std::set<std::size_t> candidates;
      for(unsigned i = 0; i < boost::num_vertices(G); i++)
	candidates.insert(i);

      this->compute_maximum_clique(0, candidates, current_clique);

      assert(this->is_clique(G));
      return std::copy(this->m_maximum_clique.begin(), this->m_maximum_clique.end(), out);
    }

    template <class GraphType>
    bool T_Maximum_clique_finder<GraphType>::
    is_clique(const Graph& G)
    {  
      for(unsigned i = 0; i < this->m_maximum_clique.size(); i++)
	for(unsigned j = i + 1; j < this->m_maximum_clique.size(); j++)
	  if(!boost::edge(this->m_maximum_clique[i], this->m_maximum_clique[j], G).second)
	    return false;
      return true;
    }

    template <class GraphType>
    template <class OutputIterator>
    OutputIterator T_Maximum_clique_finder<GraphType>::
    collect_vertices_per_adjacent_colors(const Graph& G, OutputIterator out)const
    {  
      std::vector<Vertices_size_type> colouring_vec(boost::num_vertices(G));
      boost::iterator_property_map<Vertices_size_type*, Vertex_index_map>
	colouring(&colouring_vec.front(), boost::get(boost::vertex_index, G));
      boost::sequential_vertex_coloring(G, colouring);
    
      for(Vertices_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	{
	  std::set<Vertices_size_type> local_colours;
	  for(Out_edges_iterator jt = boost::out_edges(*it, G).first; jt != boost::out_edges(*it, G).second; jt++)
	    local_colours.insert(colouring_vec[boost::target(*jt, G)]);
    
	  *out = std::make_pair(local_colours.size(), *it);
	}

      return out;
    }

    template <class GraphType>
    void T_Maximum_clique_finder<GraphType>::
    initialize_vertices_ordering(const Graph& G)
    {  
      std::multimap<Vertices_size_type, Vertex> vertices_per_adjacent_colors;
      this->collect_vertices_per_adjacent_colors(G, std::inserter(vertices_per_adjacent_colors, 
								  vertices_per_adjacent_colors.begin()));

      //updating vertex list and colour list
      this->m_ordered_vertices.clear();
      this->m_vertices_id_colour.clear();
      for(typename std::multimap<Vertices_size_type, Vertex>::const_iterator 
	    it = vertices_per_adjacent_colors.begin(); it != vertices_per_adjacent_colors.end(); it++)
	{
	  this->m_ordered_vertices.push_back((*it).second);
	  this->m_vertices_id_colour.push_back((*it).first);
	}
    }

    template <class GraphType>
    void T_Maximum_clique_finder<GraphType>::
    initialize_successors(const Graph& G)
    {  
      this->m_successors.clear();
      this->m_successors.reserve(boost::num_vertices(G));
      this->m_successors.resize(boost::num_vertices(G));
      for(unsigned i = 0; i < boost::num_vertices(G); i++)
	{
	  Vertex u = this->m_ordered_vertices[i];
	  for(unsigned j = i + 1; j < boost::num_vertices(G); j++)
	    {
	      Vertex v = this->m_ordered_vertices[j];
	      if(boost::edge(u, v, G).second)
		this->m_successors[i].insert(j);
	    }
	}
    
    }

    template <class GraphType>
    void T_Maximum_clique_finder<GraphType>::
    initialize(const Graph& G)
    {  
      this->initialize_vertices_ordering(G);
      this->initialize_successors(G);
      this->m_vertices_id_clique_size.clear();
      this->m_vertices_id_clique_size.reserve(boost::num_vertices(G));
      this->m_vertices_id_clique_size.resize(boost::num_vertices(G), 0); 
      this->m_maximum_clique.clear();
    }

    template <class GraphType>
    void T_Maximum_clique_finder<GraphType>::
    store_maximum_clique(const std::vector<Vertex>& maximum_clique)
    {  
      assert(maximum_clique.size() > this->m_maximum_clique.size());
      this->m_maximum_clique.clear();
      std::copy(maximum_clique.begin(), maximum_clique.end(), std::back_inserter(this->m_maximum_clique));
    }

    template <class GraphType>
    void T_Maximum_clique_finder<GraphType>::
    explore_from_root_of_exploration_tree(const std::set<std::size_t>& candidates, std::vector<Vertex>& current_clique)
    {  
      // std::set<std::size_t>::reverse_iterator it(candidates.rbegin());
      for(typename std::set<std::size_t>::const_reverse_iterator 
	    it = candidates.rbegin(); it != candidates.rend(); it++)
	{
	  //if it can lead to a better clique, recursively extend it
	  if(1 + this->m_vertices_id_colour[*it] > this->m_maximum_clique.size())
	    {
	      current_clique.push_back(this->m_ordered_vertices[*it]);
	      this->compute_maximum_clique(1, this->m_successors[*it], current_clique);
	      current_clique.pop_back();
	    }
	
	  //update clique size of the vertex for later computation
	  this->m_vertices_id_clique_size[*it] = this->m_maximum_clique.size();
	}//end reversed ordered vertices
    }

    template <class GraphType>
    void T_Maximum_clique_finder<GraphType>::
    maximum_extension_of_clique_from_candidates(std::size_t depth, const std::set<std::size_t>& candidates, std::vector<Vertex>& current_clique)
    {  
      bool fertile = true;
      for(typename std::set<std::size_t>::const_iterator it = candidates.begin(); fertile && it != candidates.end(); it++)
	if(depth + this->m_vertices_id_clique_size[*it] > this->m_maximum_clique.size())
	  {
	    if(depth + 1 + this->m_vertices_id_colour[*it] > this->m_maximum_clique.size())
	      {
		std::set<size_t> new_candidates;
		std::set_intersection(candidates.begin(), candidates.end(),
				      this->m_successors[*it].begin(), this->m_successors[*it].end(),
				      std::inserter(new_candidates, new_candidates.begin()));

		if(depth + 1 + new_candidates.size() > this->m_maximum_clique.size())
		  {
		    //Fertile branch, making recursive call
		    current_clique.push_back(this->m_ordered_vertices[*it]);
		    this->compute_maximum_clique(depth + 1, new_candidates, current_clique);
		    current_clique.pop_back();
		  }
	      }
	  }
	else
	  fertile = false;
    }

    template <class GraphType>
    void T_Maximum_clique_finder<GraphType>::
    compute_maximum_clique(std::size_t depth, 
			   const std::set<std::size_t>& candidates, 
			   std::vector<Vertex>& current_clique)
    {  
      // Current clique is maximum, and has current best cardinality;
      // - we need to update current best clique
      if(candidates.empty() && current_clique.size() > this->m_maximum_clique.size())
	this->store_maximum_clique(current_clique);

      // We are at the root of exploration tree
      // - All vertices must be explored, but in reverse order (best first)
      else if(depth == 0)
	this->explore_from_root_of_exploration_tree(candidates, current_clique);

      // Otherwise, we maximumly extend the current clique with each element of candidates
      else
	this->maximum_extension_of_clique_from_candidates(depth, candidates, current_clique);
    
    }

  }//end namespace CADS

}//end namespace SBL

#endif
