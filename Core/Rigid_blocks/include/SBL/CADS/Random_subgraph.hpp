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
#ifndef _RANDOM_SUBGRAPH_HPP_
#define _RANDOM_SUBGRAPH_HPP_

#ifndef _BOOST_GRAPH_GRAPH_TRAITS_HPP_
#define _BOOST_GRAPH_GRAPH_TRAITS_HPP_
#include <boost/graph/graph_traits.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _STL_CTIME_H_
#define _STL_CTIME_H_
#include <ctime>
#endif

#ifndef _BOOST_RANDOM_HPP_
#define _BOOST_RANDOM_HPP_
#include <boost/random.hpp>
#endif

#ifndef _BOOST_GENERATOR_ITERATOR_HPP_
#define _BOOST_GENERATOR_ITERATOR_HPP_
#include <boost/generator_iterator.hpp>
#endif

#ifndef _BOOST_RANDOM_UNIFORM_INT_DISTRIBUTION_HPP_
#define _BOOST_RANDOM_UNIFORM_INT_DISTRIBUTION_HPP_
#include <boost/random/uniform_int_distribution.hpp>
#endif

/**
   \file Random_subgraph.hpp

   \brief A class which builds a random connected subgraph from an input graph.

   \author Frederic Cazals, Tom Dreyfus and Romain Tetley

   \details 

   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

*/

namespace SBL
{
  namespace CADS
  {

    //List of classes
    template <class Graph> class T_Random_subgraph;

    template <class Graph>
    class T_Random_subgraph
    {

      //Types

    public:

      typedef boost::graph_traits<Graph>                      Graph_traits;
      
      typedef typename Graph_traits::vertex_descriptor        Vertex;
  
      typedef typename Graph_traits::adjacency_iterator       Adjacent_vertices_iterator;

      typedef typename boost::random::mt19937                 RNG;
  
      typedef boost::uniform_int<Vertex>                      Distribution;

      typedef boost::variate_generator<RNG, Distribution>     Dice;
  
      RNG          m_rng;
      Distribution m_distribution;
      Dice         m_dice;
      
    public:

      T_Random_subgraph(std::size_t nb_vertices) : m_rng(std::time(NULL)), m_distribution(0, nb_vertices), m_dice(m_rng, m_distribution) {}
      
      T_Random_subgraph(RNG& rng, std::size_t nb_vertices) : m_rng(rng), m_distribution(0, nb_vertices), m_dice(m_rng, m_distribution) {}
      
      template <class OutputIterator>
      OutputIterator operator()(const Graph& G, OutputIterator out, unsigned n = 0)
      {
        if(n == 0 || n > boost::num_vertices(G))
          n = boost::num_vertices(G);
    
        std::set<Vertex> inserted;
        std::set<Vertex> reserve;
        {
	  Vertex u = this->m_dice() % boost::num_vertices(G);
          *out = u;
          inserted.insert(u);
          std::copy(boost::adjacent_vertices(u, G).first,
                    boost::adjacent_vertices(u, G).second,
                    std::inserter(reserve, reserve.begin()));
        }

        while(inserted.size() < n && reserve.size() > 0)
          {
            typename std::set<Vertex>::const_iterator it = reserve.begin();
	    int d = this->m_dice() % reserve.size();
            std::advance(it, d);
	
            for(Adjacent_vertices_iterator
                  jt = boost::adjacent_vertices(*it, G).first;
                jt != boost::adjacent_vertices(*it, G).second; jt++)
              if(inserted.find(*jt) == inserted.end())
                reserve.insert(*jt);

            *out = *it;
            inserted.insert(*it);
            reserve.erase(*it);
          }

        return out;
      }
    };//end class T_Random_subgraph
    
  }//end namespace CADS
}//end namespace SBL

#endif
