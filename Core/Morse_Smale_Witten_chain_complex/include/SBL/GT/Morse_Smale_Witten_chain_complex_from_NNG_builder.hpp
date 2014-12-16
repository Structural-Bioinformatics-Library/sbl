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
//                 Christine Roth <christine.roth@inria.fr>
//                
//                
#ifndef _SBL_GT_MORSE_SMALE_WITTEN_CHAIN_COMPLEX_FROM_NNG_BUILDER_HPP_
#define _SBL_GT_MORSE_SMALE_WITTEN_CHAIN_COMPLEX_FROM_NNG_BUILDER_HPP_

/**
   \file Morse_Smale_Witten_chain_complex_from_NNG_builder.hpp
   \brief Builds the Morse Smale Witten chain complex from a NNG.
   \author F. Cazals and T. Dreyfus and C. Roth
   \details
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#include <SBL/GT/Morse_Smale_Witten_chain_complex.hpp>

#include <boost/graph/adjacency_list.hpp>

#include <SBL/CADS/Union_find.hpp>

namespace SBL
{ 

  namespace GT
  { 

    //List of classes
    template <class GraphType, class HeightFunction>
    class T_Morse_Smale_Witten_chain_complex_from_NNG_builder;
  
    /**
       \addPackageComponent{Morse_Smale_Witten_chain_complex, T_Morse_Smale_Witten_chain_complex_from_NNG_builder,
       Builds the Morse Smale Witten chain complex from a NNG,

       \details 

       Algorithm: 

       \li compute the pseudo gradient graph: create a map from
       vertices to them selves. For each edge e, let u its highest
       incident vertex, and v the vertex associated to u in the map:
       if u == v or if (u,v) has a lower absolute gradient than e,
       replace v by the other incident vertex of e.

       \li we sort the vertices by increasing height, and associates
       to each vertex the minimum it flows to. 

       \li run tomato algorithm: when processing the lower star of a
       vertex, each c.c to map each vertex to its associated cc. If more than one cc, we just check all
       the different ccs, and map each vertex .  minima we associate
       the minimum merging several ccs, check the minimum

       \tparam GraphType Graph from which the complex is constructed.

       \tparam HeightFunction Height function returning the height of a vertex of a given graph.

       }
    */
    template <class GraphType, class HeightFunction>
    class T_Morse_Smale_Witten_chain_complex_from_NNG_builder
    {

      //Types

    public:

      typedef T_Morse_Smale_Witten_chain_complex_from_NNG_builder<GraphType, HeightFunction> Self;

      typedef GraphType                                                                      Graph;

      typedef HeightFunction                                                                 Height_function;

      typedef typename Height_function::FT                                                   FT;

      typedef boost::graph_traits<GraphType>                                                 Graph_traits;

      typedef typename Graph_traits::vertex_descriptor                                       Vertex;

      typedef T_Stable_manifold_as_list_traits<Vertex>                                       Stable_manifold_traits;

      typedef T_Morse_Smale_Witten_chain_complex<Height_function, Stable_manifold_traits>    Morse_Smale_Witten_chain_complex;

    private:

      typedef typename Graph_traits::edge_descriptor                                         Edge;

      typedef typename Morse_Smale_Witten_chain_complex::Critical_vertex                     Critical_vertex;

      typedef SBL::CADS::T_Union_find_contains_with_map<Vertex>                              Union_find;

      //! \name Functors
      //! @{

    public:  

      inline void operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex)const;

      inline void operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex, Height_function& height_function)const;

      //! @}
      //! \name Internal Methods
      //! @{

    private:  

      inline void build_pseudo_gradient_graph(const Graph& G, Morse_Smale_Witten_chain_complex& complex, std::map<Vertex, Vertex>& PG)const;

      template <class InputIterator>
      inline void build_minima_map(InputIterator begin, InputIterator end, std::map<Vertex, Vertex>& PG, std::map<Vertex, Vertex>& minima)const;

      //! @}

    };//end class T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder

    //Implementation

    template <class GraphType, class HeightFunctionBase>
    void
    T_Morse_Smale_Witten_chain_complex_from_NNG_builder<GraphType, HeightFunctionBase>::
    operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex)const
    {
      std::map<Vertex, Vertex> PG;
      this->build_pseudo_gradient_graph(G, complex, PG);

      std::multimap<FT, Vertex> sorted_vertices;
      for(typename Graph_traits::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	sorted_vertices.insert(std::make_pair(complex.get_Morse_function_value(*it), *it));

      std::map<Vertex, Vertex> minima;
      this->build_minima_map(sorted_vertices.begin(), sorted_vertices.end(), PG, minima);

            
      Union_find uf;
      std::map<Vertex, Critical_vertex> vertices_map;
      for(typename std::multimap<FT, Vertex>::const_iterator it = sorted_vertices.begin(); it != sorted_vertices.end(); it++)
	{
	  const FT& height = it->first;
	  Vertex u = it->second;
	  typename Union_find::Vertex* uf_u = uf.make_set(u);

	  //Gets the minima of the lower star of the vertex. Note that
	  //when there are adjacent vertices with the same height,
	  //these vertices are in the lower star iff they have been
	  //already processed.
	  std::multimap<FT, Vertex> lower_star;
	  for(typename Graph_traits::adjacency_iterator jt = boost::adjacent_vertices(u, G).first; 
	      jt != boost::adjacent_vertices(u, G).second; jt++)
	    if(!(height < complex.get_Morse_function_value(*jt)) && uf.find_vertex(*jt) != NULL)
	      {
		lower_star.insert(std::make_pair(complex.get_Morse_function_value(minima[*jt]), minima[*jt]));
	      }

	  //If the lower star is empty, it is a minimum
	  if(lower_star.empty())
	    vertices_map.insert(std::make_pair(u, complex.add_critical_vertex(u, 0)));
	  //Looks for the different c.cs of the lower star
	  else 
	    {
	      std::set<typename Union_find::Vertex*> ccs;
	      for(typename std::multimap<FT, Vertex>::const_iterator jt = lower_star.begin(); jt != lower_star.end(); jt++)
		{
		  typename Union_find::Vertex* leader = uf.find_set(uf.find_vertex(jt->second));
		  ccs.insert(leader);
		}

	      //If there is only one c.c., it is a point that flows to a minimum
	      if(ccs.size() == 1)
		{
		  assert(minima.find(u) != minima.end());
		  assert(vertices_map.find(minima[u]) != vertices_map.end());
		  complex.add_point_to_stable_manifold(u, vertices_map[minima[u]]);
		  uf.union_sets(*ccs.begin(), uf_u);		  
		}
	      //If there are more than one c.c., it is a 1-saddle
	      else if(ccs.size() > 1)
		{
		  Critical_vertex cu = complex.add_critical_vertex(u, 1);
		  for(typename std::multimap<FT, Vertex>::const_iterator jt = lower_star.begin(); jt != lower_star.end(); jt++)
		    {
		      typename Union_find::Vertex* leader = uf.find_set(uf.find_vertex(jt->second));
		      if(leader != uf.find_set(uf_u))
			{
			  complex.connect_critical_vertices(cu, vertices_map[jt->second]);
			  uf.union_sets(leader, uf_u);
			}
		    }
		}
	    }//end lower star is not empty
	}//end iterate over the vertices of G

    }

    template <class GraphType, class HeightFunctionBase>
    void
    T_Morse_Smale_Witten_chain_complex_from_NNG_builder<GraphType, HeightFunctionBase>::
    operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex, Height_function& height_function)const
    {
      complex.set_height_function(height_function);
      Self::operator()(G, complex);
    }

    template <class GraphType, class HeightFunctionBase>
    void
    T_Morse_Smale_Witten_chain_complex_from_NNG_builder<GraphType, HeightFunctionBase>::
    build_pseudo_gradient_graph(const Graph& G, Morse_Smale_Witten_chain_complex& complex, std::map<Vertex, Vertex>& PG)const
    {
      PG.clear();
      for(typename Graph_traits::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	PG.insert(std::make_pair(*it, *it));

      for(typename Graph_traits::edge_iterator it = boost::edges(G).first; it != boost::edges(G).second; it++)
	{
	  Vertex u = boost::source(*it, G);
	  Vertex v = boost::target(*it, G);
	  if(complex.get_Morse_function_value(u) < complex.get_Morse_function_value(v))
	    std::swap(u, v);

	  if(complex.get_Morse_function_value(u) - complex.get_Morse_function_value(PG[u]) < complex.get_Morse_function_value(u) - complex.get_Morse_function_value(v))
	    PG[u] = v;
	}
    }

    template <class GraphType, class HeightFunctionBase>
    template <class InputIterator>
    void
    T_Morse_Smale_Witten_chain_complex_from_NNG_builder<GraphType, HeightFunctionBase>::
    build_minima_map(InputIterator begin, InputIterator end, std::map<Vertex, Vertex>& PG, std::map<Vertex, Vertex>& minima)const
    {
      minima.clear();

      for(InputIterator it = begin; it != end; it++)
	if(PG[it->second] == it->second)
	  minima.insert(std::make_pair(it->second, it->second));
	else
	  {
	    assert(minima.find(PG[it->second]) != minima.end());
	    minima.insert(std::make_pair(it->second, minima[PG[it->second]]));
	  }
    }

  }//end namespace GT

}//end namespace SBL


#endif

