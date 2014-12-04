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
    class T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder;
  
    /**
       \addPackageComponent{Morse_Smale_Witten_chain_complex, T_Morse_Smale_Witten_chain_complex_from_NNG_builder,
       Builds the Morse Smale Witten chain complex from a NNG,

       \details 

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

    };//end class T_Morse_Smale_Witten_chain_complex_from_weighted_graph_builder

    //Implementation

    template <class GraphType, class HeightFunctionBase>
    void
    T_Morse_Smale_Witten_chain_complex_from_NNG_builder<GraphType, HeightFunctionBase>::
    operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex)const
    {
      std::multimap<FT, Vertex> vertices;
      for(typename Graph_traits::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	vertices.insert(std::make_pair(complex.get_height(*it), *it));
	      
      Union_find uf;
      //records the minima associated to a vertex in UF: it is
      //required to find the minimum associated to a set before
      //merging this set.
      std::vector<Vertex> uf_minima;

      std::map<Vertex, Critical_vertex> vertices_map;
      for(typename std::multimap<FT, Vertex>::const_iterator it = vertices.begin(); it != vertices.end(); it++)
	{
	  const FT& height = it->first;
	  Vertex u = it->second;
	  typename Union_find::Vertex* uf_u = uf.make_set(u);
	  uf_minima.push_back(u);

	  //Gets the lower star of the vertex. Note that when there
	  //are adjacent vertices with the same height, these verticesare in the
	  //lower star iff they have been already processed.
	  std::vector<Vertex> lower_star;
	  for(typename Graph_traits::adjacency_iterator jt = boost::adjacent_vertices(u, G).first; 
	      jt != boost::adjacent_vertices(u, G).second; jt++)
	    if(!(height < complex.get_height(*jt)) && uf.find_vertex(*jt) != NULL)
	      lower_star.push_back(*jt);

	  //If the lower star is empty, it is a minimum
	  if(lower_star.empty())
	    vertices_map.insert(std::make_pair(u, complex.add_critical_vertex(u, 0)));
	  //Looks for the different c.cs of the lower star
	  else 
	    {
	      std::set<typename Union_find::Vertex*> ccs;
	      for(unsigned i = 0; i < lower_star.size(); i++)
		ccs.insert(uf.find_set(uf.find_vertex(lower_star[i])));

	      //If there is only one c.c., it is a point that flows to a minimum
	      if(ccs.size() == 1)
		{
		  complex.add_point_to_stable_manifold(u, vertices_map[uf_minima[(*ccs.begin())->get_union_find_index()]]);
		  uf_minima[uf.union_sets(*ccs.begin(), uf_u)->get_union_find_index()] = uf_minima[(*ccs.begin())->get_union_find_index()];
		}
	      //If there are only two c.c. that are minima, it is a
	      //1-saddle. If one of the c.c. is not a minimum, it is
	      //in a stable manifold.
	      else if(ccs.size() == 2)
		{
		  bool is_min_1 = (complex.get_index(vertices_map[uf_minima[(*ccs.begin())->get_union_find_index()]]) == 0);
		  bool is_min_2 = (complex.get_index(vertices_map[uf_minima[(*ccs.rbegin())->get_union_find_index()]]) == 0);

		  if(is_min_1 && is_min_2)
		    {
		      //we add the critical vertex and connect it to the incident minima.
		      Critical_vertex saddle = complex.add_critical_vertex(u, 1);
		      vertices_map.insert(std::make_pair(u, saddle));
		      for(typename std::set<typename Union_find::Vertex*>::iterator jt = ccs.begin(); jt != ccs.end(); jt++)
			complex.connect_critical_vertices(saddle, vertices_map[uf_minima[(*jt)->get_union_find_index()]]);
		    }
		  else
		    {
		      //we look for the lowest critical vertex  and the point to its stable manifold
		      if(complex.get_height(vertices_map[uf_minima[(*ccs.begin())->get_union_find_index()]]) <
			 complex.get_height(vertices_map[uf_minima[(*ccs.rbegin())->get_union_find_index()]]))
			{
			  complex.add_point_to_stable_manifold(u, vertices_map[uf_minima[(*ccs.begin())->get_union_find_index()]]);
			  uf_minima[uf.union_sets(*ccs.begin(), uf_u)->get_union_find_index()] = uf_minima[(*ccs.begin())->get_union_find_index()];
			}
		      else
			{
			  complex.add_point_to_stable_manifold(u, vertices_map[uf_minima[(*ccs.rbegin())->get_union_find_index()]]);
			  uf_minima[uf.union_sets(*ccs.rbegin(), uf_u)->get_union_find_index()] = uf_minima[(*ccs.rbegin())->get_union_find_index()];
			}
		    }
		}//end 2 cc.

	      //If there are more c.c., at least one is a minimum: we
	      //just pick the lowest minimum and add the point to
	      //stable manifold of the lowest minimum. 
	      else
		{
		  typename Union_find::Vertex* minimum = NULL;
		  for(typename std::set<typename Union_find::Vertex*>::iterator jt = ccs.begin(); jt != ccs.end(); jt++)
		    if(complex.get_index(vertices_map[uf_minima[(*jt)->get_union_find_index()]]) == 0 &&
		       (minimum == NULL || 
			(complex.get_height(vertices_map[uf_minima[(*jt)->get_union_find_index()]]) <
			 complex.get_height(vertices_map[uf_minima[minimum->get_union_find_index()]]))))
		      minimum = *jt;
		  
		  complex.add_point_to_stable_manifold(u, vertices_map[uf_minima[minimum->get_union_find_index()]]);
		  uf_minima[uf.union_sets(minimum, uf_u)->get_union_find_index()] = uf_minima[minimum->get_union_find_index()];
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


  }//end namespace GT

}//end namespace SBL


#endif

