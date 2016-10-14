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

// #include <SBL/IO/Index_wrapper.hpp>

namespace SBL
{ 

  namespace GT
  { 

    //List of classes
    template <class GraphType, class NT>
    class T_Distance_default_for_graph;
    template <class GraphType, class MorseFunction, class DistanceFunction, class StableManifoldTraits>
    class T_Morse_Smale_Witten_chain_complex_from_NNG_builder;
  
    /**
       \sbl_add_package_main_class{Morse_Smale_Witten_chain_complex, T_Distance_default_for_graph,
       Base distance over vertices of a graph,

       \details It is 1 if there is an edge between two vertices\, 0 otherwise.

       \tparam GraphType Type for the input graph.

       \tparam NT Number type.

       }
    */
    template <class GraphType, class NT>
    class T_Distance_default_for_graph
    {

      //Types

    public:

      typedef T_Distance_default_for_graph<GraphType, NT>                Self;

      //Here, a point is an index. We need to provide a serializable
      //wrapper allowing to change the index system
      
      typedef typename boost::graph_traits<GraphType>::vertex_descriptor Vertex;
      //typedef typename SBL::IO::T_Index_wrapper<Vertex> Point;
      typedef Vertex                                                     Point;

      typedef NT                                                         FT;
 
      //!\name Attributes
      //! @{

    private:

      const GraphType* m_graph;

      //! @}
      //!\name Constructor
      //! @{

    public:

      inline T_Distance_default_for_graph(const GraphType* graph = NULL);

      //! @}
      //!\name Functor
      //! @{

    public:

      inline FT operator()(const Point& u, const Point& v)const;




    };//end class T_Distance_default_for_graph
  
    /**
       \sbl_add_package_main_class{Morse_Smale_Witten_chain_complex, T_Morse_Smale_Witten_chain_complex_from_NNG_builder,
       Builds the Morse Smale Witten chain complex from a NNG,

       \details 

       Algorithm: 

       \li compute the pseudo gradient graph: create a map from
       vertices to them selves. For each edge e\, let u its highest
       incident vertex\, and v the vertex associated to u in the map:
       if u == v or if (u\,v) has a lower absolute gradient than e\,
       replace v by the other incident vertex of e.

       \li we sort the vertices by increasing height\, and associates
       to each vertex the minimum it flows to. 

       \li run tomato algorithm: when processing the lower star of a
       vertex\, each c.c to map each vertex to its associated cc. If more than one cc\, we just check all
       the different ccs\, and map each vertex .  minima we associate
       the minimum merging several ccs\, check the minimum

       \tparam GraphType Graph from which the complex is constructed.

       \tparam MorseFunction Height function returning the height of a vertex of a given graph.

       }
    */
    template <class GraphType, class MorseFunction, 
	      class DistanceFunction = T_Distance_default_for_graph<GraphType, typename MorseFunction::FT>, 
	      class StableManifoldTraits = T_Stable_manifold_as_list_traits<typename MorseFunction::Point> >
    class T_Morse_Smale_Witten_chain_complex_from_NNG_builder
    {

      //Types

    public:

      typedef T_Morse_Smale_Witten_chain_complex_from_NNG_builder<GraphType, MorseFunction, 
								  DistanceFunction, 
								  StableManifoldTraits>      Self;

      typedef GraphType                                                                      Graph;

      typedef MorseFunction                                                                  Morse_function;

      typedef typename Morse_function::FT                                                    FT;

      typedef boost::graph_traits<GraphType>                                                 Graph_traits;

      typedef typename Graph_traits::vertex_descriptor                                       Vertex;

      typedef T_Morse_Smale_Witten_chain_complex<Morse_function, StableManifoldTraits>       Morse_Smale_Witten_chain_complex;

    private:

      typedef typename Graph_traits::edge_descriptor                                         Edge;

      typedef typename Morse_Smale_Witten_chain_complex::Critical_vertex                     Critical_vertex;

      typedef SBL::CADS::T_Union_find_contains_with_map<Vertex>                              Union_find;

      //! \name Functors
      //! @{

    public:  

      inline void operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex)const;

      inline void operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex, Morse_function& function)const;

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

    template <class GraphType, class NT>
    T_Distance_default_for_graph<GraphType, NT>::
    T_Distance_default_for_graph(const GraphType* graph)
      : m_graph(graph)
    {
      assert(graph != NULL);
    }

    template <class GraphType, class NT>
    NT
    T_Distance_default_for_graph<GraphType, NT>::
    operator()(const Point& u, const Point& v)const
    {
      if(boost::edge(u, v, *this->m_graph).second || boost::edge(v, u, *this->m_graph).second)
	return 1;
      else 
	return 0; 
    }

    template <class GraphType, class MorseFunction, class DistanceFunction, class StableManifoldTraits>
    void
    T_Morse_Smale_Witten_chain_complex_from_NNG_builder<GraphType, MorseFunction, DistanceFunction, StableManifoldTraits>::
    operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex)const
    {
      std::map<Vertex, Vertex> PG;
      this->build_pseudo_gradient_graph(G, complex, PG);

      std::multimap<FT, Vertex> sorted_vertices;
      for(typename Graph_traits::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	sorted_vertices.insert(std::make_pair(complex.get_Morse_function_value(*it), *it));

      std::map<Vertex, Vertex> minima;
      this->build_minima_map(sorted_vertices.begin(), sorted_vertices.end(), PG, minima);

      std::map<Vertex, Critical_vertex> vertices_map;
      for(typename std::multimap<FT, Vertex>::const_iterator it = sorted_vertices.begin(); it != sorted_vertices.end(); it++)
	{
	  Vertex u = it->second;
	  const FT& height = it->first;

	  //We look at the lower star of u:
	  std::set<Vertex> lower_star;
	  for(typename Graph_traits::adjacency_iterator	jt = boost::adjacent_vertices(u, G).first; jt != boost::adjacent_vertices(u, G).second; jt++)
	    //be sure that the vertex is not itself (avoid loop
	    //edges), is under u w.r.t the Morse function and was
	    //already treated
	    if(*jt != u && complex.get_Morse_function_value(*jt) <= height && vertices_map.find(*jt) != vertices_map.end())
	      lower_star.insert(*jt);

	  //If u has no lower star, it is a minimum.
	  if(lower_star.empty())
	    {
	      vertices_map.insert(std::make_pair(u, complex.add_critical_vertex(u, 0)));
	      continue;
	    }

	  //We look at the incident minima
	  std::set<Vertex> incident_minima;
	  for(typename std::set<Vertex>::const_iterator jt = lower_star.begin(); jt != lower_star.end(); jt++)
	    incident_minima.insert(minima[*jt]);

	  //If only one minimum, it is a regular point on the stable manifold of this minimum.
	  if(incident_minima.size() == 1)
	    {
	      Vertex min = minima[*incident_minima.begin()];
	      complex.add_point_to_stable_manifold(u, vertices_map[min]);
	      vertices_map.insert(std::make_pair(u, vertices_map[min]));
	      continue;
	    }

	  //We store all critical vertices corresponding to the minima
	  //of the lower star. We also find the lowest minimum over
	  //all, in case this point as a regular point. 
	  Vertex lowest_min;
	  std::list<Critical_vertex> incident_critical_vertices;
	  for(typename std::set<Vertex>::const_iterator jt = incident_minima.begin(); jt != incident_minima.end(); jt++)
	    {
	      incident_critical_vertices.push_back(vertices_map[minima[*jt]]);
	      if(jt == incident_minima.begin() || complex.get_Morse_function_value(minima[*jt]) < complex.get_Morse_function_value(lowest_min))
		lowest_min = minima[*jt];
	    }

	  //look for a pair of minima not already connected by a saddle.
	  bool is_fully_connected = true;
          for(typename std::set<Vertex>::const_iterator jt = incident_minima.begin(); jt != incident_minima.end() && is_fully_connected; jt++) 
	    for(typename std::set<Vertex>::const_iterator kt = jt; kt != incident_minima.end() && is_fully_connected; kt++) 	  
	      if(kt != jt)
		{
		  std::list<Critical_vertex> common_saddles;
		  complex.get_common_cofaces(vertices_map[minima[*jt]], vertices_map[minima[*kt]], std::back_inserter(common_saddles));
		  if(common_saddles.empty())
		    is_fully_connected = false;
		}

	  //if all pairs are already connected, it is surely not a 1-saddle
	  if(is_fully_connected)
	    {               
	      complex.add_point_to_stable_manifold(u, vertices_map[lowest_min]);                                                          
	      vertices_map.insert(std::make_pair(u, vertices_map[lowest_min]));
	    }
	  //otherwise, we add a 1-saddle, possibly degenerated
	  else
	    {
	      Critical_vertex cu = complex.add_critical_vertex(u, 1);
	      vertices_map.insert(std::make_pair(u, cu));
	      for(typename std::list<Critical_vertex>::const_iterator jt = incident_critical_vertices.begin(); jt != incident_critical_vertices.end(); jt++)
		{
		  assert(!complex.is_face_of(*jt, cu));
		  complex.connect_critical_vertices(cu, *jt);
		}
	    }
	      
	}//end iterate over the vertices of G
    }

    template <class GraphType, class MorseFunction, class DistanceFunction, class StableManifoldTraits>
    void
    T_Morse_Smale_Witten_chain_complex_from_NNG_builder<GraphType, MorseFunction, DistanceFunction, StableManifoldTraits>::
    operator()(const Graph& G, Morse_Smale_Witten_chain_complex& complex, Morse_function& function)const
    {
      complex.set_Morse_function(function);
      Self::operator()(G, complex);
    }

    template <class GraphType, class MorseFunction, class DistanceFunction, class StableManifoldTraits>
    void
    T_Morse_Smale_Witten_chain_complex_from_NNG_builder<GraphType, MorseFunction, DistanceFunction, StableManifoldTraits>::
    build_pseudo_gradient_graph(const Graph& G, Morse_Smale_Witten_chain_complex& complex, std::map<Vertex, Vertex>& PG)const
    {
      DistanceFunction distance(&G);
      PG.clear();
      for(typename Graph_traits::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	PG.insert(std::make_pair(*it, *it));

      for(typename Graph_traits::edge_iterator it = boost::edges(G).first; it != boost::edges(G).second; it++)
	{
	  Vertex u = boost::source(*it, G);
	  Vertex v = boost::target(*it, G);
	  if(complex.get_Morse_function_value(u) < complex.get_Morse_function_value(v) ||
	     (complex.get_Morse_function_value(u) == complex.get_Morse_function_value(v) && u < v))
	    std::swap(u, v);

	  //Normalization by the distance: note that if P[u] = u,
	  //since f(v) < f(u), this means that u was not initialized
	  //(since it is not a local minimum from f(v) < f(u)).
	  Vertex pu = PG[u];
	  FT duv = distance(u, v);
	  FT dupu = distance(u, pu);
	  assert(duv != 0);
	  assert(u == pu || dupu != 0);
	  if(u == PG[u] ||
	     duv *complex.get_Morse_function_value(u) + dupu*complex.get_Morse_function_value(v) < 
	     dupu*complex.get_Morse_function_value(u) + duv *complex.get_Morse_function_value(pu))
	    PG[u] = v;
	}
    }

    template <class GraphType, class MorseFunction, class DistanceFunction, class StableManifoldTraits>
    template <class InputIterator>
    void
    T_Morse_Smale_Witten_chain_complex_from_NNG_builder<GraphType, MorseFunction, DistanceFunction, StableManifoldTraits>::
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

