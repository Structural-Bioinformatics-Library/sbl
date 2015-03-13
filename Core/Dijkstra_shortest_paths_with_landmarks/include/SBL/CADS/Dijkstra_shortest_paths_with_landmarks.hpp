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
#ifndef _SBL_CADS_DIJKSTRA_SHORTEST_PATHS_WITH_LANDMARKS_HPP_
#define _SBL_CADS_DIJKSTRA_SHORTEST_PATHS_WITH_LANDMARKS_HPP_


/**
   \file Dijkstra_shortest_paths_with_landmarks.hpp
   \brief TODO.
   \author Alix Lheritier
   \details
   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : 

   \li boost/graph
*/


#ifndef _BOOST_GRAPH_GRAPH_TRAITS_HPP_
#define _BOOST_GRAPH_GRAPH_TRAITS_HPP_
#include <boost/graph/graph_traits.hpp>
#endif

#ifndef _BOOST_GRAPH_DETAIL_D_ARY_HEAP_HPP_
#define _BOOST_GRAPH_DETAIL_D_ARY_HEAP_HPP_
#include <boost/graph/detail/d_ary_heap.hpp>
#endif

#ifndef _STL_ALGORITHM_
#define _STL_ALGORITHM_
#include <algorithm>
#endif

#include <boost/property_map/property_map.hpp>

#include <boost/iterator/filter_iterator.hpp>

namespace SBL
{
  
  namespace CADS
  {

    //List of classes
    template <class Graph, class IsLandmark> //class DistanceBetweenVertices,
    class T_Dijkstra_shortest_paths_with_landmarks;


    /**
       \sbl_add_package_main_class{Dijkstra_shortest_paths_with_landmarks, T_Dijkstra_shortest_paths_with_landmarks,
       
       brief todo,

       details todo.
       }
    */
    template <class Graph, class IsLandmark> //class DistanceBetweenVertices,
    class T_Dijkstra_shortest_paths_with_landmarks 
    {

    public:

      typedef T_Dijkstra_shortest_paths_with_landmarks<Graph, IsLandmark>     Self;

      typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;

      typedef typename boost::graph_traits<Graph>::edge_descriptor Edge;

      typedef typename boost::graph_traits<Graph>::vertex_iterator   vertex_iterator;

      typedef typename boost::graph_traits<Graph>::vertices_size_type vertices_size_type;

      typedef typename boost::graph_traits<Graph>::adjacency_iterator adjacency_iterator;

      enum Color { WHITE, GRAY, BLACK };

      /// this is useful to preallocate the result to structure to be used in k_dijkstra_on_landmarks
      template <class OutputIterator>
      static inline OutputIterator get_landmarks(Graph& G, const IsLandmark& is_landmark, OutputIterator out)
      {
	for(vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	  if(is_landmark(*it, G))
	    *out = *it;
	return out;
      }

      /// this is useful to preallocate the result to structure to be used in k_dijkstra_on_landmarks
      template <class OutputIterator>
      static inline OutputIterator get_landmarks(Graph& G, OutputIterator out)
      {
	return Self::get_landmarks(G, IsLandmark(), out);
      }

      /// this is useful to preallocate the result to structure to be used in k_dijkstra_on_landmarks
      static inline unsigned count_landmarks(Graph& G, const IsLandmark& is_landmark = IsLandmark())
      {
	std::list<Vertex> landmarks;
	Self::get_landmarks(G, is_landmark, std::back_inserter(landmarks));
	return landmarks.size();
      }

      template <class DistanceMap, class OutputIterator>
      static inline OutputIterator
      get_landmark_shortest_distances(Graph& G, Vertex u, DistanceMap& dist, const IsLandmark& is_landmark, OutputIterator out);

      template <class DistanceMap, class OutputIterator>
      static inline OutputIterator
      get_landmark_shortest_distances(Graph& G, Vertex u, DistanceMap& dist, OutputIterator out)
      { 
	return Self::get_landmark_shortest_distances(G, u, dist, IsLandmark(), out);
      }

      template <class PredecessorMap, class OutputIterator>
      static inline OutputIterator
      get_shortest_path_to_landmark(Graph& G, Vertex u, Vertex v, PredecessorMap& pred, const IsLandmark& is_landmark, OutputIterator out);

      template <class PredecessorMap, class OutputIterator>
      static inline OutputIterator
      get_shortest_path_to_landmark(Graph& G, Vertex u, Vertex v, PredecessorMap& pred, OutputIterator out)
      {
	return Self::get_shortest_path_to_landmark(G, u, v, pred, IsLandmark(), out);
      }

      /// main function
      /// computes the k shortest distances to other landmarks from each landmark 
      /// and outputs the result to an ostream
      /// it uses  for each landmark a truncated version of dijkstra's algorithm that stops when k other landmarks where visited
      /// the greedy-optimal nature of dijkstra's algorithm guarantees that the distances to these k landmarks are indeed the shortest ones

      ///if k = 0, it stops when all other landmarks were visited
      template <class PredecessorMap, class DistanceMap, class WeightMap>
      inline void operator()(Graph& G, Vertex origin, PredecessorMap& pred, DistanceMap& dist, const IsLandmark& is_landmark, WeightMap& weights, unsigned k = 0)const;

      template <class PredecessorMap, class DistanceMap, class WeightMap>
      inline void operator()(Graph& G, Vertex origin, PredecessorMap& pred, DistanceMap& dist, WeightMap& weights, unsigned k = 0)const
      {
	Self::operator()(G, origin, pred, dist, IsLandmark(), weights, k);
      }

      template <class PredecessorMap, class DistanceMap>
      inline void operator()(Graph& G, Vertex origin, PredecessorMap& pred, DistanceMap& dist, const IsLandmark& is_landmark, unsigned k = 0)const
      { 
	typename boost::property_map<Graph, boost::edge_weight_t>::type weights = boost::get(boost::edge_weight, G);
	Self::operator()(G, origin, pred, dist, is_landmark, weights, k);
      }

      template <class PredecessorMap, class DistanceMap>
      inline void operator()(Graph& G, Vertex origin, PredecessorMap& pred, DistanceMap& dist, unsigned k = 0)const
      {
	typename boost::property_map<Graph, boost::edge_weight_t>::type weights = boost::get(boost::edge_weight, G);
	Self::operator()(G, origin, pred, dist, IsLandmark(), weights, k);
      }


    };//end class T_Dijkstra_shortest_paths_with_landmarks

    //Implementation

    template <class Graph, class IsLandmark>
    template <class DistanceMap, class OutputIterator>
    OutputIterator
    T_Dijkstra_shortest_paths_with_landmarks<Graph, IsLandmark>::
    get_landmark_shortest_distances(Graph& G, Vertex u, DistanceMap& dist, const IsLandmark& is_landmark, OutputIterator out)
    { 
      assert(is_landmark(u, G));
      std::vector<Vertex> landmarks;
      Self::get_landmarks(G, is_landmark, std::back_inserter(landmarks));
      for(unsigned i = 0; i < landmarks.size(); i++)
	if(landmarks[i] != u)
	  *out = std::make_pair(landmarks[i], dist[landmarks[i] ]);
	  
      return out;
    }

    template <class Graph, class IsLandmark>
    template <class PredecessorMap, class OutputIterator>
    OutputIterator
    T_Dijkstra_shortest_paths_with_landmarks<Graph, IsLandmark>::
    get_shortest_path_to_landmark(Graph& G, Vertex u, Vertex v, PredecessorMap& pred, const IsLandmark& is_landmark, OutputIterator out)
    { 
      assert(is_landmark(u, G) && is_landmark(v, G));

      std::list<Edge> edges;
      while(pred[v] != v)
	{
	  edges.push_front(boost::edge(pred[v], v, G).first);
	  v = pred[v];
	}
	
      if(v == u)
	return std::copy(edges.begin(), edges.end(), out);
      else
	return out;
    }
    

    template <class Graph, class IsLandmark>
    template<class PredecessorMap, class DistanceMap, class WeightMap>
    void T_Dijkstra_shortest_paths_with_landmarks<Graph, IsLandmark>::
    operator()(Graph& G, Vertex origin, PredecessorMap& pred, DistanceMap& dist, const IsLandmark& is_landmark, WeightMap& weights, unsigned k)const 
    {
      unsigned count = Self::count_landmarks(G, is_landmark);
      if(k == 0 || k > count)
	k = count;

      typedef typename DistanceMap::value_type FT;

      //  for each vertex u in V (This loop is not run in dijkstra_shortest_paths_no_init)
      //     d[u] := infinity
      //     p[u] := u
      //     color[u] := WHITE
      //   end for

      std::vector<Color> color(num_vertices(G));
      std::pair<vertex_iterator, vertex_iterator> vp;
      for(vertex_iterator it = vertices(G).first; it != vertices(G).second; ++it)
	{
	  dist[*it] = std::numeric_limits<FT>::max();
	  pred[*it] = *it;
	  color[*it] = WHITE;
	}

      if(!is_landmark(origin, G))
	return;

      unsigned number_of_black_landmarks = 0;

      typedef std::less<FT> Compare;
      Compare compare;

      typedef boost::vector_property_map<unsigned> IndexInHeapMap;
      IndexInHeapMap index_in_heap(num_vertices(G));
    
      typedef boost::d_ary_heap_indirect<Vertex, 4, IndexInHeapMap, DistanceMap, Compare > MutableQueue;
      MutableQueue Q(dist, index_in_heap, compare);

      //   color[s] := GRAY
      //   d[s] := 0
      //   INSERT(Q, s)

      color[origin] = GRAY;
      dist[origin] = 0;
      Q.push(origin);
      
      while(!Q.empty() && number_of_black_landmarks <= k)
	{ //the origin is  a black landmark, so i need k+1
	  // u := EXTRACT-MIN(Q)
	  Vertex u = Q.top();
	  Q.pop();
	
	  //     S := S U { u }

	  std::pair<adjacency_iterator, adjacency_iterator> vp;
	  // for each vertex v in Adj[u]
	  for (vp = adjacent_vertices(u,G); vp.first != vp.second; ++vp.first)
	    {
	      Vertex v=*vp.first;
	      //       if (w(u,v) + d[u] < d[v])
	      //FT dist_u_v = distance(G[u],G[v]);
	      FT dist_u_v = weights[boost::edge(u,v,G).first];
	      if(dist_u_v + dist[u] < dist[v]) {
		//         d[v] := w(u,v) + d[u]
		dist[v] = dist_u_v + dist[u];
		//         p[v] := u
		pred[v] = u;
		//         if (color[v] = WHITE)
		//           color[v] := GRAY
		//           INSERT(Q, v)
		if(color[v] == WHITE)
		  {
		    color[v] = GRAY;
		    Q.push(v);
		  }
		//         else if (color[v] = GRAY)
		//           DECREASE-KEY(Q, v)
		else if(color[v] == GRAY)
		  {
		    Q.update(v);
		  }
	      }
	      //       else
	      //         ...
	    }
	  color[u] = BLACK;
	  if(is_landmark(u, G))
	    number_of_black_landmarks++;
	}
      
    }

  }//end namespace CADS

}//end namespace SBL




#endif
