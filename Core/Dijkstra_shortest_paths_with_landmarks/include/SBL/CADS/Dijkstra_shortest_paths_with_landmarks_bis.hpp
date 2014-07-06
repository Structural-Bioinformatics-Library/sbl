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
    class T_Geodesic_distances_generation;


    /**
       \addPackageComponent{Dijkstra_shortest_paths_with_landmarks, T_Geodesic_distances_generation,
       
       brief todo,

       details todo.
       }
    */
    template <class Graph, class IsLandmark> //class DistanceBetweenVertices,
    class T_Geodesic_distances_generation 
    {

    public:

      typedef T_Geodesic_distances_generation<Graph, IsLandmark>     Self;

      typedef typename boost::graph_traits<Graph>::vertex_descriptor Vertex;

      typedef typename boost::graph_traits<Graph>::vertex_iterator   vertex_iterator;

      typedef typename boost::graph_traits<Graph>::vertices_size_type vertices_size_type;

      typedef typename boost::graph_traits<Graph>::adjacency_iterator adjacency_iterator;

      typedef typename boost::filter_iterator<IsLandmark, vertex_iterator> Landmarks_iterator;

      enum Color { WHITE, GRAY, BLACK };


    private:

      IsLandmark* m_is_landmark;
      bool        m_is_internal_is_landmark;

    public:
      T_Geodesic_distances_generation(IsLandmark& is_landmark):
	m_is_landmark(&is_landmark),
	m_is_internal_is_landmark(false)
      {
      }
      T_Geodesic_distances_generation(void):
	m_is_landmark(new IsLandmark()),
	m_is_internal_is_landmark(true)
      {
      }
      ~T_Geodesic_distances_generation(void)
      {
	if(this->m_is_internal_is_landmark)
	  delete m_is_landmark;
      }


      static inline Landmarks_iterator landmarks_begin(Graph& G, const IsLandmark& is_landmark = IsLandmark())
      {
	return Landmarks_iterator(is_landmark, boost::vertices(G).first, boost::vertices(G).second);
      }

      static inline Landmarks_iterator landmarks_end(Graph& G, const IsLandmark& is_landmark = IsLandmark())
      {
	return Landmarks_iterator(is_landmark, boost::vertices(G).first, boost::vertices(G).second);
      }

      /// this is useful to preallocate the result to structure to be used in k_dijkstra_on_landmarks
      static inline unsigned count_landmarks(Graph& G, const IsLandmark& is_landmark = IsLandmark())
      {
	return std::distance(Self::landmarks_begin(G), Self::landmarks_end(G));
      }

      /// main function
      /// computes the k shortest distances to other landmarks from each landmark 
      /// and outputs the result to an ostream
      /// it uses  for each landmark a truncated version of dijkstra's algorithm that stops when k other landmarks where visited
      /// the greedy-optimal nature of dijkstra's algorithm guarantees that the distances to these k landmarks are indeed the shortest ones

      ///if k = 0, it stops when all other landmarks were visited
      template <class PredecessorMap, class DistanceMap>
      static void k_dijkstra_on_landmark(Graph& G, Vertex origin, PredecessorMap& pred, DistanceMap& dist, const IsLandmark& is_landmark, unsigned k = 0);

      template <class PredecessorMap, class DistanceMap>
      static void k_dijkstra_on_landmark(Graph& G, Vertex origin, PredecessorMap& pred, DistanceMap& dist, unsigned k = 0)
      {
	Self::k_dijkstra_on_landmark(G, origin, pred, dist, IsLandmark(), k);
      }


    };//end class T_Geodesic_distances_generation

    //Implementation


    template <class Graph, class IsLandmark>
    template<class PredecessorMap, class DistanceMap>
    void T_Geodesic_distances_generation<Graph, IsLandmark>::
    k_dijkstra_on_landmark(Graph& G, Vertex origin, PredecessorMap& pred, DistanceMap& dist, const IsLandmark& is_landmark, unsigned k) 
    {
      unsigned count = Self::count_landmarks(G);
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

      if(!is_landmark(origin))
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
	      FT dist_u_v = G[boost::edge(u,v,G).first];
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
	  if(is_landmark(u))
	    number_of_black_landmarks++;
	}
      
    }

  }//end namespace CADS

}//end namespace SBL




#endif
