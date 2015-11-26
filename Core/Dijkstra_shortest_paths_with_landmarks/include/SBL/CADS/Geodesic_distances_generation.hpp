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


namespace SBL
{
  
  namespace CADS
  {

    //List of classes
    template <class Graph, class LandmarkFunctor, class LandmarkInfo_functor> //class DistanceBetweenVertices,
    class T_Geodesic_distances_generation;


    /**
       \sbl_add_package_main_class{Dijkstra_shortest_paths_with_landmarks, T_Geodesic_distances_generation,
       
       brief todo,

       details todo.
       }
    */
    template <class Graph, class LandmarkFunctor, class LandmarkInfo_functor> //class DistanceBetweenVertices,
    class T_Geodesic_distances_generation 
    {

    public:
      typedef typename boost::graph_traits<Graph>::vertex_descriptor vertex_descriptor;
      typedef typename boost::graph_traits<Graph>::vertex_iterator   vertex_iterator;
      typedef typename boost::graph_traits<Graph>::vertices_size_type vertices_size_type;
      typedef typename boost::graph_traits<Graph>::adjacency_iterator adjacency_iterator;


      // type of the property bundled with the vertex:
      typedef typename boost::vertex_bundle_type<Graph>::type        Vertex_handle;
      // type of the property bundled with the edge:
      typedef typename boost::edge_bundle_type<Graph>::type        Distance_number_type;

      typedef LandmarkFunctor   Landmark_functor;

      enum Color { WHITE, GRAY, BLACK };


    private:
      Graph& m_graph;
      Landmark_functor* m_is_landmark;
      bool              m_is_internal_is_landmark;
      LandmarkInfo_functor landmark_info;

    public:
      T_Geodesic_distances_generation(Graph& g, Landmark_functor& is_landmark):
        m_graph(g),
	m_is_landmark(&is_landmark),
	m_is_internal_is_landmark(false)
      {
      }
      T_Geodesic_distances_generation(Graph& g):
        m_graph(g),
	m_is_landmark(new Landmark_functor()),
	m_is_internal_is_landmark(true)
      {
      }
      ~T_Geodesic_distances_generation(void)
      {
	if(this->m_is_internal_is_landmark)
	  delete m_is_landmark;
      }


      /// this is useful to preallocate the result to structure to be used in k_dijkstra_on_landmarks
      typename Graph::vertices_size_type count_landmarks();

    
      /// main function
      /// computes the k shortest distances to other landmarks from each landmark 
      /// and outputs the result to an ostream
      /// it uses  for each landmark a truncated version of dijkstra's algorithm that stops when k other landmarks where visited
      /// the greedy-optimal nature of dijkstra's algorithm guarantees that the distances to these k landmarks are indeed the shortest ones
      void k_dijkstra_on_landmarks(unsigned k, std::ostream & result, std::ostream & landmarksInfoOutput);


      void k_dijkstra_on_landmark(vertex_descriptor origin, unsigned k, std::ostream & result, std::ostream & landmarksInfoOutput);


    };//end class T_Geodesic_distances_generation

    //Implementation

    template <class Graph, class LandmarkFunctor, class LandmarkInfo_functor>
    typename Graph::vertices_size_type T_Geodesic_distances_generation<Graph, LandmarkFunctor, LandmarkInfo_functor>::
    count_landmarks() {

      typename Graph::vertices_size_type n = 0;

      std::pair<vertex_iterator, vertex_iterator>  iters = boost::vertices(m_graph);
      for(vertex_iterator itb = iters.first; itb != iters.second; itb++) {
        Vertex_handle vh = m_graph[*itb];
        if((*m_is_landmark)( vh )) {
	  n++;
        }
      }
      std::cout << "number of landmarks: " << n << std::endl;
      return n;
    }


    template <class Graph, class LandmarkFunctor, class LandmarkInfo_functor>
    void T_Geodesic_distances_generation<Graph, LandmarkFunctor, LandmarkInfo_functor>::
    k_dijkstra_on_landmarks(unsigned k, std::ostream & result, std::ostream & landmarksInfoOutput) {

      typename Graph::vertices_size_type n = 0;

      //std::cout << "Here...\n";
      std::pair<vertex_iterator, vertex_iterator>  iters = boost::vertices(m_graph);
      for(vertex_iterator itb = iters.first; itb != iters.second; itb++) {
        Vertex_handle vh = m_graph[*itb];
        if((*m_is_landmark)( vh )) {
	  landmarksInfoOutput << landmark_info(vh) << " ";
	  this->k_dijkstra_on_landmark(*itb,k,result,landmarksInfoOutput);
	  result << std::endl;
	  landmarksInfoOutput << std::endl;
	  n++;
        }
      }
      //std::cout << "number of landmarks: " << n << std::endl;
    }


    template <class Graph, class LandmarkFunctor, class LandmarkInfo_functor>
    void T_Geodesic_distances_generation<Graph, LandmarkFunctor, LandmarkInfo_functor>::
    k_dijkstra_on_landmark(vertex_descriptor origin, unsigned k, std::ostream & result, std::ostream & landmarksInfoOutput) {
      if(!(*m_is_landmark)(m_graph[origin])) {
        std::cerr<<"Origin is not a landmark"<<std::endl;
        exit(1);
      }


      //pred is not necessary for our application but let's keep it anyway
      std::vector<vertex_descriptor> pred(num_vertices(m_graph));


      typedef boost::vector_property_map<Distance_number_type> DistanceMap;
      DistanceMap dist(num_vertices(m_graph));
    
    
      std::vector<Color> color(num_vertices(m_graph));


      //  for each vertex u in V (This loop is not run in dijkstra_shortest_paths_no_init)
      //     d[u] := infinity
      //     p[u] := u
      //     color[u] := WHITE
      //   end for

      std::pair<vertex_iterator, vertex_iterator> vp;
      for (vp = vertices(m_graph); vp.first != vp.second; ++vp.first) {
        dist[*vp.first] = std::numeric_limits<Distance_number_type>::max();
        pred[*vp.first] = *vp.first;
        color[*vp.first] = WHITE;
      }

      vertices_size_type number_of_black_landmarks=0;

      //mutable_priority_queue<Distance_number_type,vertex_descriptor> Q;

      typedef std::less<Distance_number_type> Compare;
      Compare compare;



      typedef boost::vector_property_map<std::size_t> IndexInHeapMap;
      IndexInHeapMap index_in_heap(num_vertices(m_graph));

    
      typedef boost::d_ary_heap_indirect<vertex_descriptor, 4, IndexInHeapMap, DistanceMap, Compare > MutableQueue;
      MutableQueue Q(dist, index_in_heap, compare);




      //   color[s] := GRAY
      //   d[s] := 0
      //   INSERT(Q, s)

      color[origin] = GRAY;
      dist[origin] = 0;
      Q.push(origin);

      while (!Q.empty() && (number_of_black_landmarks<=k) ) { //the origin is  a black landmark, so i need k+1
	// u := EXTRACT-MIN(Q)
        vertex_descriptor u = Q.top();
        Q.pop();

	//     S := S U { u }

        std::pair<adjacency_iterator, adjacency_iterator> vp;
	// for each vertex v in Adj[u]
        for (vp = adjacent_vertices(u,m_graph); vp.first != vp.second; ++vp.first) {
	  vertex_descriptor v=*vp.first;
	  //       if (w(u,v) + d[u] < d[v])
	  //Distance_number_type dist_u_v = distance(m_graph[u],m_graph[v]);
	  Distance_number_type dist_u_v = m_graph[boost::edge(u,v,m_graph).first];
	  if(dist_u_v + dist[u] < dist[v]) {
	    //         d[v] := w(u,v) + d[u]
	    dist[v] = dist_u_v + dist[u];
	    //         p[v] := u
	    pred[v] = u;
	    //         if (color[v] = WHITE)
	    //           color[v] := GRAY
	    //           INSERT(Q, v)
	    if(color[v] == WHITE) {
	      color[v] = GRAY;
	      Q.push(v);
	    }
	    //         else if (color[v] = GRAY)
	    //           DECREASE-KEY(Q, v)
	    else if(color[v] == GRAY){
	      Q.update(v);
	    }
	  }
	  //       else
	  //         ...
        }
        color[u] = BLACK;
        if((*m_is_landmark)( m_graph[u]))
	  number_of_black_landmarks++;
      }

      typedef std::vector<Distance_number_type> Vector;
      Vector resvec(k);
      typename Vector::size_type o=0;
    
      std::pair<vertex_iterator, vertex_iterator>  iters = boost::vertices(m_graph);
      for(vertex_iterator itb = iters.first; itb != iters.second; itb++) 
        if((*m_is_landmark)( m_graph[*itb] ) && (color[*itb] == BLACK) && (*itb!=origin))
          resvec[o++] = dist[*itb] ;
        
          
          
    
      if(o!=k){
	std::cerr<<"Something's wrong"<<std::endl;
	std::cerr<<"o: "<<o<<"k: "<<k<<std::endl;
	std::cerr<<"number_of_black_landmarks: "<<number_of_black_landmarks<<std::endl;
	exit(1);
      }
    
      std::sort(resvec.begin(),resvec.end());
    
      for(typename Vector::iterator it=resvec.begin();it!=resvec.end();it++){
	result<<*it<<" ";
	landmarksInfoOutput<<*it<<" ";
      }
    



    }

  }//end namespace CADS

}//end namespace SBL




#endif
