#ifndef _CONNECTED_SUBGRAPHS_FINDER_HPP_
#define _CONNECTED_SUBGRAPHS_FINDER_HPP_

//! \file Connected_subgraphs_finder.hpp
//! \brief Depth-search algorithm of all connected sub-graphs of a graph.
//!
//! \author Tom Dreyfus


#ifndef _BOOST_GRAPH_GRAPH_TRAITS_HPP_
#define _BOOST_GRAPH_GRAPH_TRAITS_HPP_
#include <boost/graph/graph_traits.hpp>
#endif

#ifndef _STL_SET_
#define _STL_SET_
#include<set>
#endif

namespace CADS{

  //List of classes
  class Connected_subgraphs_finder;

  class Connected_subgraphs_finder{
  
    //Public Types

  public:

    typedef Connected_subgraphs_finder Self;
  
    //Constructor

  public:

    Connected_subgraphs_finder(void);

    //Functor

  public:

    template <class Graph, class Vertex, class OutputIterator>
    OutputIterator operator()(const Graph& G, Vertex u, OutputIterator out)const;

    template <class Graph, class OutputIterator>
    OutputIterator operator()(const Graph& G, OutputIterator out)const;

    //Methods
    
  private:

    template <class InputIterator, class VertexContainer>
    void collect_candidates(InputIterator begin, InputIterator end, 
			    const VertexContainer& R, const VertexContainer& X, VertexContainer& P)const;
    
    template <class VertexContainer, class Graph, class OutputIterator>
    OutputIterator run_algorithm(VertexContainer& R, VertexContainer& P, VertexContainer& X,
				 const Graph& G,
				 OutputIterator out)const;

  };//end class T_Connected_subgraphs_finder

  //Implementation

  Connected_subgraphs_finder::Connected_subgraphs_finder(void)
  {
  }

  template <class Graph, class Vertex, class OutputIterator>
  OutputIterator Connected_subgraphs_finder::
  operator()(const Graph& G, Vertex u, OutputIterator out)const
  {
    std::set<typename boost::graph_traits<Graph>::vertex_descriptor>  R;
    std::set<typename boost::graph_traits<Graph>::vertex_descriptor>  P;
    std::set<typename boost::graph_traits<Graph>::vertex_descriptor>  X;

    P.insert(u);
    this->run_algorithm(R, P, X, G, out);
  }

  template <class Graph, class OutputIterator>
  OutputIterator Connected_subgraphs_finder::
  operator()(const Graph& G, OutputIterator out)const
  {
    std::set<typename boost::graph_traits<Graph>::vertex_descriptor>  R;
    std::set<typename boost::graph_traits<Graph>::vertex_descriptor>  P;
    std::set<typename boost::graph_traits<Graph>::vertex_descriptor>  X;

    std::pair<typename boost::graph_traits<Graph>::vertex_iterator,
	      typename boost::graph_traits<Graph>::vertex_iterator>
      p = boost::vertices(G);

    for(typename boost::graph_traits<Graph>::vertex_iterator it = p.first; it != p.second; it++)
      {
	P.clear();
	P.insert(*it);
	this->run_algorithm(R, P, X, G, out);
	X.insert(*it);
      }
  }

  template <class InputIterator, class VertexContainer>
  void Connected_subgraphs_finder::
  collect_candidates(InputIterator begin, InputIterator end, 
		     const VertexContainer& R, const VertexContainer& X, VertexContainer& P)const
  {
    for(InputIterator it = begin; it != end; it++)
      if(R.find(*it) == R.end() && X.find(*it) == X.end())
	P.insert(*it);
  }

  template <class VertexContainer, class Graph, class OutputIterator>
  OutputIterator Connected_subgraphs_finder::
  run_algorithm(VertexContainer& R, VertexContainer& P, VertexContainer& X,
		const Graph& G, OutputIterator out)const
  {
    while(!P.empty())
      {
	typename boost::graph_traits<Graph>::vertex_descriptor u = *P.begin();
	P.erase(P.begin());

	VertexContainer R_new = R;
	R_new.insert(u);
	*out = typename OutputIterator::container_type::value_type(R_new.begin(), R_new.end());
	out++;

	VertexContainer P_new = P;
	std::pair<typename boost::graph_traits<Graph>::adjacency_iterator,
		  typename boost::graph_traits<Graph>::adjacency_iterator>
	  p = boost::adjacent_vertices(u, G);
	this->collect_candidates(p.first, p.second, R_new, X, P_new);

	VertexContainer X_new = X;
	out = this->run_algorithm(R_new, P_new, X_new, G, out);

	X.insert(u);
      }

    return out;
  }

};//end namespace CADS


#endif
