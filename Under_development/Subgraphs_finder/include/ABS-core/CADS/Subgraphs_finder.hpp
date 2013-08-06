#ifndef _SUBGRAPHS_FINDER_HPP_
#define _SUBGRAPHS_FINDER_HPP_

//! \file Subgraphs_finder.hpp
//! \brief Depth-search algorithm of all connected sub-graphs of a graph.
//!
//! \author Tom Dreyfus

/*

  idea of algorithm:

  Given a set of candidates P, i.e any vertex in V[G]/R adjacent to a vertex in R, for each v in P:
  
  -- I add the neighbors of v not in R and not in X to P

*/

#ifndef _BOOST_GRAPH_GRAPH_TRAITS_HPP_
#define _BOOST_GRAPH_GRAPH_TRAITS_HPP_
#include <boost/graph/graph_traits.hpp>
#endif

#ifndef _STL_LIST_
#define _STL_LIST_
#include<list>
#endif

#ifndef _STL_SET_
#define _STL_SET_
#include<set>
#endif

#ifndef _STL_ALGORITHM_
#define _STL_ALGORITHM_
#include<algorithm>
#endif

namespace CADS{

  //List of classes
  class Subgraphs_finder;

  class Subgraphs_finder{
  
    //Public Types

  public:

    typedef Subgraphs_finder Self;
  
    //Constructor

  public:

    T_Subgraphs_finder(void);

    //Functor

  public:

    template <class Graph, class OutputIterator>
    OutputIterator operator()(const Graph& G, OutputIterator out)const;

    //Methods
    
  private:

    template <class Vertex, class Graph>
    bool are_adjacent_vertices(Vertex u, Vertex v, const Graph& G)const;
      
    template <class InputIterator, class Graph, class VertexContainer>
    void init_candidates(InputIterator begin, InputIterator end,
			 const Graph& G, VertexContainer& P)const;

    template <class VertexContainer, class OutputIterator>
    OutputIterator report_maximal_clique(VertexContainer& R, OutputIterator out)const;

    template <class Vertex>
    void select_pivot_vertex(Vertex& u_p)const;

    template <class VertexContainer, class Vertex, class Graph, class OutputIterator>
    OutputIterator compute_R_new(const VertexContainer& R, Vertex u_i, const Graph& G, 
				 OutputIterator out)const;

    template <class VertexContainer, class Vertex, class Graph>
    void compute_P_new(const VertexContainer& P, Vertex u_i, const Graph& G, 
		       VertexContainer& P_new)const;

    template <class VertexContainer, class Vertex, class Graph>
    void compute_X_new(const VertexContainer& X, Vertex u_i, const Graph& G,  
		       VertexContainer& X_new)const;

    template <class InputIterator, class Vertex, 
	      class ResultContainer, class CandidateContainer, class ExcludedContainer,
	      class Graph, class OutputIterator>
    OutputIterator process_candidate_vertex_without_pivot(InputIterator& it, Vertex u_i, 
							  const ResultContainer& R, 
							  CandidateContainer& P, ExcludedContainer& X,
							  const Graph& G, OutputIterator out)const;

    template <class InputIterator,
	      class ResultContainer, class CandidateContainer, class ExcludedContainer,
	      class Graph, class OutputIterator>
    OutputIterator process_candidate_vertices_without_pivot(InputIterator begin, InputIterator end, 
							    const ResultContainer& R, 
							    CandidateContainer& P, ExcludedContainer& X,
							    const Graph& G, OutputIterator out)const;

    template <class InputIterator, class Vertex, 
	      class ResultContainer, class CandidateContainer, class ExcludedContainer,
	      class Graph, class OutputIterator>
    OutputIterator process_candidate_vertex_with_pivot(InputIterator& it, Vertex u_p, 
						       const ResultContainer& R, 
						       CandidateContainer& P, ExcludedContainer& X,
						       const Graph& G, OutputIterator out)const;

    template <class InputIterator,
	      class ResultContainer, class CandidateContainer, class ExcludedContainer,
	      class Graph, class OutputIterator>
    OutputIterator process_candidate_vertices_with_pivot(InputIterator begin, InputIterator end, 
							 const ResultContainer& R, 
							 CandidateContainer& P, ExcludedContainer& X,
							 const Graph& G, OutputIterator out)const;
    
    template <class ResultContainer, class CandidateContainer, class ExcludedContainer,
	      class Graph, class OutputIterator>
    OutputIterator run_algorithm(const ResultContainer& R, CandidateContainer& P, ExcludedContainer& X,
				 const Graph& G, OutputIterator out)const;

  };//end class T_Subgraphs_finder

  struct Select_no_pivot
  {

    //Functor

  public:

    template <class Vertex>
    void operator()(Vertex& u_p)const
    {
      assert(false);
    }

  };//end struct Select_no_pivot

  struct Update_vertex_container_for_cliques
  {

    //Functor

  public:

    template <class VertexContainer, class Vertex, class Graph>
    void operator()(const VertexContainer& C, Vertex u, 
		    const Graph& G, VertexContainer& C_new)const
    {
      std::pair<typename boost::graph_traits<Graph>::adjacency_iterator,
		typename boost::graph_traits<Graph>::adjacency_iterator>
	p = boost::adjacent_vertices(u, G);

      for(typename boost::graph_traits<Graph>::adjacency_iterator it = p.first; it != p.second; it++)
	if(C.find(*it) != C.end())
	  C_new.insert(*it);
    }

  };//end struct Update_vertex_container_for_cliques

  //Implementation

  template <class SelectPivot, class UpdateVertexContainer>
  T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::T_Subgraphs_finder(bool is_using_pivot)
    : m_select_pivot(),
      m_update_vertex_set(),
      m_is_using_pivot(is_using_pivot)
  {
  }

  template <class SelectPivot, class UpdateVertexContainer>
  T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::T_Subgraphs_finder(const SelectPivot& select_pivot)
    : m_select_pivot(select_pivot),
      m_update_vertex_set(),
      m_is_using_pivot(true)
  {
  }

  template <class SelectPivot, class UpdateVertexContainer>
  T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::T_Subgraphs_finder(const UpdateVertexContainer& update_vertex_set, bool is_using_pivot)
    : m_select_pivot(),
      m_update_vertex_set(update_vertex_set),
      m_is_using_pivot(is_using_pivot)
  {
  }

  template <class SelectPivot, class UpdateVertexContainer>
  T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::T_Subgraphs_finder
  (const SelectPivot& select_pivot, 
   const UpdateVertexContainer& update_vertex_set)
    : m_select_pivot(select_pivot),
      m_update_vertex_set(update_vertex_set),
      m_is_using_pivot(true)
  {
  }

  template <class SelectPivot, class UpdateVertexContainer>
  template <class Graph, class OutputIterator>
  OutputIterator T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::
  operator()(const Graph& G, OutputIterator out)const
  {
    typename OutputIterator::container_type::value_type               R;
    std::set<typename boost::graph_traits<Graph>::vertex_descriptor>  P;
    std::set<typename boost::graph_traits<Graph>::vertex_descriptor>  X;

    std::pair<typename boost::graph_traits<Graph>::vertex_iterator,
	      typename boost::graph_traits<Graph>::vertex_iterator>
      p = boost::vertices(G);

    this->init_candidates(p.first, p.second, G, P);
    this->run_algorithm(R, P, X, G, out);
  }

  template <class SelectPivot, class UpdateVertexContainer>
  template <class Vertex, class Graph>
  bool T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::
  are_adjacent_vertices(Vertex u, Vertex v, const Graph& G)const
  {
    return boost::edge(u, v, G).second || boost::edge(v, u, G).second;
  }

  template <class SelectPivot, class UpdateVertexContainer>
  template <class InputIterator, class Graph, class VertexContainer>
  void T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::
  init_candidates(InputIterator begin, InputIterator end,
		  const Graph& G, VertexContainer& P)const
  {
    for(InputIterator it = begin; it != end; it++)
      P.insert(P.end(), *it);
  }
  
  template <class SelectPivot, class UpdateVertexContainer> 
  template <class VertexContainer, class OutputIterator>
  OutputIterator T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::
  report_maximal_clique(VertexContainer& R, OutputIterator out)const
  {
    *out = R;
    out++;
    return out;
  }

  template <class SelectPivot, class UpdateVertexContainer> 
  template <class Vertex>
  void T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::
  select_pivot_vertex(Vertex& u_p)const
  {
    this->m_select_pivot(u_p);
  }

  template <class SelectPivot, class UpdateVertexContainer> 
  template <class VertexContainer, class Vertex, class Graph, class OutputIterator>
  OutputIterator T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::
  compute_R_new(const VertexContainer& R, Vertex u_i, const Graph& G, OutputIterator out)const
  {
    out = std::copy(R.begin(), R.end(), out);
    *out = u_i;
    out++;
    return out;
  }

  template <class SelectPivot, class UpdateVertexContainer> 
  template <class VertexContainer, class Vertex, class Graph>
  void T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::
  compute_P_new(const VertexContainer& P, Vertex u_i, const Graph& G, VertexContainer& P_new)const
  {
    this->m_update_vertex_set(P, u_i, G, P_new);
  }

  template <class SelectPivot, class UpdateVertexContainer> 
  template <class VertexContainer, class Vertex, class Graph>
  void T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::
  compute_X_new(const VertexContainer& X, Vertex u_i, const Graph& G, VertexContainer& X_new)const
  {
    this->m_update_vertex_set(X, u_i, G, X_new);
  }

  template <class SelectPivot, class UpdateVertexContainer> 
  template <class InputIterator, class Vertex, 
	    class ResultContainer, class CandidateContainer, class ExcludedContainer,
	    class Graph, class OutputIterator>
  OutputIterator T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::
  process_candidate_vertex_without_pivot(InputIterator& it, Vertex u_i, 
					const ResultContainer& R, CandidateContainer& P, ExcludedContainer& X,
					const Graph& G, OutputIterator out)const
  {
    ResultContainer    R_new;
    CandidateContainer P_new;
    ExcludedContainer  X_new;

    InputIterator jt = it;
    jt++;
    P.erase(it);
    it = jt;

    this->compute_R_new(R, u_i, G, std::back_inserter(R_new));
    this->compute_P_new(P, u_i, G, P_new);
    this->compute_X_new(X, u_i, G, X_new);
    out = this->run_algorithm(R_new, P_new, X_new, G, out);
    //todo here ???
    X.insert(u_i);

    return out;
  }

  template <class SelectPivot, class UpdateVertexContainer> 
  template <class InputIterator, 
	    class ResultContainer, class CandidateContainer, class ExcludedContainer, 
	    class Graph, class OutputIterator>
  OutputIterator T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::
  process_candidate_vertices_without_pivot(InputIterator begin, InputIterator end, 
					   const ResultContainer& R, CandidateContainer& P, ExcludedContainer& X,
					   const Graph& G, OutputIterator out)const
  {
    InputIterator it = begin;
    while(it != end)
      out = this->process_candidate_vertex_without_pivot(it, *it, R, P, X, G, out);
      
    return out;
  }

  template <class SelectPivot, class UpdateVertexContainer> 
  template <class InputIterator, class Vertex, 
	    class ResultContainer, class CandidateContainer, class ExcludedContainer, 
	    class Graph, class OutputIterator>
  OutputIterator T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::
  process_candidate_vertex_with_pivot(InputIterator& it, Vertex u_p, 
				      const ResultContainer& R, CandidateContainer& P, ExcludedContainer& X, 
				      const Graph& G, OutputIterator out)const
  {
    if(this->are_adjacent_vertices(*it, u_p, G))
      out = this->process_candidate_vertex_without_pivot(it, *it, R, P, X, G, out);
    else 
      it++;

    return out;
  }

  template <class SelectPivot, class UpdateVertexContainer> 
  template <class InputIterator, 
	    class ResultContainer, class CandidateContainer, class ExcludedContainer, 
	    class Graph, class OutputIterator>
  OutputIterator T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::
  process_candidate_vertices_with_pivot(InputIterator begin, InputIterator end, 
					const ResultContainer& R, CandidateContainer& P, ExcludedContainer& X, 
					const Graph& G, OutputIterator out)const
  {
    typename boost::graph_traits<Graph>::vertex_descriptor u_p; 
    this->select_pivot_vertex(u_p);

    InputIterator it = begin;
    while(it != end)
      out = this->process_candidate_vertex_with_pivot(it, u_p, R, P, X, G, out);
      
    return out;
  }

  template <class SelectPivot, class UpdateVertexContainer> 
  template <class ResultContainer, class CandidateContainer, class ExcludedContainer,
	    class Graph, class OutputIterator>
  OutputIterator T_Subgraphs_finder<SelectPivot, UpdateVertexContainer>::
  run_algorithm(const ResultContainer& R, CandidateContainer& P, ExcludedContainer& X,
		const Graph& G, OutputIterator out)const
  {

    if(P.empty() && X.empty())
      return this->report_maximal_clique(R, out);
    else
      if(this->m_is_using_pivot)
	return this->process_candidate_vertices_with_pivot(P.begin(), P.end(), R, P, X, G, out);
      else
	return this->process_candidate_vertices_without_pivot(P.begin(), P.end(), R, P, X, G, out);
  }

};//end namespace CADS


#endif
