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
#ifndef _SBL_CADS_GREEDY_SELECTION_HPP_
#define _SBL_CADS_GREEDY_SELECTION_HPP_

/**
   \file Greedy_selection.hpp
   \brief Generic greedy selection algorithm.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 

   \li SBL/CADS/Union_find.hpp
 
   <b>External Dependency list</b> :

   \li boost/graph

   \li CGAL
*/

#ifndef BOOST_NO_HASH
#define BOOST_NO_HASH
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_GRAPH_DIJKSTRA_SHORTEST_PATHS_HPP_
#define _BOOST_GRAPH_DIJKSTRA_SHORTEST_PATHS_HPP_
#include <boost/graph/dijkstra_shortest_paths.hpp>
#endif

#ifndef _STL_SET_
#define _STL_SET_
#include <set>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif

#ifndef _CGAL_UNCERTAIN_H_
#define _CGAL_UNCERTAIN_H_
#include <CGAL/Uncertain.h>
#endif

namespace SBL
{

  namespace CADS
  {

    //List of classes
    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    class T_Greedy_selection;

    /**
       \sbl_add_package_main_class{Greedy_selection, T_Greedy_selection,
       Generic greedy selection algorithm of arrangements of cells.,

       \details Note that the algorithm uses arrangments of cells
       instead of cells: this is because we do not know for sure what is
       a cell\, but we have to deal in any cases with arrangements. 

       The algorithm first compute a graph of intersection of the
       arrangements of cells\, allowing to find quickly the changes of
       weight of the arrangements during the algorithm. 

     
       Second it creates a priority queue of the arrangements with
       respect to their weight\, computed from
       GetWeightOfArrangment. When selecting an arrangement\, only the
       top of the priority queue is inspected: its weight is updated
       related to the previously selected neighbors\, and compared to the
       next top of the priority queue. If it remains the top\, it is the
       selection and it is added as selected neighbor to its neighbors\,
       otherwise it is reinserted in the priority queue and the next top
       is inspected.

       }
    */
    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    class T_Greedy_selection
    {
      //Public Types

    public:

      typedef T_Greedy_selection<Arrangement, 
				 GetWeightOfArrangement,
				 GetOverlappingArrangements>   Self;

      typedef typename GetWeightOfArrangement::FT              FT;

    private:

      class Arrangement_property;

      typedef boost::property
      <boost::edge_index_t, int, 
       boost::property<boost::edge_weight_t, int> >        Edge_properties;

      typedef boost::adjacency_list<boost::vecS, 
				    boost::vecS, 
				    boost::undirectedS, 
				    Arrangement_property,
				    Edge_properties>       Intersection_graph;

      typedef boost::graph_traits<Intersection_graph>      Intersection_graph_traits;

      typedef typename Intersection_graph_traits::
      vertex_descriptor                                    Vertex;

      typedef typename Intersection_graph_traits::
      edge_descriptor                                      Edge;

      typedef typename Intersection_graph_traits::
      vertex_iterator                                      Vertices_iterator;

      typedef typename Intersection_graph_traits::
      out_edge_iterator                                    Out_edges_iterator;

      class Is_larger_weight;

      typedef std::set<Vertex, Is_larger_weight>           Priority_queue;

      typedef std::map<Arrangement, Vertex>                Arrangement_to_vertex_map;

      typedef CADS::Union_find_default                     Union_find;

      //Attributes

    private:

      Intersection_graph          m_graph;

      GetWeightOfArrangement*     m_get_weight;

      GetOverlappingArrangements* m_get_overlap;

      bool                        m_is_internal_get_weight;

      bool                        m_is_internal_get_overlap;

      Priority_queue              m_priority_queue;

      Arrangement_to_vertex_map   m_arrangement_map;

      unsigned                    m_initial_selection_size;

      FT                          m_selection_weight;

      Union_find                  m_union_find;

      //Constructor

    public:

      template <class InputIterator>
      inline T_Greedy_selection(InputIterator begin, InputIterator end,
				GetWeightOfArrangement* get_weight = NULL,
				GetOverlappingArrangements* get_overlap = NULL);

      inline ~T_Greedy_selection(void);

      //Operations

    public:

      //Select an arrangement and update the data structures
      inline Arrangement operator()(void);

      //Enforce the selection of a particular arrangement associated to
      //the input vertex. Return false if the arrangement was already
      //selected, true otherwise. Note that the vertex is also the index
      //of the arrangement in the input range of arrangements.
      inline bool operator()(Vertex v);

      //Enforce the selection of a particular arrangement. Precondition:
      //the arrangement was registered during the construction
      //phase. Return false if the arrangement was already selected,
      //true otherwise.
      inline bool operator()(Arrangement A);

      //Enforce the selection of a minimal number of arrangements such
      //that the number of connected components is decreased by one. The
      //number of connected components has to be larger than one. Here,
      //the weight of arrangements is not considered.
      template <class OutputIterator>
      inline OutputIterator decrease_number_of_connected_components(OutputIterator out);

      //Reset the data structures
      inline void reset(void);

      //Accessors

    public:

      inline bool is_selected(Arrangement A)const;

      inline unsigned size_of_selection(void)const;

      inline unsigned number_of_remaining_arrangements(void)const;

      inline const FT& weight_of_selection(void)const;

      inline unsigned number_of_connected_components_in_selection(void)const;

      //Initializing the data structures

    private:

      template <class InputIterator>
      inline void construct_intersection_graph(InputIterator begin, InputIterator end);

      inline void construct_priority_queue(void);

      inline void initialize_union_find(void);

      inline void update_selection(Vertex v);

      inline Vertex find_selection(void);

    };//end class T_Greedy_selection

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    class T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::Arrangement_property
    {

    private:

      Arrangement             m_A;

      FT                      m_weight;

      GetWeightOfArrangement* m_get_weight;

      bool                    m_is_selected;
    
      bool                    m_has_new_neighbors;

      std::list<Arrangement>  m_selected_neighbors;

    public:

      inline Arrangement_property(void)
	: m_A(),
	  m_weight(0),
	  m_get_weight(NULL),
	  m_is_selected(false),
	  m_has_new_neighbors(false)
      {
	assert(false);
      }

      inline Arrangement_property(Arrangement A, GetWeightOfArrangement& get_weight)
	: m_A(A),
	  m_weight(get_weight(A)),
	  m_get_weight(&get_weight),
	  m_is_selected(false),
	  m_has_new_neighbors(false)
      {
      }

    public:

      inline Arrangement get_arrangement(void)const
      {
	return this->m_A;
      }

      inline const FT& get_weight(void)const
      {
	return this->m_weight;
      }

      inline bool is_selected(void)const
      {
	return this->m_is_selected;
      }

      inline void set_selected(void)
      {
	this->m_is_selected = true;
      }

    public:

      inline void add_selected_neighbor(Arrangement A)
      {
	this->m_selected_neighbors.push_back(A);
	this->m_has_new_neighbors = true;
      }

      inline unsigned number_of_selected_neighbors(void)const
      {
	return this->m_selected_neighbors.size();
      }

      inline void reset(void)
      {
	this->m_selected_neighbors.clear();
	if(this->m_get_weight != NULL)
	  this->m_weight = (*this->m_get_weight)(this->m_A);
	this->m_is_selected = false;
      }

      inline void update_weight(void)
      {
	std::cout << "begin update weight" << std::endl;
	if(!this->m_has_new_neighbors)
	  return;

	if(this->m_get_weight == NULL)
	  return;

	std::cout << "eventually compute the weight" << std::endl;
	this->m_has_new_neighbors = false;

	this->m_selected_neighbors.push_back(this->m_A);
	FT all = (*this->m_get_weight)(this->m_selected_neighbors.begin(), 
				       this->m_selected_neighbors.end());
	std::cout << "all : " << all << std::endl;
	this->m_selected_neighbors.pop_back();
	FT all_minus_this = (*this->m_get_weight)(this->m_selected_neighbors.begin(), 
						  this->m_selected_neighbors.end());
	std::cout << "all_minus_this : " << all_minus_this << std::endl;

	FT diff = all - all_minus_this;

	std::cout << "diff : " << diff << std::endl;
	
	CGAL::Uncertain<bool> b(all > all_minus_this);

	std::cout << "compare : " << b.is_certain() << " " << b << std::endl;
	if(b.is_certain() && b)
	  this->m_weight = all - all_minus_this;
	else
	  this->m_weight = 0;
	std::cout << "end update weight" << std::endl;
      }

    public:

      friend inline bool operator<(const Arrangement_property& Ap_1, const Arrangement_property& Ap_2)
      {
	CGAL::Uncertain<bool> b(Ap_1.m_weight < Ap_2.m_weight);
	if(b.is_certain())
	  return b;
	else
	  return false;
      }

    };//end class Arrangement_property

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    class T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::Is_larger_weight
    {

    private:

      const Intersection_graph& m_graph;

    public:

      Is_larger_weight(const Intersection_graph& graph)
	: m_graph(graph)
      {
      }

    public:

      bool operator()(Vertex u, Vertex v)const
      {
	if(this->m_graph[v] < this->m_graph[u])
	  return true;
	else if(this->m_graph[u] < this->m_graph[v])
	  return false;
	else
	  return v < u;
      }

    };//end class Is_larger_weight

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    template <class InputIterator>
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    T_Greedy_selection(InputIterator begin, InputIterator end, 
		       GetWeightOfArrangement* get_weight, 
		       GetOverlappingArrangements* get_overlap)
      : m_get_weight((get_weight == NULL) ? (new GetWeightOfArrangement()) : get_weight),
	m_get_overlap((get_overlap == NULL) ? (new GetOverlappingArrangements(begin, end)) : get_overlap),
	m_is_internal_get_weight(get_weight == NULL),
	m_is_internal_get_overlap(get_overlap == NULL),
	m_priority_queue(this->m_graph),
	m_selection_weight(0)
    {
      std::list<Arrangement> arrangements;
      (*this->m_get_overlap)(std::back_inserter(arrangements));
      this->construct_intersection_graph(arrangements.begin(), arrangements.end());
      this->construct_priority_queue();
      this->initialize_union_find();
    }

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    ~T_Greedy_selection(void)
    {
      if(this->m_is_internal_get_weight)
	delete this->m_get_weight;
      if(this->m_is_internal_get_overlap)
	delete this->m_get_overlap;
    }

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    Arrangement
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    operator()(void)
    {
      assert(!this->m_priority_queue.empty());

      Vertex v = this->find_selection();
      this->update_selection(v);

      return this->m_graph[v].get_arrangement();
    }

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    bool
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    operator()(Vertex v)
    {
      if(this->m_graph[v].is_selected())
	return false;

      this->m_priority_queue.erase(this->m_priority_queue.find(v));

      this->update_selection(v);

      return true;
    }

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    bool
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    operator()(Arrangement A)
    {
      assert(this->m_arrangement_map.find(A) != this->m_arrangement_map.end());   

      return (*this)(this->m_arrangement_map.find(A)->second);
    }

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    template <class OutputIterator>
    OutputIterator 
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    decrease_number_of_connected_components(OutputIterator out)
    {
      assert(this->number_of_connected_components_in_selection() > 1);

      std::vector<Vertex> shortest_path;

      for(typename Union_find::Leaders_iterator
	    leader_it = this->m_union_find.leaders_begin(); 
	  leader_it != this->m_union_find.leaders_end(); leader_it++)
	if(this->m_graph[(*leader_it)->get_union_find_index()].is_selected())
	  for(typename Union_find::Independent_set_iterator 
		it = this->m_union_find.independent_set_begin(*leader_it); 
	      it != this->m_union_find.independent_set_end(*leader_it);  it++)
	    {
	      std::vector<int> p;
	      p.reserve(boost::num_vertices(this->m_graph)); 
	      p.resize(boost::num_vertices(this->m_graph));
	      std::vector<int> d;
	      d.reserve(boost::num_vertices(this->m_graph)); 
	      d.resize(boost::num_vertices(this->m_graph));
	    
	      boost::dijkstra_shortest_paths(this->m_graph, (*it)->get_union_find_index(), 
					     boost::predecessor_map(boost::make_iterator_property_map(p.begin(), boost::get(boost::vertex_index, this->m_graph))).
					     distance_map(boost::make_iterator_property_map(d.begin(), boost::get(boost::vertex_index, this->m_graph))));

	      
	      for(typename Union_find::Leaders_iterator
		    leader_jt = leader_it; 
		  leader_jt != this->m_union_find.leaders_end(); leader_jt++)
		if(this->m_graph[(*leader_jt)->get_union_find_index()].is_selected() &&
		   leader_jt != leader_it)
		  for(typename Union_find::Independent_set_iterator 
			jt = this->m_union_find.independent_set_begin(*leader_jt); 
		      jt != this->m_union_find.independent_set_end(*leader_jt);  jt++)
		    if(shortest_path.empty() || d[(*jt)->get_union_find_index()] < shortest_path.size())
		      {
			shortest_path.clear();
			Vertex u = (*jt)->get_union_find_index();
			while(p[u] != u)
			  {
			    shortest_path.push_back(u);
			    u = p[u];
			  }
		      }
	    }//end shortest path between it and any other selected c.c
	      
      for(unsigned i = 0; i < shortest_path.size(); i++)
	{
	  Vertex v = shortest_path[i];
	  (*this)(v);
	  *out = this->m_graph[v].get_arrangement();
	  out++;
	}

      return out;
    }

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    void
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    reset(void)
    {
      std::pair<Vertices_iterator, Vertices_iterator> vertices_range = boost::vertices(this->m_graph);
      for(Vertices_iterator it = vertices_range.first; it != vertices_range.second; it++)
	this->m_graph[*it].reset();

      this->construct_priority_queue();
      this->m_selection_weight = 0;
      this->m_union_find.reset();
    }
  

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    bool
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    is_selected(Arrangement A)const
    {
      assert(this->m_arrangement_map.find(A) != this->m_arrangement_map.end());
      return this->m_graph[this->m_arrangement_map.find(A)->second].is_selected();
    }

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    unsigned 
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    size_of_selection(void)const
    {
      return this->m_initial_selection_size - this->m_priority_queue.size();
    }
  
    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    unsigned 
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    number_of_remaining_arrangements(void)const
    {
      return this->m_priority_queue.size();
    }

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    const typename T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::FT& 
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    weight_of_selection(void)const
    {
      return this->m_selection_weight;
    }

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    unsigned
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    number_of_connected_components_in_selection(void)const
    {
      return 
	this->m_union_find.get_number_of_independent_sets() - this->number_of_remaining_arrangements();
    }

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    template <class InputIterator>
    void
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    construct_intersection_graph(InputIterator begin, InputIterator end)
    {
      this->m_graph.clear();
      for(InputIterator it = begin; it != end; it++)
	{
	  Vertex v = boost::add_vertex(Arrangement_property(*it, *this->m_get_weight), this->m_graph);
	  this->m_arrangement_map.insert(std::make_pair(*it, v));
	}

      for(Vertices_iterator it = boost::vertices(this->m_graph).first;
	  it != boost::vertices(this->m_graph).second; it++)
	{
	  std::vector<Arrangement> arrangements;
	  (*this->m_get_overlap)(this->m_graph[*it].get_arrangement(), std::back_inserter(arrangements));
	  for(unsigned i = 0; i < arrangements.size(); i++)
	    {
	      Edge e = boost::add_edge(*it, this->m_arrangement_map[arrangements[i] ], this->m_graph).first;
	      boost::put(boost::edge_weight , this->m_graph , e , 1);
	    }
	}
    
    }

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    void
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    construct_priority_queue(void)
    {
      this->m_priority_queue.clear();
      std::pair<Vertices_iterator, Vertices_iterator> vertices_range = boost::vertices(this->m_graph);
      for(Vertices_iterator it = vertices_range.first; it != vertices_range.second; it++)
	this->m_priority_queue.insert(*it);

      this->m_initial_selection_size = this->m_priority_queue.size();
    }

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    void
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    initialize_union_find(void)
    {
      std::pair<Vertices_iterator, Vertices_iterator> vertices_range = boost::vertices(this->m_graph);
      for(Vertices_iterator it = vertices_range.first; it != vertices_range.second; it++)
	this->m_union_find.make_set();
    }

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    void
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    update_selection(Vertex v)
    {
      this->m_graph[v].set_selected();

      std::pair<Out_edges_iterator, Out_edges_iterator> 
	edges_range = boost::out_edges(v, this->m_graph);
      for(Out_edges_iterator it = edges_range.first; it != edges_range.second; it++)
	{
	  Vertex u = boost::target(*it, this->m_graph);
	  if(this->m_graph[u].is_selected())
	    {
	      this->m_union_find.union_sets(this->m_union_find[u], this->m_union_find[v]);
	      continue;
	    }
	  this->m_graph[u].add_selected_neighbor(this->m_graph[v].get_arrangement());
	}

      this->m_selection_weight += this->m_graph[v].get_weight();
    }

    template <class Arrangement, class GetWeightOfArrangement, class GetOverlappingArrangements>
    typename T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::Vertex
    T_Greedy_selection<Arrangement, GetWeightOfArrangement, GetOverlappingArrangements>::
    find_selection(void)
    {
      assert(!this->m_priority_queue.empty());

      Vertex v = *this->m_priority_queue.begin();
      this->m_priority_queue.erase(this->m_priority_queue.begin());

      if(this->m_priority_queue.empty())
	return v;

      this->m_graph[v].update_weight();
      if(!(this->m_graph[v] < this->m_graph[*this->m_priority_queue.begin()]))
	return v;

      this->m_priority_queue.insert(v);
      return this->find_selection();
    }

  }//end namespace CADS

}//end namespace SBL

#endif
