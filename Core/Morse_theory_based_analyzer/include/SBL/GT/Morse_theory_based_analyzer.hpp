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
#ifndef _SBL_GT_MORSE_THEORY_BASED_ANALYZER_HPP_
#define _SBL_GT_MORSE_THEORY_BASED_ANALYZER_HPP_

/**
   \file Morse_theory_based_analyzer.hpp
   \brief Analysis of a Morse Smale Witten chain complex
   \author F. Cazals and T. Dreyfus and C. Roth
   \details
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#include<set>
#include <algorithm>
#include <iterator>

#include <boost/graph/adjacency_list.hpp>

#include <SBL/CADS/Union_find.hpp>

namespace SBL
{ 

  namespace GT
  { 

    //List of classes

    //This one is the base one taking the MSWCC in the constructor
    template <class MorseSmaleWittenChainComplex>
    class T_Morse_theory_based_analyzer;
  
    /**
       \sbl_add_package_main_class{Morse_theory_based_analyzer, T_Morse_theory_based_analyzer,
       Analysis of a Morse Smale Witten chain complex,

       \details 

       \tparam MorseSmaleWittenChainComplex Hasse diagram representing the Morse Smale Witten chain complex.
       }
    */
    template <class MorseSmaleWittenChainComplex>
    class T_Morse_theory_based_analyzer
    {

      //Types

    public:

      typedef T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>              Self;
      typedef MorseSmaleWittenChainComplex                                             Morse_Smale_Witten_chain_complex;

      typedef typename MorseSmaleWittenChainComplex::Stable_manifold_traits            Stable_manifold_traits;
      typedef typename MorseSmaleWittenChainComplex::Stable_manifold                   Stable_manifold;
      typedef typename MorseSmaleWittenChainComplex::Critical_vertex                   Critical_vertex;
      typedef typename MorseSmaleWittenChainComplex::FT                                FT;
      typedef typename MorseSmaleWittenChainComplex::Point                             Point;

    private:

      class Is_lower_critical_vertex;
      class Is_lower_pair_of_disconnectivity_vertices;

    public:

      typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::bidirectionalS, Critical_vertex>            Disconnectivity_forest;

      typedef typename boost::graph_traits<Disconnectivity_forest>::vertex_descriptor  Disconnectivity_vertex;

      typedef std::multiset<std::pair<Disconnectivity_vertex, Disconnectivity_vertex>,
			    Is_lower_pair_of_disconnectivity_vertices>                 Persistence_diagram;

      typedef std::list<std::list<Point> >                                             Stable_manifold_partition;
      typedef std::list<std::list<Point> >                                             Sublevelsets_connected_components;

      typedef boost::tuple<Critical_vertex, Critical_vertex, Critical_vertex>          Path_type;
      typedef typename std::list<Path_type>                                            Paths_container;

    private:

      typedef typename Stable_manifold_traits::Stable_manifold::const_iterator             Stable_manifold_iterator;
      typedef typename boost::graph_traits<Disconnectivity_forest>::vertex_iterator        Disconnectivity_vertices_iterator;
      typedef typename boost::graph_traits<Disconnectivity_forest>::adjacency_iterator     Disconnectivity_adjacency_iterator;
      typedef typename boost::graph_traits<Disconnectivity_forest>::edge_iterator          Disconnectivity_edges_iterator;

      typedef std::map<Critical_vertex, Disconnectivity_vertex>                            Disconnectivity_forest_map;

      typedef SBL::CADS::T_Union_find_contains_with_map<Critical_vertex>                   Union_find;

      //! \name Attributes
      //! @{  

    private:  

      
      //! Pointer to the MSW chain complex.
      MorseSmaleWittenChainComplex*         m_complex;
    
      //! Representation of the merge of the stable manifolds when growing the sublevelset threshold.
      Disconnectivity_forest                m_disconnectivity_forest;
    
      //! Stores the vertex in the disconnectivity forest associated to a critical vertex.
      Disconnectivity_forest_map            m_disconnectivity_forest_map;
        
      //! Stores the persistences of the minima of the complex.
      Persistence_diagram                   m_persistence_diagram;
    
      //! For debug: stores the disconnectivity vertices already registered in the persistence diagram
      std::multiset<Disconnectivity_vertex> m_not_persistent_vertices;
      
      //! @}
      //! \name Constructors / Destructors
      //! @{  

    public:  
  
      inline T_Morse_theory_based_analyzer(MorseSmaleWittenChainComplex& complex);

    private:

      inline void clear(void);

      inline void build(void);

      template <class InputIterator>
      inline void process_vertices(InputIterator begin, InputIterator end);

      template <class InputIterator>
      inline void process_lower_star(typename Union_find::Vertex* u, InputIterator begin, InputIterator end, std::vector<Critical_vertex>& uf_minima, Union_find& uf);
  
      
      //! @}
      //! \name Critical points and connexions
      //! @{  

    public:

      //! Returns the set of paths between pairs of 0-saddle points through a 1-saddle point
      template <class OutputIterator>
      inline OutputIterator get_paths(OutputIterator out)const;
  
      //! @}
      //! \name Stable manifolds
      //! @{  

    public:

      //! Returns the partition of stable manifolds for each critical vertex. The data type for stable manifolds is determined by the MorseSmaleWittenChainComplex data structure and is by default a list of points.
      template <class OutputIterator>
      inline OutputIterator get_stable_manifold_partition(OutputIterator out, bool skip_saddle_SM)const;
      
      //! @}
      //! \name Disconnectivity Forest Methods
      //! @{  

    public:

      //! Returns the disconnectivity forest.
      inline const Disconnectivity_forest& get_disconnectivity_forest(void)const;

      //! Returns the value associated to a vertex in the disconnectivity forest.
      inline FT get_Morse_function_value(Disconnectivity_vertex u)const;

      //! Returns the point associated to a vertex in the disconnectivity forest.
      inline const Point& get_point(Disconnectivity_vertex u)const;

      //Fills the output iterator with the points making a connected
      //component in the subtree of the disconnectivity forest rooted
      //at u. The threshold allows to includes in the connected
      //component all the points in the stable manifold of u that are
      //under or equal to the threshold.
      //! Returns the set of points under the input threshold in the same component as the input vertex.
      template <class OutputIterator>
      inline OutputIterator get_connected_component(Disconnectivity_vertex u, const FT& threshold, OutputIterator out)const;

      //Fills the output iterator with the connected component that is
      //born at u and dead at v. The threshold allows to includes in
      //the connected component all the points in the stable manifold
      //of u that are under or equal to the threshold.
      //! Returns the set of points in the component born with u and dead with v.
      template <class OutputIterator>
      inline OutputIterator get_connected_component(Disconnectivity_vertex u, Disconnectivity_vertex v, const FT& threshold, OutputIterator out)const;

      //! Same as before but the threshold is set to the upper bound of the stable manifold of u.
      template <class OutputIterator>
      inline OutputIterator get_connected_component_before_death(Disconnectivity_vertex u, Disconnectivity_vertex v, OutputIterator out)const;
  
      
      //! @}
      //! \name Persistence
      //! @{  

    public:

      //! Returns the set of 0-saddle vertices with an infinite persistence
      template <class OutputIterator>
      inline OutputIterator get_infinite_persistent_critical_vertices(OutputIterator out)const;


      //! Returns the persistence diagram as a sorted set of pairs of
      //! vertices (0-saddle, 1-saddle) in the disconnectivity forest
      inline const Persistence_diagram& get_persistence_diagram(void)const;

      //! Same as before but copy it in an output container
      template <class OutputIterator>
      inline OutputIterator get_persistence_diagram(OutputIterator out)const;

      //! Returns the persistence intervals associated to the pairs of vertices in the persistence diagram
      template <class OutputIterator>
      inline OutputIterator get_persistence_intervals(OutputIterator out);
  
      //! @}
      //! \name Sublevelsets assignment
      //! @{  

    public:

      //! Returns the all sub-level sets at a given threshold, that are the connected components of points having a value below the input threshold.
      template <class OutputIterator>
      inline OutputIterator get_sublevelsets_connected_components(const FT& threshold, OutputIterator out)const;
  
      //! @}
      //! \name Simplifications
      //! @{  

    public:

      //! Eliminates the saddles with a persistence below the input threshold by removing them from the MSW chain complex (this operation requires recomputing the disconnectivity forest and the persistence diagram)
      inline void simplify(const FT& persistence);

      //! @}

    };//end class T_Morse_theory_based_analyzer

    //Implementation

    template <class MorseSmaleWittenChainComplex>
    class T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
      Is_lower_critical_vertex
    {

    private:

      MorseSmaleWittenChainComplex* m_complex;

    public:

      inline Is_lower_critical_vertex(MorseSmaleWittenChainComplex* complex = NULL)
	: m_complex(complex)
      {
	assert(complex != NULL);
      }

      //u is lower than v iff the Morse value of u is less than the
      //Morse value of v, or if the Morse values are equal but u has a
      //lower index than v.
      inline bool operator()(Critical_vertex u, Critical_vertex v)const
      {
	return
	  this->m_complex->get_Morse_function_value(u) < this->m_complex->get_Morse_function_value(v) ||
	  (this->m_complex->get_Morse_function_value(u) == this->m_complex->get_Morse_function_value(v) &&
	   this->m_complex->get_Morse_index(u) < this->m_complex->get_Morse_index(v));
      }


    };//end class Is_lower_critical_vertex

    template <class MorseSmaleWittenChainComplex>
    class T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
      Is_lower_pair_of_disconnectivity_vertices
    {

    private:

      MorseSmaleWittenChainComplex* m_complex;

      Disconnectivity_forest*       m_forest;

    public:

      inline Is_lower_pair_of_disconnectivity_vertices(MorseSmaleWittenChainComplex* complex = NULL,
						       Disconnectivity_forest* forest = NULL)
	: m_complex(complex),
	  m_forest(forest)
      {
	assert(complex != NULL);
	assert(forest != NULL);
      }

      //p_1 is lower than p_2 iff the persistence of p_1 is lower than the persistence of p_2
      inline bool operator()(const std::pair<Disconnectivity_vertex, Disconnectivity_vertex>& p_1, 
			     const std::pair<Disconnectivity_vertex, Disconnectivity_vertex>& p_2)const
      {
	return
	  (this->m_complex->get_Morse_function_value((*this->m_forest)[p_1.second]) + this->m_complex->get_Morse_function_value((*this->m_forest)[p_2.first]))  <
	    (this->m_complex->get_Morse_function_value((*this->m_forest)[p_2.second]) + this->m_complex->get_Morse_function_value((*this->m_forest)[p_1.first]));
      }


    };//end class Is_lower_pair_of_disconnectivity_vertices

    template <class MorseSmaleWittenChainComplex>
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    T_Morse_theory_based_analyzer(MorseSmaleWittenChainComplex& complex)
      : m_complex(&complex),
	m_persistence_diagram(Is_lower_pair_of_disconnectivity_vertices(&complex, &this->m_disconnectivity_forest))
    {
      this->build();
    }

    template <class MorseSmaleWittenChainComplex>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    clear(void)
    {
      this->m_persistence_diagram.clear();
      this->m_disconnectivity_forest.clear();
      this->m_disconnectivity_forest_map.clear();
#ifndef NDEBUG
      this->m_not_persistent_vertices.clear();
#endif
    }

    template <class MorseSmaleWittenChainComplex>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    build(void)
    {
      std::multiset<Critical_vertex, Is_lower_critical_vertex> vertices(this->m_complex);
      std::copy(this->m_complex->critical_vertices_begin(0), this->m_complex->critical_vertices_end(0), std::inserter(vertices, vertices.begin()));
      std::copy(this->m_complex->critical_vertices_begin(1), this->m_complex->critical_vertices_end(1), std::inserter(vertices, vertices.begin()));
      this->process_vertices(vertices.begin(), vertices.end());
    }

    template <class MorseSmaleWittenChainComplex>
    template <class InputIterator>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    process_vertices(InputIterator begin, InputIterator end)
    {
      //records the minima associated to a vertex in UF: it is
      //required to find the minimum associated to a set before
      //merging this set.
      Union_find uf;
      std::vector<Critical_vertex> uf_minima;
      

      //For each vertex sorted by increasing height
      for(InputIterator it = begin; it != end; it++)
	{
	  //Inserts this vertex in the union find data structure, and records it as a minimum.
	  typename Union_find::Vertex* u = uf.make_set(*it);
	  uf_minima.push_back(*it);

	  //Gets the lower star of the vertex and processes it.
	  std::set<typename Union_find::Vertex*> lower_star;
	  for(typename MorseSmaleWittenChainComplex::Faces_iterator 
		jt = this->m_complex->faces_begin(*it); jt != this->m_complex->faces_end(*it); jt++)
	    {
	      assert(uf.find_vertex(*jt) != NULL);
	      lower_star.insert(uf.find_set(uf.find_vertex(*jt)));
	    }
	  this->process_lower_star(u, lower_star.begin(), lower_star.end(), uf_minima, uf);
	}

    }

    template <class MorseSmaleWittenChainComplex>
    template <class InputIterator>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    process_lower_star(typename Union_find::Vertex* u, InputIterator begin, InputIterator end, std::vector<Critical_vertex>& uf_minima, Union_find& uf)
    {
      //If lower star is empty, it is a minimum, we update the Morse disconnectivity forest
      if(begin == end)
	{
	  this->m_disconnectivity_forest_map.insert(std::make_pair(u->data(), boost::add_vertex(u->data(), this->m_disconnectivity_forest)));
	  return;
	}

      //If there is only one cc, it is not a saddle: we merge u in the cc and update the minimum of the cc.
      if(std::distance(begin, end) == 1)
	{
	  typename Union_find::Vertex* leader_u = uf.union_sets(*begin, u);
	  uf_minima[leader_u->get_union_find_index()] = uf_minima[(*begin)->get_union_find_index()];
	}
      //Otherwise it is a saddle and we merge the ccs and update the disconnectivity forest.
      else
	{
	  Disconnectivity_vertex cu = boost::add_vertex(u->data(), this->m_disconnectivity_forest);
	  this->m_disconnectivity_forest_map.insert(std::make_pair(u->data(), cu));
	  typename Union_find::Vertex* leader_u = uf.find_set(u);
	  for(InputIterator it = begin; it != end; it++)
	    {
	      typename Union_find::Vertex* v = *it;
	      assert(v != leader_u);

	      //We find in the disconnectivity forest the highest critical
	      //vertex of the cc of leader_v:
	      typename Union_find::Vertex* leader_v = uf.find_set(v);
	      Disconnectivity_vertex cv = this->m_disconnectivity_forest_map[uf_minima[leader_v->get_union_find_index()]];
	      while(boost::in_degree(cv, this->m_disconnectivity_forest) != 0)
		cv = boost::source(*boost::in_edges(cv, this->m_disconnectivity_forest).first, this->m_disconnectivity_forest);

	      //We connect the saddle to this vertex
	      boost::add_edge(cu, cv, this->m_disconnectivity_forest);

	      //if the minimum of leader_v is lower than the minimum
	      //if leader_u, it is the minimum of the set. Otherwise,
	      //the minimum of leader_u remains the minimum of the
	      //set.
	      if(this->m_complex->get_Morse_function_value(uf_minima[leader_v->get_union_find_index()]) <
		 this->m_complex->get_Morse_function_value(uf_minima[leader_u->get_union_find_index()]))
		{
		  //do not record the (saddle, saddle) that appears at the beginning
		  if(it != begin)
		    {
		      Disconnectivity_vertex min_dying = this->m_disconnectivity_forest_map[uf_minima[leader_u->get_union_find_index()]];
		      Disconnectivity_vertex saddle_merging = this->m_disconnectivity_forest_map[u->data()];
		      assert(boost::out_degree(min_dying, this->m_disconnectivity_forest) == 0);
		      assert(boost::out_degree(saddle_merging, this->m_disconnectivity_forest) > 0);
		      
		      this->m_persistence_diagram.insert(std::make_pair(min_dying, saddle_merging));
#ifndef NDEBUG
		      assert(this->m_not_persistent_vertices.find(min_dying) == this->m_not_persistent_vertices.end());
		      assert(this->m_not_persistent_vertices.count(saddle_merging) < this->m_complex->get_number_of_faces(this->m_disconnectivity_forest[saddle_merging]));
		      this->m_not_persistent_vertices.insert(min_dying);
		      this->m_not_persistent_vertices.insert(saddle_merging);
#endif
		    }
		  uf_minima[leader_u->get_union_find_index()] = uf_minima[v->get_union_find_index()];

		}
	      else
		{
		  //do not record the (saddle, saddle) that appears at the beginning
		  if(it != begin)
		    {
		      Disconnectivity_vertex min_dying = this->m_disconnectivity_forest_map[uf_minima[leader_v->get_union_find_index()]];
		      Disconnectivity_vertex saddle_merging = this->m_disconnectivity_forest_map[u->data()];
		      assert(boost::out_degree(min_dying, this->m_disconnectivity_forest) == 0);
		      assert(boost::out_degree(saddle_merging, this->m_disconnectivity_forest) > 0);

		      this->m_persistence_diagram.insert(std::make_pair(min_dying, saddle_merging));
#ifndef NDEBUG
		      assert(this->m_not_persistent_vertices.find(min_dying) == this->m_not_persistent_vertices.end());
		      assert(this->m_not_persistent_vertices.count(saddle_merging) < this->m_complex->get_number_of_faces(this->m_disconnectivity_forest[saddle_merging]));
		      this->m_not_persistent_vertices.insert(min_dying);
		      this->m_not_persistent_vertices.insert(saddle_merging);
#endif
		    }

		  //Warning: v is always a minimum, but not
		  //necessarily leader_u. If both have the same Morse
		  //function value (degenerate case), the first time
		  //we connect the saddle to a minimum, we have to
		  //associate this minimum as the minimum of the
		  //saddle, that is not the regular behaviour
		  if(it == begin && 
		     this->m_complex->get_Morse_function_value(uf_minima[leader_v->get_union_find_index()]) ==
		     this->m_complex->get_Morse_function_value(uf_minima[leader_u->get_union_find_index()]))
		    uf_minima[leader_u->get_union_find_index()] = uf_minima[leader_v->get_union_find_index()];
		  else
		    uf_minima[leader_v->get_union_find_index()] = uf_minima[leader_u->get_union_find_index()];

		}
		  
	      leader_u = uf.union_sets(leader_u, leader_v);
	    }
	  
	}
    }

    template <class MorseSmaleWittenChainComplex>
    const typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::Point&
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_point(Disconnectivity_vertex u)const
    {
      assert(!this->m_complex->is_abstract_critical_vertex(this->m_disconnectivity_forest[u]));
      return this->m_complex->get_critical_point(this->m_disconnectivity_forest[u]);
    }

    template <class MorseSmaleWittenChainComplex>
    typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::FT
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_Morse_function_value(Disconnectivity_vertex u)const
    {
      return this->m_complex->get_Morse_function_value(this->m_disconnectivity_forest[u]);
    }

    template <class MorseSmaleWittenChainComplex>
    template <class OutputIterator>
    OutputIterator 
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_infinite_persistent_critical_vertices(OutputIterator out)const
    {
      SBL::CADS::Union_find_default uf;
      for(unsigned i = 0; i < boost::num_vertices(this->m_disconnectivity_forest); i++)
	uf.make_set();
      for(Disconnectivity_edges_iterator it = boost::edges(this->m_disconnectivity_forest).first;
	  it != boost::edges(this->m_disconnectivity_forest).second; it++)
	uf.union_sets(uf[boost::source(*it, this->m_disconnectivity_forest)], uf[boost::target(*it, this->m_disconnectivity_forest)]);

      for(SBL::CADS::Union_find_default::Leaders_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++)
	{
	  Disconnectivity_vertex min = (*it)->get_union_find_index();
	  for(SBL::CADS::Union_find_default::Independent_set_iterator jt = uf.independent_set_begin(*it); jt != uf.independent_set_end(*it); jt++)
	    {
	      if(this->get_Morse_function_value(min) > this->get_Morse_function_value((*jt)->get_union_find_index()))
		min = (*jt)->get_union_find_index();
	    }
	  *out = min;
	}
	  
      return out;
    }

    template <class MorseSmaleWittenChainComplex>
    const typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::Persistence_diagram&
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_persistence_diagram(void)const
    {
      return this->m_persistence_diagram;
    }

    template <class MorseSmaleWittenChainComplex>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_persistence_diagram(OutputIterator out)const
    {
      return std::copy(this->m_persistence_diagram.begin(), this->m_persistence_diagram.end(), out);
    }

    template <class MorseSmaleWittenChainComplex>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_persistence_intervals(OutputIterator out)
    {
      for(typename Persistence_diagram::const_iterator it = this->m_persistence_diagram.begin(); it != this->m_persistence_diagram.end(); it++)
	*out = std::make_pair(this->m_complex->get_Morse_function_value(this->m_disconnectivity_forest[(*it).first]),
			      this->m_complex->get_Morse_function_value(this->m_disconnectivity_forest[(*it).second]));
      return out;
    }

    template <class MorseSmaleWittenChainComplex>
    const typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::Disconnectivity_forest&
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_disconnectivity_forest(void)const
    {
      return this->m_disconnectivity_forest;
    }

    template <class MorseSmaleWittenChainComplex>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_stable_manifold_partition(OutputIterator out, bool skip_saddle_SM)const
    {
      //set to find if a saddle and its stable manifold were already added.
      std::set<Critical_vertex> visited_saddles;

      // todo xfc: check why we have more than local minimas
      /*
      std::cerr << "Check: printing SM of size > 1\n";
      std::cerr << "Num of local minima " << std::distance(this->m_complex->critical_vertices_begin(0), this->m_complex->critical_vertices_end(0)) << "\n";
      std::cerr << "Num of saddles "      << std::distance(this->m_complex->critical_vertices_begin(1), this->m_complex->critical_vertices_end(1)) << "\n";
      */

      for(typename MorseSmaleWittenChainComplex::Critical_vertices_of_same_index_iterator
	    it = this->m_complex->critical_vertices_begin(0); it != this->m_complex->critical_vertices_end(0); it++)
	{
	  typename OutputIterator::container_type::value_type stable_manifold;//of the current critical vertex
	  
	  // not abstract: add the point of the critical vertex to the SM
	  if(!this->m_complex->is_abstract_critical_vertex(*it))
	    stable_manifold.insert(stable_manifold.end(), this->m_complex->get_critical_point(*it));
	  
	  assert(stable_manifold.size() == 1); // the critical point itself
	  //Stable_manifold_traits::get_points(this->m_complex->get_stable_manifold(*it), std::inserter(stable_manifold, stable_manifold.end()) );
	  Critical_vertex v = *it;
	  Stable_manifold& smi = this->m_complex->get_stable_manifold(v);
	  Stable_manifold_traits::get_points(smi, std::inserter(stable_manifold, stable_manifold.end()) );
	  
	  if (stable_manifold.size()>1) 
	    std::cerr << stable_manifold.size() << " ";
	  
	  //Be careful here: we put the saddles and their stable manifolds on the lowest incident minimum (i.e pseudo gradient).
	  if (!skip_saddle_SM)
	    for(typename MorseSmaleWittenChainComplex::Cofaces_iterator jt = this->m_complex->cofaces_begin(*it); jt != this->m_complex->cofaces_end(*it); jt++)
	      //If *jt has already been visited, its points have been already added, so we skip it.
	      if(visited_saddles.find(*jt) == visited_saddles.end())
		{
		  bool is_lowest_minimum = true;
		  for(typename MorseSmaleWittenChainComplex::Faces_iterator
			kt = this->m_complex->faces_begin(*jt); kt != this->m_complex->faces_end(*jt) && is_lowest_minimum; kt++)
		    if(*kt != *it && this->m_complex->get_lower_bound_of_stable_manifold(*it) < this->m_complex->get_lower_bound_of_stable_manifold(*kt))
		      is_lowest_minimum = false;
	      
		  if(is_lowest_minimum)
		    {
		      visited_saddles.insert(*jt);
		      if(!this->m_complex->is_abstract_critical_vertex(*jt))
			stable_manifold.insert(stable_manifold.end(), this->m_complex->get_critical_point(*jt));
		      Stable_manifold_traits::get_points(this->m_complex->get_stable_manifold(*jt), std::inserter(stable_manifold, stable_manifold.end()));
		    }
		}// visited saddle 
	  
	  *out = stable_manifold;
	}//end iteration on minimas

      return out;
    }

    template <class MorseSmaleWittenChainComplex>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_sublevelsets_connected_components(const FT& threshold, OutputIterator out)const
    {
      Union_find uf;

      //first, push in Union-Find all the minima that are below the threshold.
      for(typename MorseSmaleWittenChainComplex::Critical_vertices_of_same_index_iterator
	    it = this->m_complex->critical_vertices_begin(0); it != this->m_complex->critical_vertices_end(0); it++)
	if(this->m_complex->get_lower_bound_of_stable_manifold(*it) <= threshold)
	  uf.make_set(*it);

      //second, add the 1-saddles below the threshold and union all the minima incident to this saddle.
      for(typename MorseSmaleWittenChainComplex::Critical_vertices_of_same_index_iterator
	    it = this->m_complex->critical_vertices_begin(1); it != this->m_complex->critical_vertices_end(1); it++)
	if(this->m_complex->get_lower_bound_of_stable_manifold(*it) <= threshold)
	  {
	    typename Union_find::Vertex* u = uf.make_set(*it);
	    for(typename MorseSmaleWittenChainComplex::Faces_iterator
		  jt = this->m_complex->faces_begin(*it); jt != this->m_complex->faces_end(*it); jt++)
	      uf.union_sets(u, uf.find_vertex(*jt));
	  }
      
      //third, for each independent set, create a connected_component, and
      //fill it with the points on the stable manifolds that are below
      //the threshold.
      for(typename Union_find::Leaders_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++)
	{
	  typename OutputIterator::container_type::value_type connected_component;
	  for(typename Union_find::Independent_set_iterator jt = uf.independent_set_begin(*it); jt !=  uf.independent_set_end(*it); jt++)
	    {
	      if(!this->m_complex->is_abstract_critical_vertex((*jt)->data()))
		connected_component.insert(connected_component.begin(), this->m_complex->get_critical_point((*jt)->data()));
		
	      std::vector<Point> stable_manifold;
	      Stable_manifold_traits::get_points(this->m_complex->get_stable_manifold((*jt)->data()), 
						 std::back_inserter(stable_manifold));
	      for(unsigned i = 0; i < stable_manifold.size(); i++)
		if(this->m_complex->get_Morse_function_value(stable_manifold[i]) <= threshold)
		  connected_component.insert(connected_component.begin(), stable_manifold[i]);		  
	    }//end for each vertex in independent set
	  *out = connected_component;
	}//end for each leader

      return out;
    }

    template <class MorseSmaleWittenChainComplex>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_connected_component(Disconnectivity_vertex u, const FT& threshold, OutputIterator out)const
    {      
      assert(!(threshold < this->m_complex->get_lower_bound_of_stable_manifold(this->m_disconnectivity_forest[u])));

      //fill the output iterator with the connected component that is born at u.
      std::stack<Disconnectivity_vertex> vertices;
      vertices.push(u);
      while(!vertices.empty())
	{
	  Disconnectivity_vertex v = vertices.top();
	  vertices.pop();
	  for(Disconnectivity_adjacency_iterator it = boost::adjacent_vertices(v, this->m_disconnectivity_forest).first;
	      it != boost::adjacent_vertices(v, this->m_disconnectivity_forest).second; it++)
	    vertices.push(*it);

	  if(!this->m_complex->is_abstract_critical_vertex(this->m_disconnectivity_forest[v]))
	    *out = this->m_complex->get_critical_point(this->m_disconnectivity_forest[v]);

	      for(Stable_manifold_iterator it = this->m_complex->get_stable_manifold(this->m_disconnectivity_forest[v]).begin();
		  it != this->m_complex->get_stable_manifold(this->m_disconnectivity_forest[v]).end(); it++)
		if(!(threshold < this->m_complex->get_Morse_function_value(*it)))
		  *out = *it;
	}

      return out;
    }

    template <class MorseSmaleWittenChainComplex>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_connected_component(Disconnectivity_vertex u, Disconnectivity_vertex v, const FT& threshold, OutputIterator out)const
    {      
      assert(boost::out_degree(u, this->m_disconnectivity_forest) == 0);
      assert(boost::out_degree(v, this->m_disconnectivity_forest) > 0);

      Disconnectivity_vertex w = u;
      while(boost::in_degree(w, this->m_disconnectivity_forest) > 0 &&
	    v != boost::source(*boost::in_edges(w, this->m_disconnectivity_forest).first, this->m_disconnectivity_forest))
	w = boost::source(*boost::in_edges(w, this->m_disconnectivity_forest).first, this->m_disconnectivity_forest);
      
      assert(boost::in_degree(w, this->m_disconnectivity_forest) > 0);
      
      return this->get_connected_component(w, threshold, out);
    }

    template <class MorseSmaleWittenChainComplex>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_connected_component_before_death(Disconnectivity_vertex u, Disconnectivity_vertex v, OutputIterator out)const
    {      
      return this->get_connected_component(u, v, this->m_complex->get_lower_bound_of_stable_manifold(this->m_disconnectivity_forest[v]), out);
    }

    template <class MorseSmaleWittenChainComplex>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_paths(OutputIterator out)const
    {
      //for each 1-saddle, record all the possible pairs of different incident minima:
      for(typename MorseSmaleWittenChainComplex::Critical_vertices_of_same_index_iterator
	    it = this->m_complex->critical_vertices_begin(1); it != this->m_complex->critical_vertices_end(1); it++)
      for(typename MorseSmaleWittenChainComplex::Faces_iterator
	    jt = this->m_complex->faces_begin(*it); jt != this->m_complex->faces_end(*it); jt++)
	for(typename MorseSmaleWittenChainComplex::Faces_iterator
	      kt = jt; kt != this->m_complex->faces_end(*it); kt++)
	  if(jt != kt)
	    *out = typename OutputIterator::container_type::value_type(*jt, *it, *kt);
      return out;
    }

    template <class MorseSmaleWittenChainComplex>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    simplify(const FT& persistence)
    {
      //first, do the simplification
      for(typename Persistence_diagram::const_iterator it = this->m_persistence_diagram.begin();
	  it != this->m_persistence_diagram.end() && 
	    this->m_complex->get_Morse_function_value(this->m_disconnectivity_forest[it->second]) <=
	    persistence + this->m_complex->get_Morse_function_value(this->m_disconnectivity_forest[it->first]);
	  it++)
	{
	  Critical_vertex u = this->m_disconnectivity_forest[it->first];
	  Critical_vertex v = this->m_disconnectivity_forest[it->second];
	  this->m_complex->cancel_pair(u, v);
	}

      //second, clear the data structures
      this->clear();

      //third, redo the analysis
      this->build();
    }


  }//end namespace GT

}//end namespace SBL


#endif

