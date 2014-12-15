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

namespace SBL
{ 

  namespace GT
  { 

    //List of classes

    //This one is the base one taking the MSWCC in the constructor
    template <class MorseSmaleWittenChainComplex>
    class T_Morse_theory_based_analyzer;

    //This one take a NNG in the constructor and constructs the MSWCC.
    template <class GraphType, class MorseFunction, class DistanceFunction, class StableManifoldTraits>
    class T_Morse_theory_based_analyzer_for_NNG;

    //This one take a weighted graph in the constructor and constructs the MSWCC.
    template <class GraphType, class MorseFunction, class StableManifoldTraits>
    class T_Morse_theory_based_analyzer_for_weighted_graph;
  
    /**
       \addPackageComponent{Morse_theory_based_analyzer, T_Morse_theory_based_analyzer,
       Analysis of a Morse Smale Witten chain complex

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

      typedef typename MorseSmaleWittenChainComplex::Critical_vertex                   Critical_vertex;

      typedef typename MorseSmaleWittenChainComplex::Morse_function                    Morse_function;

      typedef typename MorseSmaleWittenChainComplex::Point                             Point;

      typedef typename MorseSmaleWittenChainComplex::FT                                FT;

      typedef typename MorseSmaleWittenChainComplex::Stable_manifold                   Stable_manifold;

      typedef boost::adjacency_list<boost::vecS, boost::vecS, 
				    boost::bidirectionalS, Critical_vertex>            Coalescence_forest;

      typedef std::vector<std::pair<FT, FT> >                                          Persistence_diagram;

    private:

      typedef typename boost::graph_traits<Coalescence_forest>::vertex_descriptor      Coalescence_vertex;

      typedef std::map<Critical_vertex, Coalescence_vertex>                            Coalescence_forest_map;

      class Is_lower_critical_vertex;

      //! \name Attributes
      //! @{  

    private:  

      
      //! Pointer to the MSW chain complex.
      MorseSmaleWittenChainComplex*         m_complex;
    
      //! Stores the vertex in the coalescence forest associated to a critical vertex.
      Coalescence_forest_map                m_coalescence_forest_map;
      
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

      inline void get_lower_star(const Vertex& u);

      template <class InputIterator>
      inline void process_lower_star(typename Vertex_set_partition::Vertex* u, InputIterator begin, InputIterator end, std::vector<Vertex>& uf_minima);
  
      //! @}
      //! \name Combinatorial
      //! @{  

    public:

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
      }

      inline bool operator()(Critical_vertex u, Critical_vertex v)
      {
      }


    };//end class Is_lower_critical_vertex

    template <class MorseSmaleWittenChainComplex>
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    T_Morse_theory_based_analyzer(MorseSmaleWittenChainComplex& complex))
      : m_complex(&complex)
    {
    }

    template <class MorseSmaleWittenChainComplex>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    clear(void)
    {
      this->m_coalescence_forest_map.clear();
    }

    template <class MorseSmaleWittenChainComplex>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    build(void)
    {
      std::set<Critical_vertex, Is_lower_critical_vertex> vertices(this->m_complex);
      std::copy(this->m_complex->critical_vertices_begin(0), this->m_complex->critical_vertices_end(0), std::back_inserter(vertices));
      std::copy(this->m_complex->critical_vertices_begin(1), this->m_complex->critical_vertices_end(1), std::back_inserter(vertices));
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
      std::vector<Vertex> uf_minima;

      //For each vertex sorted by increasing height
      for(InputIterator it = begin; it != end; it++)
	{
	  //Inserts this vertex in the union find data structure, and records it as a minimum.
	  typename Vertex_set_partition::Vertex* u = uf.make_set(it->second);
	  uf_minima.push_back(it->second);

	  //Gets the lower star of the vertex and processes it.
	  std::list<Vertex> lower_star;
	  this->get_lower_star(it->second, std::back_inserter(lower_star), uf);
	  out = this->process_lower_star(u, lower_star.begin(), lower_star.end(), uf_minima, uf, forest, out);
	}

      return out;
    }

    template <class MorseSmaleWittenChainComplex>
    typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::Critical_vertex
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    add_critical_vertex(const Point& p, Index_type k)
    {
      while(this->m_dag.get_number_of_layers() <= k)
	this->m_dag.increment_maximal_height();
      Critical_vertex u = this->m_dag.add_vertex(k);
      this->m_dag[u].critical_point = p;
      this->m_dag[u].upper_bound = this->get_height(u);
      return u;
    }

    template <class MorseSmaleWittenChainComplex>
    const typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::Point&
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_critical_point(Critical_vertex u)
    {
      return this->m_dag[u].critical_point;
    }

    template <class MorseSmaleWittenChainComplex>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    connect_critical_vertices(Critical_vertex u, Critical_vertex v)
    {
      assert(this->get_index(u) == this->get_index(v) + 1);
      //for monkey saddles, disable the assert
      //      assert(this->get_number_of_faces(u) < this->get_index(u) + 1);
      assert(this->get_height(v) < this->get_height(u));
      Edge e = this->m_dag.add_edge(u, v);
    }

    template <class MorseSmaleWittenChainComplex>
    typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::Index_type
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_index(Critical_vertex u)const
    {
      return this->m_dag.get_height(u);
    }

    template <class MorseSmaleWittenChainComplex>
    unsigned
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_number_of_critical_vertices(void)const
    {
      return this->m_dag.get_number_of_vertices();
    }

    template <class MorseSmaleWittenChainComplex>
    unsigned
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_number_of_critical_vertices(Index_type k)const
    {
      return this->m_dag.get_number_of_vertices(k);
    }

    template <class MorseSmaleWittenChainComplex>
    typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::Critical_vertices_iterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    critical_vertices_begin(void)const
    {
      return this->m_dag.vertices_begin();
    }

    template <class MorseSmaleWittenChainComplex>
    typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::Critical_vertices_iterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    critical_vertices_end(void)const
    {
      return this->m_dag.vertices_end();
    }

    template <class MorseSmaleWittenChainComplex>
    typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::Critical_vertices_of_same_index_iterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    critical_vertices_begin(Index_type k)const
    {
      return this->m_dag.layer_begin(k);
    }

    template <class MorseSmaleWittenChainComplex>
    typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::Critical_vertices_of_same_index_iterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    critical_vertices_end(Index_type k)const
    {
      return this->m_dag.layer_end(k);
    }

    template <class MorseSmaleWittenChainComplex>
    unsigned
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_number_of_faces(Critical_vertex u)const
    {
      return this->m_dag.get_number_of_children(u);
    }

    template <class MorseSmaleWittenChainComplex>
    bool
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    is_face_of(Critical_vertex u, Critical_vertex v)const
    {
      return this->m_dag.is_parent(v, u);
    }

    template <class MorseSmaleWittenChainComplex>
    typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::Faces_iterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    faces_begin(Critical_vertex u)const
    {
      return this->m_dag.children_begin(u);
    }

    template <class MorseSmaleWittenChainComplex>
    typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::Faces_iterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    faces_end(Critical_vertex u)const
    {
      return this->m_dag.children_end(u);
    }

    template <class MorseSmaleWittenChainComplex>
    unsigned
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_number_of_cofaces(Critical_vertex u)const
    {
      return this->m_dag.get_number_of_parents(u);
    }

    template <class MorseSmaleWittenChainComplex>
    typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::Cofaces_iterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    cofaces_begin(Critical_vertex u)const
    {
      return this->m_dag.parents_begin(u);
    }

    template <class MorseSmaleWittenChainComplex>
    typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::Cofaces_iterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    cofaces_end(Critical_vertex u)const
    {
      return this->m_dag.parents_end(u);
    }

    template <class MorseSmaleWittenChainComplex>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    add_point_to_stable_manifold(const Point& p, Critical_vertex u)
    {
      assert(this->get_lower_bound_of_stable_manifold(u) <= (*this->m_height_function)(p));

      FT upper_bound = (*this->m_height_function)(p);
      StableManifoldTraits::add_point(p, this->get_stable_manifold(u));
      if(this->m_dag[u].upper_bound < upper_bound)
	this->m_dag[u].upper_bound = upper_bound;
    }

    template <class MorseSmaleWittenChainComplex>
    typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::Stable_manifold&
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_stable_manifold(Critical_vertex u)
    {
      return this->m_dag[u].stable_manifold;
    }

    template <class MorseSmaleWittenChainComplex>
    typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::FT
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_lower_bound_of_stable_manifold(Critical_vertex u)
    {
      return this->get_height(u);
    }

    template <class MorseSmaleWittenChainComplex>
    const typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::FT&
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_upper_bound_of_stable_manifold(Critical_vertex u)
    {
      return this->m_dag[u].upper_bound;
    }

    template <class MorseSmaleWittenChainComplex>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    cancel_pair(Critical_vertex u, Critical_vertex v)
    {
      assert(this->get_index(u) == 0 && this->get_index(v) == 1);
      assert(this->is_face_of(u, v));

      //See paper of Cazals and Cohen-Steiner Nov. 2010
      //get all the cofaces C of u and all faces F of v:
      //-- if c in C is a coface of f in F, we remove the edge between c and f,
      //-- otherwise we add the edge.
      //Finally, we remove u and v.

      std::vector<Critical_vertex> C;
      for(Cofaces_iterator it = this->cofaces_begin(u); it != this->cofaces_end(u); it++)
	C.push_back(*it);

      std::vector<Critical_vertex> F;
      for(Faces_iterator it = this->faces_begin(v); it != this->faces_end(v); it++)
	F.push_back(*it);	    

      for(unsigned j = 0; j < F.size(); j++)
	{	    
	  for(unsigned i = 0; i < C.size(); i++)
	    if(!this->is_face_of(F[j], C[i]))
	      {
		////Be sure that all edges that are added do not involve u and v.
		assert(F[j] != u && C[i] != v);
		Edge e = this->m_dag.add_edge(C[i], F[j]);
	      }
	}

      //N.B : this will have to be generalized in the case of Andreea
      assert(1 < F.size());
      //In case of monkey saddles, we merge the stable manifolds in the one of lowest minimum.
      Critical_vertex lowest_minimum = F[0];
      for(unsigned i = 1; i < F.size(); i++)
	if(this->get_height(F[i]) < this->get_height(lowest_minimum))
	  lowest_minimum = F[i];

      assert(lowest_minimum != u);

      this->add_point_to_stable_manifold(this->get_critical_point(u), lowest_minimum);
      StableManifoldTraits::merge_in(this->get_stable_manifold(u), this->get_stable_manifold(lowest_minimum));
      if(this->get_upper_bound_of_stable_manifold(lowest_minimum) < this->get_upper_bound_of_stable_manifold(u))
	this->m_dag[lowest_minimum].upper_bound = this->get_upper_bound_of_stable_manifold(u);

      this->m_dag.clear_vertex(u);
      this->m_dag.remove_vertex(u);

      //In case of monkey saddles, we do not remove the saddle: this
      //saddle becomes a normal saddle.
      if(F.size() < 3)
	{
	  this->add_point_to_stable_manifold(this->get_critical_point(v), lowest_minimum);
	  StableManifoldTraits::merge_in(this->get_stable_manifold(v), this->get_stable_manifold(lowest_minimum));
	  if(this->get_upper_bound_of_stable_manifold(lowest_minimum) < this->get_upper_bound_of_stable_manifold(v))
	    this->m_dag[lowest_minimum].upper_bound = this->get_upper_bound_of_stable_manifold(v);


	  this->m_dag.clear_vertex(v);
	  this->m_dag.remove_vertex(v);
	}
    }

    template <class MorseSmaleWittenChainComplex>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    set_height_function(Height_function& height_function)
    {
      assert(this->m_dag.get_number_of_vertices() == 0);
      if(this->m_is_internal_height_function)
	{
	  delete this->m_height_function;
	  this->m_is_internal_height_function = false;
	}
      this->m_height_function = &height_function;
    }

    template <class MorseSmaleWittenChainComplex>
    typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::FT    
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_height(const Point& p)
    {
      return (*this->m_height_function)(p);
    }

    template <class MorseSmaleWittenChainComplex>
    typename T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::FT    
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_height(Critical_vertex u)
    {
      return (*this->m_height_function)(this->get_critical_point(u));
    }

    template <class MorseSmaleWittenChainComplex>
    template <class SublevelsetEngine, class OutputIterator>
    OutputIterator 
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_sublevelsets(SublevelsetEngine& engine, const FT& threshold, OutputIterator out)
    {
      typename SublevelsetEngine::Vertex_set_partition partition;
      std::vector<Critical_vertex> critical_vertices;
      std::copy(this->critical_vertices_begin(0), this->critical_vertices_end(0), std::back_inserter(critical_vertices));
      std::copy(this->critical_vertices_begin(1), this->critical_vertices_end(1), std::back_inserter(critical_vertices));
      engine(critical_vertices.begin(), critical_vertices.end(), partition, threshold);

      for(typename SublevelsetEngine::Vertex_set_partition::Anchors_iterator it = partition.anchors_begin(); it != partition.anchors_end(); it++)
	{
	  typename OutputIterator::container_type::value_type cluster;
	  for(typename SublevelsetEngine::Vertex_set_partition::Cluster_iterator jt = partition.cluster_begin(*it); jt != partition.cluster_end(*it); jt++)
	    {
	      *std::inserter(cluster, cluster.begin()) = this->get_critical_point(*jt);
	      if(this->get_upper_bound_of_stable_manifold(*jt) <= threshold)
		StableManifoldTraits::get_points(this->get_stable_manifold(*jt), std::inserter(cluster, cluster.begin()));
	      else
		{
		  std::list<Point> points;
		  StableManifoldTraits::get_points(this->get_stable_manifold(*jt), std::back_inserter(points));
		  for(typename std::list<Point>::const_iterator kt = points.begin(); kt != points.end(); kt++)
		    if(!(threshold < (*this->m_height_function)(*kt)))
		      *std::inserter(cluster, cluster.begin()) = *kt;
		}
	    }
	  *out = cluster;
	}
      return out;
    }

    template <class MorseSmaleWittenChainComplex>
    template <class OutputIterator>
    OutputIterator 
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_sublevelsets(const FT& threshold, OutputIterator out)
    {
      Get_adjacent_vertices get_adjacent_vertices_function(this);
      Get_height get_height_function(this);
      Watershed_transform engine(get_adjacent_vertices_function, get_height_function);
      return this->get_sublevelsets(engine, threshold, out);
    }

    template <class MorseSmaleWittenChainComplex>
    template <class OutputIterator>
    OutputIterator
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    get_persistence_diagram(OutputIterator out)
    {
      Get_adjacent_vertices get_adjacent_vertices_function(this);
      Get_height get_height_function(this);
      Watershed_transform engine(get_adjacent_vertices_function, get_height_function);
      std::vector<Critical_vertex> critical_vertices;
      std::copy(this->critical_vertices_begin(0), this->critical_vertices_end(0), std::back_inserter(critical_vertices));
      std::copy(this->critical_vertices_begin(1), this->critical_vertices_end(1), std::back_inserter(critical_vertices));
      return engine(critical_vertices.begin(), critical_vertices.end(), out);
    }

    template <class MorseSmaleWittenChainComplex>
    template <class Persistence0Engine>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    cancel_pairs(Persistence0Engine& engine, const FT& threshold)
    {
      Vertices_pair_set pairs(Is_lower_vertices_pair(this));
      std::vector<Critical_vertex> critical_vertices;
      std::copy(this->critical_vertices_begin(0), this->critical_vertices_end(0), std::back_inserter(critical_vertices));
      std::copy(this->critical_vertices_begin(1), this->critical_vertices_end(1), std::back_inserter(critical_vertices));
      engine(critical_vertices.begin(), critical_vertices.end(), std::inserter(pairs, pairs.begin()));

      for(typename Vertices_pair_set::const_iterator it = pairs.begin(); 
	  it != pairs.end() && !(threshold + this->get_height((*it).first) < this->get_height((*it).second)); 
	  it++)    
	this->cancel_pair((*it).first, (*it).second);
	
    }

    template <class MorseSmaleWittenChainComplex>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    cancel_pairs(const FT& threshold)
    {
      Get_adjacent_vertices get_adjacent_vertices_function(this);
      Get_height get_height_function(this);
      Watershed_transform engine(get_adjacent_vertices_function, get_height_function);
      this->cancel_pairs(engine, threshold);
    }

    template <class MorseSmaleWittenChainComplex>
    template <class CoalescenceForestBuilder>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    build_coalescence_forest(CoalescenceForestBuilder& engine, Coalescence_forest& forest)
    {
      std::vector<Critical_vertex> critical_vertices;
      std::copy(this->critical_vertices_begin(0), this->critical_vertices_end(0), std::back_inserter(critical_vertices));
      std::copy(this->critical_vertices_begin(1), this->critical_vertices_end(1), std::back_inserter(critical_vertices));
      engine(critical_vertices.begin(), critical_vertices.end(), forest);
    }

    template <class MorseSmaleWittenChainComplex>
    template <class CoalescenceForestBuilder>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    build_coalescence_forest(CoalescenceForestBuilder& engine, Coalescence_forest& forest, const FT& threshold)
    {
      std::vector<Critical_vertex> critical_vertices;
      std::copy(this->critical_vertices_begin(0), this->critical_vertices_end(0), std::back_inserter(critical_vertices));
      std::copy(this->critical_vertices_begin(1), this->critical_vertices_end(1), std::back_inserter(critical_vertices));
      engine(critical_vertices.begin(), critical_vertices.end(), forest, threshold);
    }

    template <class MorseSmaleWittenChainComplex>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    build_coalescence_forest(Coalescence_forest& forest)
    {
      Get_adjacent_vertices get_adjacent_vertices_function(this);
      Get_height get_height_function(this);
      Watershed_transform engine(get_adjacent_vertices_function, get_height_function);
      this->build_coalescence_forest(engine, forest);

    }

    template <class MorseSmaleWittenChainComplex>
    void
    T_Morse_theory_based_analyzer<MorseSmaleWittenChainComplex>::
    build_coalescence_forest(Coalescence_forest& forest, const FT& threshold)
    {
      Get_adjacent_vertices get_adjacent_vertices_function(this);
      Get_height get_height_function(this);
      Watershed_transform engine(get_adjacent_vertices_function, get_height_function);
      this->build_coalescence_forest(engine, forest, threshold);

    }

  }//end namespace GT

}//end namespace SBL


#endif

