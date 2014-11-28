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
#ifndef _SBL_GT_MORSE_SMALE_WITTEN_CHAIN_COMPLEX_HPP_
#define _SBL_GT_MORSE_SMALE_WITTEN_CHAIN_COMPLEX_HPP_

/**
   \file Morse_Smale_Witten_chain_complex.hpp
   \brief Data structure for the complex of the same name.
   \author F. Cazals and T. Dreyfus and C. Roth
   \details
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#include<set>

#include <limits>

#include <algorithm>

#include <SBL/CADS/Directed_acyclic_graph_with_layers.hpp>

#include <boost/progress.hpp>

namespace SBL
{ 

  namespace GT
  { 

    //List of classes
    template <class HeightFunction, class StableManifoldTraits>
    T_Morse_Smale_Witten_chain_complex;
  

    /**
       \addPackageComponent{Morse_Smale_Witten_chain_complex, T_Morse_Smale_Witten_chain_complex,
       Representation of the complex of the same name,

       \details 

       \tparam PointType type of point representing the critical
       points. 

       \tparam HeightFunction is a functor that return the height of a
       sample and the gradient of two samples. Note that it has to
       define the number type FT it uses for returning a value.

       \tparam StableManifoldTraits Traits class defining types and
       static methods on a stable manifold.

       }
    */
    template <class HeightFunction, class StableManifoldTraits>
    class T_Morse_Smale_Witten_chain_complex
    {

      //Types

    public:

      typedef T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>  Self;

      typedef HeightFunction                                                            Height_function;

      typedef typename HeightFunction::Point                                            Point;

      typedef typename HeightFunction::FT                                               FT;

      typedef typename StableManifoldTraits::Stable_manifold                            Stable_manifold;

      typedef SBL::CADS::T_Directed_acyclic_graph_with_layers<Stable_manifold>          Directed_acyclic_graph;

      typedef typename Directed_acyclic_graph::Vertex                                   Critical_vertex;

      typedef typename std::size_t                                                      Index_type;

      typedef typename Directed_acyclic_graph::Vertices_iterator                        Critical_vertices_iterator;

      typedef typename Directed_acyclic_graph::Layer_iterator                           Critical_vertices_of_same_index_iterator;

      typedef typename Directed_acyclic_graph::Children_iterator                        Faces_iterator;

      typedef typename Directed_acyclic_graph::Parents_iterator                         Cofaces_iterator;

    private:

      typedef typename Directed_acyclic_graph::Edge                                     Edge;

      //! \name Attributes
      //! @{  

    private:  

      //! DAG representing the complex.
      Directed_acyclic_graph         m_dag;

      //! Tag to know if the heigh function is internal.
      bool                           m_is_internal_height_function;

      //! Functor returning the height of a point.
      Height_function*               m_height_function;

      //! Only used in debug mode: check that when cancelling pairs, we only remove the one with the least persistence.
#ifndef NDEBUG
      std::multimap<FT, Edge>        m_delta_heights;
#endif
    
      //! @}
      //! \name Constructors / Destructors
      //! @{  

    public:  
  
      inline T_Morse_Smale_Witten_chain_complex(void);
  
      inline T_Morse_Smale_Witten_chain_complex(Height_function& height_function);
  
      inline ~T_Morse_Smale_Witten_chain_complex(void);
    
      //! @}
      //! \name Combinatorial
      //! @{  

    public:

      inline Index_type get_index(Critical_vertex u)const;

      inline Critical_vertex add_critical_vertex(Index_type k);

      inline Critical_vertex add_critical_vertex(const Point& p, Index_type k);

      inline void connect_critical_vertices(Critical_vertex u, Critical_vertex v);

      inline unsigned get_number_of_critical_vertices(void)const;

      inline unsigned get_number_of_critical_vertices(Index_type k)const;

      inline Critical_vertices_iterator critical_vertices_begin(void)const;

      inline Critical_vertices_iterator critical_vertices_end(void)const;

      inline Critical_vertices_of_same_index_iterator critical_vertices_begin(Index_type k)const;

      inline Critical_vertices_of_same_index_iterator critical_vertices_end(Index_type k)const;

      inline unsigned get_number_of_faces(Critical_vertex u)const;

      //! Checks that u is a face of v.
      inline bool is_face_of(Critical_vertex u, Critical_vertex v)const;

      inline Faces_iterator faces_begin(Critical_vertex u)const;

      inline Faces_iterator faces_end(Critical_vertex u)const;

      inline unsigned get_number_of_cofaces(Critical_vertex u)const;

      inline Cofaces_iterator cofaces_begin(Critical_vertex u)const;

      inline Cofaces_iterator cofaces_end(Critical_vertex u)const;

      //! @}
      //! \name Stable Manifolds
      //! @{  

    public:

      inline Stable_manifold& get_stable_manifold(Critical_vertex u);

      //! @}
      //! \name Levelsets : cutting should be something related to stable manifolds, or Morse_coalescence_forest
      //! @{  

    public:

      //two problems to note:

      //-- difference between sublevelset and cutoff: a sublevelset consists on merging all the basins until a level and to report all the points of basins that are under water; a cutoff consists only to remove all the points that are above a given height (in this sense, there is no merge at all)

      //-- cut_below is not possible: by cutting below, we remove first the minima, so it is required to compute new minima, that is only possible with a specifica algorithm (for NNG or weighted graph for example)

      //For these two reasons, we need the following:

      //-- a cut_above function here that remove all the points below a given level. This has to update also the associated stable manifolds.

      //-- the watershed transform returns two things: the persistences (computed from the first pass) and the clustering (done in the second pass). We can separate these two steps for running them totally independently (the main is the clustering, and it is possible to run the persistence before, or to run only the persistence)

      //To discuss with Frederic.


      inline FT get_height(Critical_vertex u);

      //! @}
      //! \name Simplification
      //! @{  

      //! Simplifies the given pair of critical points by removing them. It returns the critical vertex that receives those.
      inline void cancel_pairs(Critical_vertex u, Critical_vertex v);

      //! @}

    };//end class T_Morse_Smale_Witten_chain_complex

    template <class HeightFunction, class StableManifoldTraits>
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    T_Morse_Smale_Witten_chain_complex(void)
      : m_dag(),
	m_is_internal_height_function(true),
	m_height(new Height_function())	
    {
    }

    template <class HeightFunction, class StableManifoldTraits>
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    T_Morse_Smale_Witten_chain_complex(Height_function& height_function)
      : m_dag(),
	m_is_internal_height_function(false),
	m_height_function(&height_function)
    {
    }

    template <class HeightFunction, class StableManifoldTraits>
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    ~T_Morse_Smale_Witten_chain_complex(void)
    {
      if(this->m_is_internal_height_function)
	delete this->m_height_function;
      this->m_height_function = NULL;
      this->m_dag.clear();
    }

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::Critical_vertex
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    add_critical_vertex(Index_type k)
    {
      while(this->m_dag.get_number_of_layers() <= k)
	this->m_dag.increment_maximal_height();
      return this->m_dag.add_vertex(k);
    }

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::Critical_vertex
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    add_critical_vertex(const Point& p, Index_type k)
    {
      Critical_vertex u = this->add_critical_vertex(k);
      StableManifoldTraits::set_critical_point(p, this->get_stable_manifold(u));
      return u;
    }

    template <class HeightFunction, class StableManifoldTraits>
    void
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    connect_critical_vertices(Critical_vertex u, Critical_vertex v)
    {
      assert(this->get_index(u) == this->get_index(v) + 1);
      assert(this->get_number_of_faces(u) < this->get_index()== this->get_index(v) + 1);
      assert(this->get_height(v) > this->get_height(u));
      Edge e = this->m_dag.add_edge(u, v);
#ifndef NDEBUG
      this->m_delta_heights.insert(std::make_pair(this->get_height(v) - this->get_height(u), e));
#endif
    }

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::Index_type
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    get_index(Critical_vertex u)const
    {
      return this->m_dag.get_height(u);
    }

    template <class HeightFunction, class StableManifoldTraits>
    unsigned
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    get_number_of_critical_vertices(void)const
    {
      return this->m_dag.get_number_of_vertices();
    }

    template <class HeightFunction, class StableManifoldTraits>
    unsigned
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    get_number_of_critical_vertices(Index_type k)const
    {
      return this->m_dag.get_number_of_vertices(k);
    }

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::Critical_vertices_iterator
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    critical_vertices_begin(void)const
    {
      return this->m_dag.vertices_begin();
    }

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::Critical_vertices_iterator
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    critical_vertices_end(void)const
    {
      return this->m_dag.vertices_end();
    }

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::Critical_vertices_of_same_index_iterator
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    critical_vertices_begin(Index_type k)const
    {
      return this->m_dag.layer_begin(k);
    }

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::Critical_vertices_of_same_index_iterator
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    critical_vertices_end(Index_type k)const
    {
      return this->m_dag.layer_end(k);
    }

    template <class HeightFunction, class StableManifoldTraits>
    unsigned
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    get_number_of_faces(Critical_vertex u)const
    {
      return this->m_dag.get_number_of_children(u);
    }

    template <class HeightFunction, class StableManifoldTraits>
    bool
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    is_face_of(Critical_vertex u, Critical_vertex v)const
    {
      return this->m_dag.is_parent_of(v, u);
    }

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::Faces_iterator
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    faces_begin(Critical_vertex u)const
    {
      return this->m_dag.children_begin(u);
    }

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::Faces_iterator
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    faces_end(Critical_vertex u)const
    {
      return this->m_dag.children_end(u);
    }

    template <class HeightFunction, class StableManifoldTraits>
    unsigned
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    get_number_of_cofaces(Critical_vertex u)const
    {
      return this->m_dag.get_number_of_parents(u);
    }

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::Cofaces_iterator
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    cofaces_begin(Critical_vertex u)const
    {
      return this->m_dag.parents_begin(u);
    }

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::Cofaces_iterator
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    cofaces_end(Critical_vertex u)const
    {
      return this->m_dag.parents_end(u);
    }

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::Stable_manifold&
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    get_stable_manifold(Critical_vertex u)const
    {
      return this->m_dag[u];
    }

    inline Stable_manifold& get_stable_manifold(Critical_vertex u);

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::FT    
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    get_height(Critical_vertex u)
    {
      return (*this->m_height)(u);
    }

    template <class HeightFunction, class StableManifoldTraits>
    void
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    cancel_pairs(Critical_vertex u, Critical_vertex v)
    {
      assert(this->get_index(u) == 0 && this->get_index(v) == 1);
      assert(this->is_face_of(u, v));
      assert(this->m_delta_heights.lower_bound(this->get_height(v) - this->get_height(u)) == this->m_delta_heights.begin());

      //remove from the delta heights map all the values associated to edges involving u and v.
#ifndef NDEBUG
      typename std::multimap<FT, Edge>::iterator it = this->m_delta_heights.begin();
      typename std::multimap<FT, Edge>::iterator remover;
      while(it != this->m_delta_heights.end())
	{
	  remover = it;
	  it++;
	  if(this->m_dag.get_parent(remover->second) == u || this->m_dag.get_child(remover->second) == u ||
	     this->m_dag.get_parent(remover->second) == v || this->m_dag.get_child(remover->second) == v)
	    this->m_delta_heights.erase(remover);
	}
#endif

      //See paper of Cazals and Cohen-Steiner Nov. 2010
      //get all the cofaces C of u and all faces F of v:
      //-- if c in C is a coface of f in F, we remove the edge between c and f,
      //-- otherwise we add the edge.
      //Finally, we remove u and v.

      std::vector<Critical_vertex> C;
      for(Cofaces_iterator it = this->cofaces_begin(u); it != this->cofaces_end(u); it++)
	C.push_back(*it);

      std::vector<Critical_vertex> F;
      for(Cofaces_iterator it = this->faces_begin(v); it != this->faces_end(v); it++)
	F.push_back(*it);	    

      for(unsigned i = 0; i < C.size(); i++)
	for(unsigned j = 0; j < F.size(); j++)
	  if(this->is_face_of(F[j], C[i]))
	    {
	      //TEST DEBUG: be sure that all edges that are removed involve u or v.
	      assert(F[j] == u || C[i] == v);
	      this->m_dag.remove_edge(F[j], C[i]);
	    }
	  else
	    {
	      //Be sure that all edges that are added does not involve u and v.
	      assert(F[j] != u && C[i] != v);
	      Edge e = this->m_dag.add_edge(F[j], C[i]);
#ifndef NDEBUG
	      assert(this->get_height(C[i]) - this->get_height(F[j]) >= this->m_delta_heights.begin()->first);
	      this->m_delta_heights.insert(std::make_pair(this->get_height(C[i]) - this->get_height(F[j]), e));
#endif
	    }

      assert(this->get_number_of_cofaces(u) == 0);
      assert(this->get_number_of_faces(v) == 0);

      this->m_dag.clear_vertex(u);
      this->m_dag.remove_vertex(u);
      this->m_dag.clear_vertex(v);
      this->m_dag.remove_vertex(v);
    }

  }//end namespace GT

}//end namespace SBL


#endif

