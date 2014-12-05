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

#include <algorithm>

#include <SBL/GT/Morse_theory_based_watershed_transform.hpp>

#include <SBL/IO/Directed_acyclic_graph_with_layers_serialize.hpp>

#include <boost/serialization/list.hpp>

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

namespace SBL
{ 

  namespace GT
  { 

    //List of classes
    template <class Point>
    class T_Stable_manifold_as_list_traits;
    template <class HeightFunction, class StableManifoldTraits>
    class T_Morse_Smale_Witten_chain_complex;
  

    /**
       \addPackageComponent{Morse_Smale_Witten_chain_complex, T_Stable_manifold_as_list_traits,
       Simple representation of a stable manifold as a list of points,

       \details 

       \tparam Point Type of points in the stable manifold. 
       }
    */
    template <class Point>
    class T_Stable_manifold_as_list_traits
    {

      //Types

    public:

      typedef T_Stable_manifold_as_list_traits<Point> Self;

      typedef std::list<Point>                        Stable_manifold;

      //! \name Requirements
      //! @{

    public:

      //! Adds a point to the input manifold in constant time.
      static inline void add_point(const Point& p, Stable_manifold& manifold);

      //! Returns the list of points of the input manifold in the output iterator in linear time to the size of the input manifold
      template <class OutputIterator>
      static inline OutputIterator get_points(Stable_manifold& manifold, OutputIterator out);

      //! Merges the manifold man_1 into man_2 by merging the lists in constant time (this reduces the size of man_1, and increases the size of man_2).
      static inline void merge_in(Stable_manifold& man_1, Stable_manifold& man_2);

      //! @}

    };//end class T_Stable_manifold_as_list_traits
  

    /**
       \addPackageComponent{Morse_Smale_Witten_chain_complex, T_Morse_Smale_Witten_chain_complex,
       Representation of the complex of the same name,

       \details 

       \tparam HeightFunction is a functor that return the height of a
       sample and the gradient of two samples. Note that it has to
       define the number type FT it uses for returning a value, and the type Point it uses as input.

       \tparam StableManifoldTraits Traits class defining types and
       static methods on a stable manifold.

       }
    */
    template <class HeightFunction, class StableManifoldTraits = T_Stable_manifold_as_list_traits<typename HeightFunction::Point> >
    class T_Morse_Smale_Witten_chain_complex
    {

      //Types

    public:

      typedef T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>  Self;

      typedef HeightFunction                                                            Height_function;

      typedef typename HeightFunction::Point                                            Point;

      typedef typename HeightFunction::FT                                               FT;

      typedef typename StableManifoldTraits::Stable_manifold                            Stable_manifold;

      struct Vertex_property;

      typedef SBL::CADS::T_Directed_acyclic_graph_with_layers<Vertex_property>          Directed_acyclic_graph;

      typedef typename Directed_acyclic_graph::Vertex                                   Critical_vertex;

      typedef typename std::size_t                                                      Index_type;

      typedef typename Directed_acyclic_graph::Vertices_iterator                        Critical_vertices_iterator;

      typedef typename Directed_acyclic_graph::Layer_iterator                           Critical_vertices_of_same_index_iterator;

      typedef typename Directed_acyclic_graph::Children_iterator                        Faces_iterator;

      typedef typename Directed_acyclic_graph::Parents_iterator                         Cofaces_iterator;

      typedef typename boost::adjacency_list<boost::vecS, boost::vecS, 
					     boost::bidirectionalS, Critical_vertex>    Coalescence_forest;

    private:

      typedef typename Directed_acyclic_graph::Edge                                     Edge;

      class Is_lower_vertices_pair;

      typedef std::multiset<std::pair<Critical_vertex, Critical_vertex>, 
			    Is_lower_vertices_pair>                                    Vertices_pair_set;

      class Get_adjacent_vertices;
      
      class Get_height;

    public:

      typedef T_Morse_theory_based_watershed_transform<Critical_vertex,
						       Get_adjacent_vertices,
						       Get_height>                     Watershed_transform;

      //! \name Attributes
      //! @{  

    private:  

      //! DAG representing the complex.
      Directed_acyclic_graph         m_dag;

      //! Tag to know if the heigh function is internal.
      bool                           m_is_internal_height_function;

      //! Functor returning the height of a point.
      Height_function*               m_height_function;
    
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

      inline Critical_vertex add_critical_vertex(const Point& p, Index_type k);

      inline const Point& get_critical_point(Critical_vertex u);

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

      inline void add_point_to_stable_manifold(const Point& p, Critical_vertex u);

      inline Stable_manifold& get_stable_manifold(Critical_vertex u);

      inline FT get_lower_bound_of_stable_manifold(Critical_vertex u);

      inline const FT& get_upper_bound_of_stable_manifold(Critical_vertex u);

      //! @}
      //! \name Morse Function
      //! @{  

    private:

      inline void cancel_pair(Critical_vertex u, Critical_vertex v);

    public:

      //! \brief Sets the height function of the complex.
      //! \pre Only callable if the underlying DAG is empty.
      inline void set_height_function(Height_function& height_function);

      inline FT get_height(const Point& p);

      inline FT get_height(Critical_vertex u);

      template <class OutputIterator>
      inline OutputIterator get_sublevelsets(const FT& threshold, OutputIterator out);

      template <class SublevelsetEngine, class OutputIterator>
      inline OutputIterator get_sublevelsets(SublevelsetEngine& engine, const FT& threshold, OutputIterator out);

      template <class OutputIterator>
      inline OutputIterator get_persistence_diagram(OutputIterator out);

      inline void cancel_pairs(const FT& threshold);

      //! Simplifies the given pair of critical points by removing them. It returns the critical vertex that receives those.
      template <class Persistence0Engine>
      inline void cancel_pairs(Persistence0Engine& engine, const FT& threshold);

      //! Builds the Morse coalescence forest associated to this complex with the input algorithm.
      template <class CoalescenceForestBuilder>
      inline void build_coalescence_forest(CoalescenceForestBuilder& engine, Coalescence_forest& forest);

      //! Builds the Morse coalescence forest associated to this complex with the input algorithm, up to the given threshold.
      template <class CoalescenceForestBuilder>
      inline void build_coalescence_forest(CoalescenceForestBuilder& engine, Coalescence_forest& forest, const FT& threshold);

      //! Builds the Morse coalescence forest associated to this complex with a default algorithm, up to the given threshold.
      inline void build_coalescence_forest(Coalescence_forest& forest);

      //! Builds the Morse coalescence forest associated to this complex with a default algorithm, up to the given threshold.
      inline void build_coalescence_forest(Coalescence_forest& forest, const FT& threshold);

      //! @}
      //! \name Serialization
      //! @{  

    private:

      friend boost::serialization::access;

      template <class Archive>
      inline void serialize(Archive& ar, unsigned BOOST_PFTO int version);

      //! @}

    };//end class T_Morse_Smale_Witten_chain_complex

    //Implementation

    template <class Point>
    void
    T_Stable_manifold_as_list_traits<Point>::
    add_point(const Point& p, Stable_manifold& manifold)
    {
      manifold.push_back(p);
    }

    template <class Point>
    template <class OutputIterator>
    OutputIterator
    T_Stable_manifold_as_list_traits<Point>::
    get_points(Stable_manifold& manifold, OutputIterator out)
    {
      return std::copy(manifold.begin(), manifold.end(), out);
    }

    template <class Point>
    void
    T_Stable_manifold_as_list_traits<Point>::
    merge_in(Stable_manifold& man_1, Stable_manifold& man_2)
    {
      man_2.splice(man_2.end(), man_1);
    }
    
    template <class HeightFunction, class StableManifoldTraits>
    struct T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
      Vertex_property
    {
      Stable_manifold stable_manifold;
      
      Point           critical_point;
      
      FT              upper_bound;

      friend boost::serialization::access;

      template <class Archive>
      inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
      {
	ar & boost::serialization::make_nvp("stable_manifold", stable_manifold);
	ar & boost::serialization::make_nvp("critical_point", critical_point);
	ar & boost::serialization::make_nvp("upper_bound", upper_bound);
      }
    }; // end struct Vertex_property

    template <class HeightFunction, class StableManifoldTraits>
    class T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
      Is_lower_vertices_pair
    {

    private:

      Self*                 m_self;

    public:

      inline Is_lower_vertices_pair(Self* self = NULL)
	: m_self(self)
      {
	assert(this->m_self != NULL);
      }

      inline bool operator()(const std::pair<Critical_vertex, Critical_vertex>& p_1, 
			     const std::pair<Critical_vertex, Critical_vertex>& p_2)const
      {
	return
	  this->m_self->get_height(p_1.second) + this->m_self->get_height(p_2.first) <
	    this->m_self->get_height(p_2.second) + this->m_self->get_height(p_1.first);
      }
    };//end class Is_lower_vertices_pair

    template <class HeightFunction, class StableManifoldTraits>
    class T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
      Get_adjacent_vertices
    {

    private:

      Self* m_self;

    public:

      inline Get_adjacent_vertices(Self* self = NULL)
	: m_self(self)
      {
	assert(this->m_self != NULL);
      }

      template <class OutputIterator>
      inline OutputIterator operator()(const Critical_vertex& u, OutputIterator out)const
      {
	return std::copy(this->m_self->faces_begin(u), this->m_self->faces_end(u), out);
      }
    };//end class Get_adjacent_vertices

    template <class HeightFunction, class StableManifoldTraits>
    class T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
      Get_height : public HeightFunction
    {

    public:

      typedef Critical_vertex Point;

    private:

      Self* m_self;

    public:

      inline Get_height(Self* self)
	: m_self(self)
      {
	assert(this->m_self != NULL);
      }

      FT operator()(const Critical_vertex& u)const
      {
	return this->m_self->get_height(u);
      }
    };//end class Get_height
    
    template <class HeightFunction, class StableManifoldTraits>
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    T_Morse_Smale_Witten_chain_complex(void)
      : m_dag(),
	m_is_internal_height_function(true),
	m_height_function(new Height_function())	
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
    add_critical_vertex(const Point& p, Index_type k)
    {
      while(this->m_dag.get_number_of_layers() <= k)
	this->m_dag.increment_maximal_height();
      Critical_vertex u = this->m_dag.add_vertex(k);
      this->m_dag[u].critical_point = p;
      this->m_dag[u].upper_bound = this->get_height(u);
      return u;
    }

    template <class HeightFunction, class StableManifoldTraits>
    const typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::Point&
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    get_critical_point(Critical_vertex u)
    {
      return this->m_dag[u].critical_point;
    }

    template <class HeightFunction, class StableManifoldTraits>
    void
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    connect_critical_vertices(Critical_vertex u, Critical_vertex v)
    {
      assert(this->get_index(u) == this->get_index(v) + 1);
      //for monkey saddles, disable the assert
      //      assert(this->get_number_of_faces(u) < this->get_index(u) + 1);
      assert(this->get_height(v) < this->get_height(u));
      Edge e = this->m_dag.add_edge(u, v);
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
      return this->m_dag.is_parent(v, u);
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
    void
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    add_point_to_stable_manifold(const Point& p, Critical_vertex u)
    {
      assert(this->get_lower_bound_of_stable_manifold(u) <= (*this->m_height_function)(p));

      FT upper_bound = (*this->m_height_function)(p);
      StableManifoldTraits::add_point(p, this->get_stable_manifold(u));
      if(this->m_dag[u].upper_bound < upper_bound)
	this->m_dag[u].upper_bound = upper_bound;
    }

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::Stable_manifold&
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    get_stable_manifold(Critical_vertex u)
    {
      return this->m_dag[u].stable_manifold;
    }

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::FT
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    get_lower_bound_of_stable_manifold(Critical_vertex u)
    {
      return this->get_height(u);
    }

    template <class HeightFunction, class StableManifoldTraits>
    const typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::FT&
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    get_upper_bound_of_stable_manifold(Critical_vertex u)
    {
      return this->m_dag[u].upper_bound;
    }

    template <class HeightFunction, class StableManifoldTraits>
    void
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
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

    template <class HeightFunction, class StableManifoldTraits>
    void
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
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

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::FT    
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    get_height(const Point& p)
    {
      return (*this->m_height_function)(p);
    }

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::FT    
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    get_height(Critical_vertex u)
    {
      return (*this->m_height_function)(this->get_critical_point(u));
    }

    template <class HeightFunction, class StableManifoldTraits>
    template <class SublevelsetEngine, class OutputIterator>
    OutputIterator 
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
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

    template <class HeightFunction, class StableManifoldTraits>
    template <class OutputIterator>
    OutputIterator 
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    get_sublevelsets(const FT& threshold, OutputIterator out)
    {
      Get_adjacent_vertices get_adjacent_vertices_function(this);
      Get_height get_height_function(this);
      Watershed_transform engine(get_adjacent_vertices_function, get_height_function);
      return this->get_sublevelsets(engine, threshold, out);
    }

    template <class HeightFunction, class StableManifoldTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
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

    template <class HeightFunction, class StableManifoldTraits>
    template <class Persistence0Engine>
    void
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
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

    template <class HeightFunction, class StableManifoldTraits>
    void
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    cancel_pairs(const FT& threshold)
    {
      Get_adjacent_vertices get_adjacent_vertices_function(this);
      Get_height get_height_function(this);
      Watershed_transform engine(get_adjacent_vertices_function, get_height_function);
      this->cancel_pairs(engine, threshold);
    }

    template <class HeightFunction, class StableManifoldTraits>
    template <class CoalescenceForestBuilder>
    void
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    build_coalescence_forest(CoalescenceForestBuilder& engine, Coalescence_forest& forest)
    {
      std::vector<Critical_vertex> critical_vertices;
      std::copy(this->critical_vertices_begin(0), this->critical_vertices_end(0), std::back_inserter(critical_vertices));
      std::copy(this->critical_vertices_begin(1), this->critical_vertices_end(1), std::back_inserter(critical_vertices));
      engine(critical_vertices.begin(), critical_vertices.end(), forest);
    }

    template <class HeightFunction, class StableManifoldTraits>
    template <class CoalescenceForestBuilder>
    void
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    build_coalescence_forest(CoalescenceForestBuilder& engine, Coalescence_forest& forest, const FT& threshold)
    {
      std::vector<Critical_vertex> critical_vertices;
      std::copy(this->critical_vertices_begin(0), this->critical_vertices_end(0), std::back_inserter(critical_vertices));
      std::copy(this->critical_vertices_begin(1), this->critical_vertices_end(1), std::back_inserter(critical_vertices));
      engine(critical_vertices.begin(), critical_vertices.end(), forest, threshold);
    }

    template <class HeightFunction, class StableManifoldTraits>
    void
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    build_coalescence_forest(Coalescence_forest& forest)
    {
      Get_adjacent_vertices get_adjacent_vertices_function(this);
      Get_height get_height_function(this);
      Watershed_transform engine(get_adjacent_vertices_function, get_height_function);
      this->build_coalescence_forest(engine, forest);

    }

    template <class HeightFunction, class StableManifoldTraits>
    void
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    build_coalescence_forest(Coalescence_forest& forest, const FT& threshold)
    {
      Get_adjacent_vertices get_adjacent_vertices_function(this);
      Get_height get_height_function(this);
      Watershed_transform engine(get_adjacent_vertices_function, get_height_function);
      this->build_coalescence_forest(engine, forest, threshold);

    }

    template <class HeightFunction, class StableManifoldTraits>
    template <class Archive>
    void
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    serialize(Archive& ar, unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("graph", this->m_dag);      
    }

  }//end namespace GT

}//end namespace SBL


#endif

