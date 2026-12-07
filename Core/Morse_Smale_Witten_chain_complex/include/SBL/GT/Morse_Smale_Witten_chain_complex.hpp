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

#include<stack>
#include<set>
#include <algorithm>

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
    template <class Point>                                         class T_Stable_manifold_as_list_traits;
    template <class MorseFunction, class StableManifoldTraits>     class T_Morse_Smale_Witten_chain_complex;

    /**
       \sbl_add_package_main_class{Morse_Smale_Witten_chain_complex, T_Stable_manifold_as_list_traits,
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
      static inline void add_point(const Point& p, Stable_manifold& manifold)
      {manifold.push_back(p);}

      //! Returns the list of points of the input manifold in the output iterator in linear time to the size of the input manifold
      template <class OutputIterator>
      static inline OutputIterator get_points(Stable_manifold& manifold, OutputIterator out)
      {return std::copy(manifold.begin(), manifold.end(), out);}
      
      //! Merges the manifold man_1 into man_2 by merging the lists in constant time (this reduces the size of man_1, and increases the size of man_2).
      static inline void merge_in(Stable_manifold& man_1, Stable_manifold& man_2)
      {man_2.splice(man_2.end(), man_1);}
      //! @}

    };//end class T_Stable_manifold_as_list_traits
  

    /**
       \sbl_add_package_main_class{Morse_Smale_Witten_chain_complex, T_Morse_Smale_Witten_chain_complex,
       Representation of the complex of the same name,

       \details 

       \tparam MorseFunction is a functor that return the height of a
       sample and the gradient of two samples. Note that it has to
       define the number type FT it uses for returning a value\, and the type Point it uses as input.

       \tparam StableManifoldTraits Traits class defining types and
       static methods on a stable manifold.

       }
    */
    template <class MorseFunction, class StableManifoldTraits = T_Stable_manifold_as_list_traits<typename MorseFunction::Point> >
    class T_Morse_Smale_Witten_chain_complex
    {

      //Types

    public:

      typedef T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>  Self;

      typedef MorseFunction                                                            Morse_function;
      typedef typename MorseFunction::Point                                            Point;
      typedef typename MorseFunction::FT                                               FT;

      //! \copydoc T_Stable_manifold_as_list_traits
      typedef StableManifoldTraits                                                     Stable_manifold_traits;

      typedef typename StableManifoldTraits::Stable_manifold                           Stable_manifold;

      class Vertex_property;

      typedef SBL::CADS::T_Directed_acyclic_graph_with_layers<Vertex_property>         Directed_acyclic_graph;
      typedef typename Directed_acyclic_graph::Vertex                                  Critical_vertex;
      typedef typename std::size_t                                                     Morse_index_type;
      typedef typename Directed_acyclic_graph::Vertices_iterator                       Critical_vertices_iterator;
      typedef typename Directed_acyclic_graph::Layer_iterator                          Critical_vertices_of_same_index_iterator;
      typedef typename Directed_acyclic_graph::Children_iterator                       Faces_iterator;
      typedef typename Directed_acyclic_graph::Parents_iterator                        Cofaces_iterator;

      //! \name Attributes
      //! @{  

    private:  

      //! DAG representing the complex.
      Directed_acyclic_graph         m_dag;

      //! Tag to know if the height function is internal.
      bool                           m_is_internal_Morse_function;

      //! Functor returning the height of a point.
      Morse_function*                m_Morse_function;
      
      //! Report or skip saddle SM: yes:all pts flowing to a min are reported no: only pts in the interior of the SM of a min are reported
      bool m_skip_saddle_SM;

      //! @}
      //! \name Constructors / Destructors
      //! @{  

    public:  
  
      inline T_Morse_Smale_Witten_chain_complex();
      inline T_Morse_Smale_Witten_chain_complex(Morse_function& function);
      inline ~T_Morse_Smale_Witten_chain_complex();
    
      //! @}
      //! \name Manipulation
      //! @{  

    public:

      //! Adds a critical vertex of index k associated to the input point p.
      inline Critical_vertex add_critical_vertex(const Point& p, Morse_index_type k);

      //! Adds a critical vertex of index k that has no critical point, and a lower bound for its Morse function value.
      inline Critical_vertex add_abstract_critical_vertex(const FT& lower_bound, Morse_index_type k);

      //! Adds a critical vertex of index k that has no critical point, and no defined lower bound for its Morse function value.
      inline Critical_vertex add_abstract_critical_vertex(Morse_index_type k);

      //! Connects u and v such that u is one index higher than v. If u is purely abstract, its lower bound is updated from the value of v.
      inline void connect_critical_vertices(Critical_vertex u, Critical_vertex v);
 
      //! Removes all critical vertices in the complex that are in the same connected component as u.
      inline void remove_connected_component(Critical_vertex u);

      //! Simplifies the chain complex by cancelling the pair (u, v), where u is a face of v.
      inline void cancel_pair(Critical_vertex u, Critical_vertex v);
    
      //! @}
      //! \name Traversal
      //! @{  

    public:
      
      void set_skip_saddle_SM_switch(bool skip_saddle_SM){
	m_skip_saddle_SM = skip_saddle_SM;
      }

      //! Starts the set of all critical vertices.
      inline Critical_vertices_iterator critical_vertices_begin(void)const;

      //! Ends the set of all critical vertices.
      inline Critical_vertices_iterator critical_vertices_end(void)const;

      //! Starts the set of critical vertices of index k.
      inline Critical_vertices_of_same_index_iterator critical_vertices_begin(Morse_index_type k)const;

      //! Ends the set of critical vertices of index k.
      inline Critical_vertices_of_same_index_iterator critical_vertices_end(Morse_index_type k)const;

      //! Starts the set of faces of u, that are incident critical vertices of higher index.
      inline Faces_iterator faces_begin(Critical_vertex u)const;

      //! Ends the set of faces of u, that are incident critical vertices of higher index.
      inline Faces_iterator faces_end(Critical_vertex u)const;
      
      //! Starts the set of cofaces of u, that are incident critical vertices of lower index.
      inline Cofaces_iterator cofaces_begin(Critical_vertex u)const;

      //! Ends the set of cofaces of u, that are incident critical vertices of lower index.
      inline Cofaces_iterator cofaces_end(Critical_vertex u)const;

      //! Returns the common cofaces of u and v, sharing the same index.
      template <class OutputIterator>
      inline OutputIterator get_common_cofaces(Critical_vertex u, Critical_vertex v, OutputIterator out)const;                               
 
      //! Returns the common cofaces of the input critical vertices, sharing the same index.
      template <class InputIterator, class OutputIterator>                                         
      inline OutputIterator get_common_cofaces(InputIterator begin, InputIterator end, OutputIterator out)const;

    
      //! @}
      //! \name Combinatorial
      //! @{  

    public:

      //! Returns the data structure ofthe chain complex, that is a directed acyclic graph.
      inline const Directed_acyclic_graph& get_directed_acyclic_graph(void)const;

      //! Returns the point associated to u, a non-abstract vertex.
      inline const Point& get_critical_point(Critical_vertex u);

      //! Returns the index of a critical vertex.
      inline Morse_index_type get_Morse_index(Critical_vertex u)const;

      //! Returns true iff there is no associated point to u.
      inline bool is_abstract_critical_vertex(Critical_vertex u)const;

      //! Returns true iff there is no associated point to u and no lower bound.
      inline bool is_pure_abstract_critical_vertex(Critical_vertex u)const;

      //! Returns the number of vertices.
      inline unsigned get_number_of_critical_vertices(void)const;

      //! Returns the number of vertices wof index k.
      inline unsigned get_number_of_critical_vertices(Morse_index_type k)const;

      //! Checks that u and v are incident, and that the index of v is higher than the index u.
      inline bool is_face_of(Critical_vertex u, Critical_vertex v)const;
      
      //! Returns the number of incident vertices of u with a higher index.
      inline unsigned get_number_of_faces(Critical_vertex u)const;

      //! Returns the number of incident vertices of u with a lower index.
      inline unsigned get_number_of_cofaces(Critical_vertex u)const;

      //! @}
      //! \name Stable Manifolds
      //! @{  

    public:

      //! Adds p to the stable manifold of u.
      inline void add_point_to_stable_manifold(const Point& p, Critical_vertex u);

      //! Returns the stable manifold of u.
      inline Stable_manifold& get_stable_manifold(Critical_vertex u);

      //! Returns the lower bound of the stable manifold of u. When u is purely abstract and has no point in its stable manifold, its lower bound is estimated from its faces.
      inline FT get_lower_bound_of_stable_manifold(Critical_vertex u);

      //! Returns the upper bound of the stable manifold of u when u is not purely abstract or its stable manifold has at least one point; returns its lower bound otherwise.
      inline FT get_upper_bound_of_stable_manifold(Critical_vertex u);

      //! @}
      //! \name Morse Function
      //! @{  

    public:

      //! Returns the associated function as a functor.
      inline Morse_function& get_Morse_function(void);

      //! \brief Sets the Morse function of the complex.
      //! \pre Only callable if the underlying DAG is empty.
      inline void set_Morse_function(Morse_function& function);

      //! Returns the value of a point.
      inline FT get_Morse_function_value(const Point& p);

      //! Returns the value of a vertex.
      inline FT get_Morse_function_value(Critical_vertex u);

      //! @}
      //! \name Serialization
      //! @{  

    private:

      //! \cond INTERNAL_PUBLIC_METHODS

      friend class boost::serialization::access;

      //! \endcond

      template <class Archive>
      inline void serialize(Archive& ar, unsigned BOOST_PFTO int version);

      //! @}

    };//end class T_Morse_Smale_Witten_chain_complex

    //Implementation


    
    template <class MorseFunction, class StableManifoldTraits>
    class T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
      Vertex_property
    {

    public:

      Stable_manifold stable_manifold;
      bool            has_critical_point;
      bool            has_lower_bound;
      Point           critical_point;
      FT              lower_bound;
      FT              upper_bound;

    public:

      inline Vertex_property(void)
	: stable_manifold(),
	  has_critical_point(false),
	  has_lower_bound(false),
	  critical_point(),
	  lower_bound(0),
	  upper_bound(0)
      {
      }

      //! \cond INTERNAL_PUBLIC_METHODS

      friend class boost::serialization::access;

      //! \endcond

      template <class Archive>
      inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
      {
	ar & boost::serialization::make_nvp("stable_manifold", stable_manifold);
	ar & boost::serialization::make_nvp("has_critical_point", has_critical_point);
	if(has_critical_point)
	  ar & boost::serialization::make_nvp("critical_point", critical_point);
	ar & boost::serialization::make_nvp("has_lower_bound", has_lower_bound);
	if(has_lower_bound)
	  ar & boost::serialization::make_nvp("lower_bound", lower_bound);
	ar & boost::serialization::make_nvp("upper_bound", upper_bound);
      }
    }; // end struct Vertex_property
    


    template <class MorseFunction, class StableManifoldTraits>
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    T_Morse_Smale_Witten_chain_complex()
      : m_dag(),
	m_is_internal_Morse_function(true),
	m_Morse_function(new Morse_function()),
	m_skip_saddle_SM(false)
    {
    }

    template <class MorseFunction, class StableManifoldTraits>
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    T_Morse_Smale_Witten_chain_complex(Morse_function& function)
      : m_dag(),
	m_is_internal_Morse_function(false),
	m_Morse_function(&function),
	m_skip_saddle_SM(false)
    {
    }

    template <class MorseFunction, class StableManifoldTraits>
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    ~T_Morse_Smale_Witten_chain_complex()
    {
      if(this->m_is_internal_Morse_function)
	delete this->m_Morse_function;
      this->m_Morse_function = NULL;
      this->m_dag.clear();
    }

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::Critical_vertex
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    add_abstract_critical_vertex(const FT& lower_bound, Morse_index_type k)
    {
      while(this->m_dag.get_number_of_layers() <= k)
	this->m_dag.increment_maximal_height();
      Critical_vertex u = this->m_dag.add_vertex(k);
      this->m_dag[u].has_critical_point = false;
      this->m_dag[u].has_lower_bound = true;
      this->m_dag[u].lower_bound = lower_bound;
      this->m_dag[u].upper_bound = lower_bound;
      return u;
    }

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::Critical_vertex
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    add_abstract_critical_vertex(Morse_index_type k)
    {
      assert(k > 0);
      while(this->m_dag.get_number_of_layers() <= k)
	this->m_dag.increment_maximal_height();
      Critical_vertex u = this->m_dag.add_vertex(k);
      this->m_dag[u].has_critical_point = false;
      this->m_dag[u].has_lower_bound = false;
      return u;
    }

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::Critical_vertex
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    add_critical_vertex(const Point& p, Morse_index_type k)
    {
      while(this->m_dag.get_number_of_layers() <= k)
	this->m_dag.increment_maximal_height();
      Critical_vertex u = this->m_dag.add_vertex(k);
      this->m_dag[u].has_critical_point = true;
      this->m_dag[u].has_lower_bound = true;
      this->m_dag[u].critical_point = p;
      this->m_dag[u].lower_bound = this->get_Morse_function_value(p);
      this->m_dag[u].upper_bound = this->m_dag[u].lower_bound;
      return u;
    }

    template <class MorseFunction, class StableManifoldTraits>
    bool
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    is_abstract_critical_vertex(Critical_vertex u)const
    {
      return !this->m_dag[u].has_critical_point;
    }

    template <class MorseFunction, class StableManifoldTraits>
    bool
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    is_pure_abstract_critical_vertex(Critical_vertex u)const
    {
      return this->is_abstract_critical_vertex(u) && !this->m_dag[u].has_lower_bound;
    }

    template <class MorseFunction, class StableManifoldTraits>
    const typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::Point&
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    get_critical_point(Critical_vertex u)
    {
      assert(!this->is_abstract_critical_vertex(u));
      return this->m_dag[u].critical_point;
    }

    template <class MorseFunction, class StableManifoldTraits>
    void
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    connect_critical_vertices(Critical_vertex u, Critical_vertex v)
    {
      assert(!this->is_face_of(v, u));
      assert(this->get_Morse_index(u) == this->get_Morse_index(v) + 1);

      //u is pure abstract or has a lower Morse function value
      assert(this->is_pure_abstract_critical_vertex(u) || 
	     (this->get_Morse_function_value(v) <= this->get_Morse_function_value(u)));
      this->m_dag.add_edge(u, v);

      if(this->is_pure_abstract_critical_vertex(u))
	{
	  for(Faces_iterator it = this->faces_begin(u); it != this->faces_end(u); it++)
	    {
	      FT l = this->m_dag[u].lower_bound;
	      FT r = this->get_lower_bound_of_stable_manifold(*it);
	      if(it == this->faces_begin(u) || l < r)
		this->m_dag[u].lower_bound = this->get_lower_bound_of_stable_manifold(*it);
	    }
	}
    }

    template <class MorseFunction, class StableManifoldTraits>
    const typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::Directed_acyclic_graph&
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    get_directed_acyclic_graph(void)const
    {
      return this->m_dag;
    }                                                                                                                                     

    template <class MorseFunction, class StableManifoldTraits>                                                                             
    void
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::                                                          
    remove_connected_component(Critical_vertex u)
    {         
      std::set<Critical_vertex> vertices_set;
      std::stack<Critical_vertex> vertices_stack;
      vertices_stack.push(u);
      vertices_set.insert(u);
      while(!vertices_stack.empty())
	{
	  Critical_vertex v = vertices_stack.top();
	  vertices_stack.pop();
	  for(Faces_iterator it = this->faces_begin(v); it != this->faces_end(v); it++)
	    if(vertices_set.find(*it) == vertices_set.end())
	      {
		vertices_set.insert(*it);
		vertices_stack.push(*it);
	      }                                                                
          for(Cofaces_iterator it = this->cofaces_begin(v); it != this->cofaces_end(v); it++)
            if(vertices_set.find(*it) == vertices_set.end())
              {
		vertices_set.insert(*it);
		vertices_stack.push(*it);  
              }                                                          
	}

      for(typename std::set<Critical_vertex>::const_iterator it = vertices_set.begin(); it != vertices_set.end(); it++)
	{
	  this->m_dag.clear_vertex(*it);
	  this->m_dag.remove_vertex(*it);
	}
      
    }      

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::Morse_index_type
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    get_Morse_index(Critical_vertex u)const
    {
      return this->m_dag.get_height(u);
    }

    template <class MorseFunction, class StableManifoldTraits>
    unsigned
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    get_number_of_critical_vertices(void)const
    {
      return this->m_dag.get_number_of_vertices();
    }

    template <class MorseFunction, class StableManifoldTraits>
    unsigned
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    get_number_of_critical_vertices(Morse_index_type k)const
    {
      return this->m_dag.get_number_of_vertices(k);
    }

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::Critical_vertices_iterator
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    critical_vertices_begin(void)const
    {
      return this->m_dag.vertices_begin();
    }

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::Critical_vertices_iterator
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    critical_vertices_end(void)const
    {
      return this->m_dag.vertices_end();
    }

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::Critical_vertices_of_same_index_iterator
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    critical_vertices_begin(Morse_index_type k)const
    {
      return this->m_dag.layer_begin(k);
    }

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::Critical_vertices_of_same_index_iterator
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    critical_vertices_end(Morse_index_type k)const
    {
      return this->m_dag.layer_end(k);
    }

    template <class MorseFunction, class StableManifoldTraits>
    unsigned
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    get_number_of_faces(Critical_vertex u)const
    {
      return this->m_dag.get_number_of_children(u);
    }

    template <class MorseFunction, class StableManifoldTraits>
    bool
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    is_face_of(Critical_vertex u, Critical_vertex v)const
    {
      return this->m_dag.is_parent(v, u);
    }

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::Faces_iterator
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    faces_begin(Critical_vertex u)const
    {
      return this->m_dag.children_begin(u);
    }

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::Faces_iterator
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    faces_end(Critical_vertex u)const
    {
      return this->m_dag.children_end(u);
    }

    template <class MorseFunction, class StableManifoldTraits>
    unsigned
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    get_number_of_cofaces(Critical_vertex u)const
    {
      return this->m_dag.get_number_of_parents(u);
    }

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::Cofaces_iterator
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    cofaces_begin(Critical_vertex u)const
    {
      return this->m_dag.parents_begin(u);
    }

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::Cofaces_iterator
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    cofaces_end(Critical_vertex u)const
    {
      return this->m_dag.parents_end(u);
    }

    template <class MorseFunction, class StableManifoldTraits>
    template <class OutputIterator>
    OutputIterator
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    get_common_cofaces(Critical_vertex u, Critical_vertex v, OutputIterator out)const
    {
      assert(this->get_Morse_index(u) == this->get_Morse_index(v));
      for(Cofaces_iterator it = this->cofaces_begin(u); it != this->cofaces_end(u); it++)
	for(Faces_iterator jt = this->faces_begin(*it); jt != this->faces_end(*it); jt++)
	  if(*jt == v)
	    *out = *it;
      return out;
    }                                                                                                                                        
                                                                                                                                             
    template <class MorseFunction, class StableManifoldTraits>                                                                              
    template <class InputIterator, class OutputIterator>                                                                                
    OutputIterator                                                                                                                          
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::        
    get_common_cofaces(InputIterator begin, InputIterator end, OutputIterator out)const                                                   
    {                                                                                                                                       
      //if less than 2 faces, no common coface:
      if(std::distance(begin, end) < 2)
	return out;

      //For each coface, if all critical vertices are faces of this coface, take this coface
      for(Cofaces_iterator it = this->cofaces_begin(*begin); it != this->cofaces_end(*begin); it++)
	{
	  bool is_common_coface = true;
	  for(InputIterator jt = begin; jt != end && is_common_coface; jt++)
	    if(!this->is_face_of(*jt, *it))
	      is_common_coface = false;
	  if(is_common_coface)
	    *out = *it;
	}

      return out;                                                                                                                           
    }           

    template <class MorseFunction, class StableManifoldTraits>
    void
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    add_point_to_stable_manifold(const Point& p, Critical_vertex u)
    {
      assert(!((*this->m_Morse_function)(p) < this->get_lower_bound_of_stable_manifold(u)));

      FT upper_bound = (*this->m_Morse_function)(p);
      StableManifoldTraits::add_point(p, this->get_stable_manifold(u));
      if(this->get_upper_bound_of_stable_manifold(u) < upper_bound)
	this->m_dag[u].upper_bound = upper_bound;
    }

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::Stable_manifold&
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    get_stable_manifold(Critical_vertex u)
    {
      return this->m_dag[u].stable_manifold;
    }

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::FT
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    get_lower_bound_of_stable_manifold(Critical_vertex u)
    {
      return this->get_Morse_function_value(u);
    }

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::FT
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    get_upper_bound_of_stable_manifold(Critical_vertex u)
    {
      if(this->is_pure_abstract_critical_vertex(u) && this->get_stable_manifold(u).size() == 0) 
	return this->get_lower_bound_of_stable_manifold(u);
      else
	return this->m_dag[u].upper_bound;
    }

    template <class MorseFunction, class StableManifoldTraits>
    void
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    set_Morse_function(Morse_function& function)
    {
      assert(this->m_dag.get_number_of_vertices() == 0);
      if(this->m_is_internal_Morse_function)
	{
	  delete this->m_Morse_function;
	  this->m_is_internal_Morse_function = false;
	}
      this->m_Morse_function = &function;
    }

    template <class MorseFunction, class StableManifoldTraits>
    MorseFunction&
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    get_Morse_function(void)
    {
      return *this->m_Morse_function;
    }

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::FT    
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    get_Morse_function_value(const Point& p)
    {
      return (*this->m_Morse_function)(p);
    }

    template <class MorseFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::FT    
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    get_Morse_function_value(Critical_vertex u)
    {
      assert(!this->is_pure_abstract_critical_vertex(u) || this->get_number_of_faces(u) > 0);
      //if pure abstract critical vertex, the best estimation is the max of lower bounds of the faces of u.
      if(this->is_abstract_critical_vertex(u))
	return this->m_dag[u].lower_bound;
      else
	{
	  assert(this->m_Morse_function != NULL);
	  return (*this->m_Morse_function)(this->m_dag[u].critical_point);
	}
    }

    template <class MorseFunction, class StableManifoldTraits>
    void
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    cancel_pair(Critical_vertex u, Critical_vertex v)
    {
      //assert(this->get_Morse_index(u) == 0 && this->get_Morse_index(v) == 1);
      assert(this->is_face_of(u, v));

      //See paper of Cazals and Cohen-Steiner Nov. 2010
      //get all the cofaces C of u and all faces F of v:
      //-- if c in C is a coface of f in F, we remove the edge between c and f,
      //-- otherwise we add the edge.
      //Finally, we remove u and v.
      
      // Collect cofaces of u
      std::vector<Critical_vertex> C;
      for(Cofaces_iterator it = this->cofaces_begin(u); it != this->cofaces_end(u); it++){
	  assert(this->get_number_of_faces(*it) > 1);
	  C.push_back(*it);
	}
      // Collect faces of v
      std::vector<Critical_vertex> F;
      for(Faces_iterator it = this->faces_begin(v); it != this->faces_end(v); it++)
	F.push_back(*it);	    

      for(unsigned j = 0; j < F.size(); j++){
	  for(unsigned i = 0; i < C.size(); i++)
	    if(!this->is_face_of(F[j], C[i]))
	      {
		////Be sure that all edges that are added do not involve u and v.
		assert(F[j] != u && C[i] != v);
		this->m_dag.add_edge(C[i], F[j]);
	      }
	}
      
      assert(1 < F.size());

      //In case of monkey saddles, we merge the stable manifolds in the one of lowest minimum.
      // Amidst F: find lowest minimum
      Critical_vertex lowest_minimum = F[0];
      for(unsigned i = 1; i < F.size(); i++)
	if(this->get_Morse_function_value(F[i]) < this->get_Morse_function_value(lowest_minimum))
	  lowest_minimum = F[i];
      
      //case where incident minima at are same height and u is F[0]:
      if(lowest_minimum == u && F[0] == u)
	lowest_minimum = F[1];
      assert(lowest_minimum != u);

      // Reassign point of u to lowest min of the faces F
      if(!this->is_abstract_critical_vertex(u))
	this->add_point_to_stable_manifold(this->get_critical_point(u), lowest_minimum);
      // Reassign stable manifold of u to that of lowest minimum
      StableManifoldTraits::merge_in(this->get_stable_manifold(u), this->get_stable_manifold(lowest_minimum));
      
      if(this->get_upper_bound_of_stable_manifold(lowest_minimum) < this->get_upper_bound_of_stable_manifold(u))
	this->m_dag[lowest_minimum].upper_bound = this->get_upper_bound_of_stable_manifold(u);

      this->m_dag.clear_vertex(u);
      this->m_dag.remove_vertex(u);

      //For each affected 1-saddle, if the 1-saddle has only one
      //remaining incident minimum, it is not anymore a 1-saddle. See
      //the example of two minima linked by two 1-saddles: if one
      //removes a pair (minimum, 1-saddle), the second 1-saddle is not
      //anymore a 1-saddle.
      for(unsigned i = 0; i < C.size(); i++)
	if(this->get_number_of_faces(C[i]) == 1)
	  {
	    if (!m_skip_saddle_SM){
	      // Reassign point of C[i] to lowest min of the faces F
	      if(!this->is_abstract_critical_vertex(C[i]))
		this->add_point_to_stable_manifold(this->get_critical_point(C[i]), lowest_minimum);
	      // Reassign stable manifold of C[i] to that of lowest minimum
	      StableManifoldTraits::merge_in(this->get_stable_manifold(C[i]), this->get_stable_manifold(lowest_minimum));
	    }

	    // Update upper bound
	    if(this->get_upper_bound_of_stable_manifold(lowest_minimum) < this->get_upper_bound_of_stable_manifold(C[i]))
	      this->m_dag[lowest_minimum].upper_bound = this->get_upper_bound_of_stable_manifold(C[i]);
	    
	    this->m_dag.clear_vertex(C[i]);
	    this->m_dag.remove_vertex(C[i]);
	  }
    }

    template <class MorseFunction, class StableManifoldTraits>
    template <class Archive>
    void
    T_Morse_Smale_Witten_chain_complex<MorseFunction, StableManifoldTraits>::
    serialize(Archive& ar, unsigned BOOST_PFTO int version)
    {
      ar & boost::serialization::make_nvp("MSW-graph-DAG", this->m_dag);  
    }

  }//end namespace GT

}//end namespace SBL


#endif

