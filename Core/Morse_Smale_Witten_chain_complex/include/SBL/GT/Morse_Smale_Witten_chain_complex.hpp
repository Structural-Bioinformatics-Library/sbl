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
    T_Morse_Smale_Witten_chain_complex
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

      inline void connect_critical_vertices(Critical_vertex u, Critical_vertex v);

      inline unsigned get_number_of_critical_vertices(void)const;

      inline unsigned get_number_of_critical_vertices(Index_type k)const;

      inline Critical_vertices_iterator critical_vertices_begin(void)const;

      inline Critical_vertices_iterator critical_vertices_end(void)const;

      inline unsigned get_number_of_faces(Critical_vertex u);

      inline Faces_iterator faces_begin(Critical_vertex u)const;

      inline Faces_iterator faces_end(Critical_vertex u)const;

      inline unsigned get_number_of_cofaces(Critical_vertex u);

      inline Cofaces_iterator cofaces_begin(Critical_vertex u)const;

      inline Cofaces_iterator cofaces_end(Critical_vertex u)const;

      //! @}
      //! \name Levelsets
      //! @{  



      //! @}
      //! \name Simplification
      //! @{  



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
    add_critical_vertex(const Point& p, Index_type k)
    {
      assert(k > 0);
      while(this->m_dag.get_number_of_layers() < k)
	this->m_dag.increment_maximal_height();
      return this->m_dag.add_vertex(k - 1);
    }

    template <class HeightFunction, class StableManifoldTraits>
    void
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    connect_critical_vertices(Critical_vertex u, Critical_vertex v)
    {
      assert(this->get_index(u) == this->get_index(v) + 1);
      assert(this->get_number_of_faces(u) < this->get_index()== this->get_index(v) + 1);
      this->m_dag.add_edge(u, v);
    }

    template <class HeightFunction, class StableManifoldTraits>
    typename T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::Index_type
    T_Morse_Smale_Witten_chain_complex<HeightFunction, StableManifoldTraits>::
    get_index(Critical_vertex u)const
    {
      return this->m_dag.get_height(u) + 1;
    }

    inline unsigned get_number_of_critical_vertices(void)const;

    inline unsigned get_number_of_critical_vertices(Index_type k)const;

    inline Critical_vertices_iterator critical_vertices_begin(void)const;

    inline Critical_vertices_iterator critical_vertices_end(void)const;

    inline unsigned get_number_of_faces(Critical_vertex u);

    inline Faces_iterator faces_begin(Critical_vertex u)const;

    inline Faces_iterator faces_end(Critical_vertex u)const;

    inline unsigned get_number_of_cofaces(Critical_vertex u);

    inline Cofaces_iterator cofaces_begin(Critical_vertex u)const;

    inline Cofaces_iterator cofaces_end(Critical_vertex u)const;

  }//end namespace GT

}//end namespace SBL


#endif

