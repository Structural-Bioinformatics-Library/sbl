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
#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_SIDE_HPP_
#define _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_SIDE_HPP_

/** \file Union_of_balls_boundary_3_side.hpp
   \brief Predicate checking that a point is in or out of the union of 3D balls.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> :

   \li SBL/CADS/Union_find.hpp
 
   <b>External Dependency list</b> : None\n
*/

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _CGAL_ENUM_H_
#define _CGAL_ENUM_H_
#include <CGAL/enum.h>
#endif

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif

namespace SBL
{

  namespace GT
  {

    //List of classes
    template <class AlphaComplex3, bool EXTERIOR_TAG>  class T_Union_of_balls_boundary_3_side;   

    /**
       \sbl_add_package_main_class{Union_of_balls_boundary_3,T_Union_of_balls_boundary_3_side
       ,
       Construction of the mesh of the union of 3D balls such that any point at the surface of the union of balls has a point of the mesh in its epsilon-neighborhood.,
     
       \details It is a predicate that decides if a point belongs to the
       interior of the boundary of the union of balls. A tag allows to
       modify the behaviour of the predicate\, and to check that a point
       is in the interior or the exterior boundary of the union of balls.

       It works as follows: we search the tetrahedron that contains the
       query point. If the tetrahedron is interior\, then the query point
       is inside an input ball and then belongs to the interior of the
       union of balls.

       Assume that the tetrahedron is exterior; we search the closest
       power vertex v to the power point (p\, 0): p is inside the ball
       associated to v\, on the boundary or outside. In the two latter
       cases it is out of any other ball (since v is the closest power
       vertex to (p\, 0)). Then we can decide when p belongs to the
       interior of the union of balls or not.

       If the tag is set to true\, at the last step\, we just have to
       check that the tetrahedron that contains the query point is
       connected to an infinite tetrahedron through exterior
       facets. This is done by using an Union-Find algorithm.   
       }  
    */
    template<class AlphaComplex3, bool EXTERIOR_TAG = true>
    class T_Union_of_balls_boundary_3_side
    {

      //! \name Public Types
      //! @{
      
    public:

      typedef T_Union_of_balls_boundary_3_side
      <AlphaComplex3, EXTERIOR_TAG>                           Self;

      typedef typename AlphaComplex3::Geom_traits::Kernel     Geometric_kernel;

      typedef typename Geometric_kernel::FT                   FT;

      typedef typename Geometric_kernel::Point_3              Point_3;

    private:

      typedef typename AlphaComplex3::Vertex_handle           Vertex_handle;

      typedef typename AlphaComplex3::Cell_handle             Cell_handle;

      typedef typename AlphaComplex3::Point                   Weighted_point;

      typedef CADS::T_Union_find_contains<Cell_handle>        Union_find_engine;

      typedef typename Union_find_engine::
      Vertex*                                                 UF_vertex_handle;

      typedef std::map<Cell_handle, UF_vertex_handle>         Cell_to_uf_map;

      //! @}
      //! \name Attributes
      //! @{

    private:

      const AlphaComplex3*            m_Ac_ptr;

      Union_find_engine               m_uf;

      Cell_to_uf_map                  m_cells_to_uf;

      int                             m_infinite_index;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Union_of_balls_boundary_3_side(const AlphaComplex3& Ac);

      //! @}
      //! \name Functor
      //! @{

    public:

      //! \details The positive side is outside, the negative side is inside.
      inline CGAL::Sign operator()(const Point_3& p)const;

      //! @}
      //! \name Queries
      //! @{

    private:

      inline CGAL::Sign is_in_nearest_ball(const Point_3& p, Cell_handle cell)const;

      //! @}
      //! \name Union-Find
      //! @{

    private:

      void prepare_union_find(void);

      void run_union_find(void);

      //! @}

    };//end class T_Union_of_balls_boundary_3_side

    //Implementation

    template<class AlphaComplex3, bool EXTERIOR_TAG>
    T_Union_of_balls_boundary_3_side<AlphaComplex3, EXTERIOR_TAG>::
    T_Union_of_balls_boundary_3_side(const AlphaComplex3& Ac)
      : m_Ac_ptr(&Ac)
    {
      if(EXTERIOR_TAG)
	{
	  this->prepare_union_find();
	  this->run_union_find();
	}
    }

    template<class AlphaComplex3, bool EXTERIOR_TAG>
    CGAL::Sign
    T_Union_of_balls_boundary_3_side<AlphaComplex3, EXTERIOR_TAG>::
    operator()(const Point_3& p)const
    {   

      typename AlphaComplex3::Locate_type lt;
      int li, lj;
      Cell_handle cell = this->m_Ac_ptr->locate(p, lt, li, lj);

      if(lt == AlphaComplex3::OUTSIDE_AFFINE_HULL)
	{   
	  return CGAL::ON_POSITIVE_SIDE;
	}

      if(lt == AlphaComplex3::OUTSIDE_CONVEX_HULL)
	{   
	  return this->is_in_nearest_ball(p, cell);
	}

      if(lt == AlphaComplex3::VERTEX)
	{   
	  return CGAL::ON_NEGATIVE_SIDE;
	}


      if(lt == AlphaComplex3::EDGE &&
	 this->m_Ac_ptr->classify(typename AlphaComplex3::Edge(cell, li, lj)) != AlphaComplex3::EXTERIOR)
	{   
	  return CGAL::ON_NEGATIVE_SIDE;
	}


      if(lt == AlphaComplex3::FACET &&
	 this->m_Ac_ptr->classify(typename AlphaComplex3::Facet(cell, li)) != AlphaComplex3::EXTERIOR)
	{   
	  return CGAL::ON_NEGATIVE_SIDE;
	}


      if(lt == AlphaComplex3::CELL &&
	 this->m_Ac_ptr->classify(cell) != AlphaComplex3::EXTERIOR)
	{   
	  return CGAL::ON_NEGATIVE_SIDE;
	}


      //here I am necessarily on a finite k-simplex (k > 0) that is
      //exterior
      if(EXTERIOR_TAG)
	if(this->m_uf.const_find_set(const_cast<UF_vertex_handle>(this->m_cells_to_uf.find(cell)->second)) !=
	   this->m_uf.const_find_set(const_cast<UF_vertex_handle>(this->m_uf[this->m_infinite_index])))
	  return CGAL::ON_NEGATIVE_SIDE;

      return this->is_in_nearest_ball(p, cell);
    
    }

    template<class AlphaComplex3, bool EXTERIOR_TAG>
    CGAL::Sign
    T_Union_of_balls_boundary_3_side<AlphaComplex3, EXTERIOR_TAG>::
    is_in_nearest_ball(const Point_3& p, Cell_handle cell)const
    {

      Vertex_handle v = this->m_Ac_ptr->nearest_power_vertex(Weighted_point(p, 0), cell);

      FT d = CGAL::squared_distance(v->point().point(), p);

      if(d > v->point().weight())
	return CGAL::ON_POSITIVE_SIDE;
      else if (d < v->point().weight())
	return CGAL::ON_NEGATIVE_SIDE;
      else
	return CGAL::ON_ORIENTED_BOUNDARY;
    }

    template<class AlphaComplex3, bool EXTERIOR_TAG>
    void
    T_Union_of_balls_boundary_3_side<AlphaComplex3, EXTERIOR_TAG>::
    prepare_union_find(void)
    {

      for(typename AlphaComplex3::All_cells_iterator 
	    it = this->m_Ac_ptr->all_cells_begin();
	  it != this->m_Ac_ptr->all_cells_end(); it++)
	if(this->m_Ac_ptr->classify(it) == AlphaComplex3::EXTERIOR)
	  this->m_cells_to_uf.insert(std::make_pair(it, this->m_uf.make_set(it)));
    
    }

    template<class AlphaComplex3, bool EXTERIOR_TAG>
    void
    T_Union_of_balls_boundary_3_side<AlphaComplex3, EXTERIOR_TAG>::
    run_union_find(void)
    {
      this->m_infinite_index = -1;
      for(unsigned i = 0; i < this->m_uf.get_number_of_vertices(); i++)
	if(this->m_Ac_ptr->is_infinite(this->m_uf[i]->data()))
	  {
	    if(this->m_infinite_index < 0)
	      this->m_infinite_index = i;
	    else
	      this->m_uf.union_sets(this->m_uf[this->m_infinite_index], 
				    this->m_uf[i]);
	  }

      for(typename AlphaComplex3::All_facets_iterator 
	    it = this->m_Ac_ptr->all_facets_begin();
	  it != this->m_Ac_ptr->all_facets_end(); it++)
	if(this->m_Ac_ptr->classify(*it) == AlphaComplex3::EXTERIOR)
	  this->m_uf.union_sets(this->m_cells_to_uf.find(it->first)->second,
				this->m_cells_to_uf.find(it->first->neighbor(it->second))->second);
    
    }

  }//end namespace GT

}//end namespace SBL

#endif
