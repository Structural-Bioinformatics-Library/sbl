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
#ifndef _SBL_IO_ALPHA_COMPLEX_3_MOLECULAR_DRAW_HPP_
#define _SBL_IO_ALPHA_COMPLEX_3_MOLECULAR_DRAW_HPP_

/** \file Alpha_complex_3_molecular_draw.hpp
   \brief Enriched 3D Weighted alpha-complex with molecular draw.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 4\n

   <b>Dependency list</b>:

   \li SBL/IO/Regular_triangulation_3_molecular_draw.hpp

   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _CGAL_ALPHA_SHAPE_3_H_
#define _CGAL_ALPHA_SHAPE_3_H_
#include <CGAL/Alpha_shape_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_3_H_
#include <CGAL/Fixed_alpha_shape_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_VERTEX_BASE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_VERTEX_BASE_3_H_
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_CELL_BASE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_CELL_BASE_3_H_
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#endif

#ifndef _SBL_IO_REGULAR_TRIANGULATION_3_MOLECULAR_DRAW_HPP_
#include <SBL/IO/Regular_triangulation_3_molecular_draw.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //! Uses the Molecular drawer of the base vertex of the fixed 3D \sbl_eql{\alpha}-complex.
    template <class Drawer, class Gt, class Vb>
    class Molecular_draw<Drawer, CGAL::Fixed_alpha_shape_vertex_base_3<Gt, Vb> >
    {
    public:

      inline Molecular_draw(Drawer& drawer, const CGAL::Fixed_alpha_shape_vertex_base_3<Gt, Vb>& v)
      {
    	Molecular_draw<Drawer, Vb>(drawer, v);
      }

      template <class InputIterator>
      inline Molecular_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
    	Molecular_draw<Drawer, Vb>(drawer, range);
      }
    };

    //! Draws in Molecular format the segment represented by the input edge of a fixed 3D \sbl_eql{\alpha}-complex.
    template <class Drawer, class Gt, class Cb, class Allocator, bool Const>
    class Molecular_draw<Drawer, CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Fixed_alpha_shape_cell_base_3<Gt, Cb>, Allocator>, Const>, int, int> >
    {
    public:
      inline Molecular_draw(Drawer& drawer, 
		      const CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Fixed_alpha_shape_cell_base_3<Gt, Cb>, Allocator>, Const>, int, int>& e)
      {
	Molecular_draw<Drawer, std::pair<typename Gt::Point, typename Gt::Point> >(drawer, std::make_pair(e.first->vertex(e.second)->point(),
												    e.first->vertex(e.third)->point()));
      }
    };

    //! Draws in Molecular format the triangle represented by the input facet of a fixed 3D \sbl_eql{\alpha}-complex.
    template <class Drawer, class Gt, class Cb, class Allocator, bool Const>
    class Molecular_draw<Drawer, std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Fixed_alpha_shape_cell_base_3<Gt, Cb>, Allocator>, Const>, int> >
    {
    public:
      inline Molecular_draw(Drawer& drawer, 
		      const std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Fixed_alpha_shape_cell_base_3<Gt, Cb>, Allocator>, Const>, int>& f)
      {
	Molecular_draw<Drawer, CGAL::Triple<typename Gt::Point, typename Gt::Point, typename Gt::Point> >
	  (drawer, CGAL::make_triple(f.first->vertex((f.second + 1) % 4)->point(),
				     f.first->vertex((f.second + 2) % 4)->point(),
				     f.first->vertex((f.second + 3) % 4)->point()));
      }
    };

    //! Draws in Molecular format the edges and facets of the input fixed 3D \sbl_eql{\alpha}-complex for its \sbl_eql{\alpha} value.
    template <class Drawer, class Dt>
    class Molecular_draw<Drawer, CGAL::Fixed_alpha_shape_3<Dt>*>
    {
    public:
      inline Molecular_draw(Drawer& drawer, const CGAL::Fixed_alpha_shape_3<Dt>* A)
      {
	for(typename CGAL::Fixed_alpha_shape_3<Dt>::Finite_edges_iterator it = A->finite_edges_begin();
	    it != A->finite_edges_end(); it++)
     	  if(A->classify(*it) != CGAL::Fixed_alpha_shape_3<Dt>::EXTERIOR)
	    Molecular_draw<Drawer, typename CGAL::Fixed_alpha_shape_3<Dt>::Edge>(drawer, *it);
	
	for(typename CGAL::Fixed_alpha_shape_3<Dt>::Finite_facets_iterator it = A->finite_facets_begin();
	    it != A->finite_facets_end(); it++)
     	  if(A->classify(*it) != CGAL::Fixed_alpha_shape_3<Dt>::EXTERIOR)
	    Molecular_draw<Drawer, typename CGAL::Fixed_alpha_shape_3<Dt>::Facet>(drawer, *it);
      }
    };

    //! Draws in Molecular format the facet dual of the input edge of a fixed 3D \sbl_eql{\alpha}-complex, using the underlaying Delaunay triangulation.
    template <class Drawer, class Dt>
    class Molecular_draw<Drawer, std::pair<const CGAL::Fixed_alpha_shape_3<Dt>*, typename CGAL::Fixed_alpha_shape_3<Dt>::Edge> >
    {
    public:
      inline Molecular_draw(Drawer& drawer, 
		      const std::pair<const CGAL::Fixed_alpha_shape_3<Dt>*, typename CGAL::Fixed_alpha_shape_3<Dt>::Edge>& edge_dual)
      {	
	Molecular_draw<Drawer, std::pair<const Dt*, typename Dt::Edge> >(drawer, std::make_pair(edge_dual.first, edge_dual.second));
      }
      
      template <class InputIterator>
      inline Molecular_draw(Drawer& drawer,  const std::pair<InputIterator, InputIterator>& range)
      {	
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };

    //! Draws in Molecular format the edge dual of the input facet of a fixed 3D \sbl_eql{\alpha}-complex, using the underlaying Delaunay triangulation.
    template <class Drawer, class Dt>
    class Molecular_draw<Drawer, std::pair<const CGAL::Fixed_alpha_shape_3<Dt>*, typename CGAL::Fixed_alpha_shape_3<Dt>::Facet> >
    {
    public:
      inline Molecular_draw(Drawer& drawer, 
		      const std::pair<const CGAL::Fixed_alpha_shape_3<Dt>*, typename CGAL::Fixed_alpha_shape_3<Dt>::Facet>& facet_dual)
      {	
	Molecular_draw<Drawer, std::pair<const Dt*, typename Dt::Facet> >(drawer, std::make_pair(facet_dual.first, facet_dual.second));
      }
      
      template <class InputIterator>
      inline Molecular_draw(Drawer& drawer,  const std::pair<InputIterator, InputIterator>& range)
      {	
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };

    //! Uses the Molecular drawer of the base vertex of the 3D \sbl_eql{\alpha}-complex.
    template <class Drawer, class Gt, class Vb, class ExactAlphaComparisonTag, class Weight_tag>
    class Molecular_draw<Drawer, CGAL::Alpha_shape_vertex_base_3<Gt, Vb, ExactAlphaComparisonTag, Weight_tag> >
    {
    public:

      inline Molecular_draw(Drawer& drawer, const CGAL::Alpha_shape_vertex_base_3<Gt, Vb, ExactAlphaComparisonTag, Weight_tag>& v)
      {
	Molecular_draw<Drawer, Vb>(drawer, v);
      }

      template <class InputIterator>
      inline Molecular_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
    	Molecular_draw<Drawer, Vb>(drawer, range);
      }

    };

    //! Draws in Molecular format the segment represented by the input edge of a 3D \sbl_eql{\alpha}-complex.
    template <class Drawer, class Gt, class Cb, class ExactAlphaComparisonTag, class Weight_tag, class Allocator, bool Const>
    class Molecular_draw<Drawer, CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Alpha_shape_cell_base_3<Gt, Cb, ExactAlphaComparisonTag, Weight_tag>, Allocator>, Const>, int, int> >
    {
    public:
      inline Molecular_draw(Drawer& drawer, 
		      const CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Alpha_shape_cell_base_3<Gt, Cb, ExactAlphaComparisonTag, Weight_tag>, Allocator>, Const>, int, int>& e)
      {
	Molecular_draw<Drawer, std::pair<typename Gt::Point, typename Gt::Point> >(drawer, std::make_pair(e.first->vertex(e.second)->point(),
												    e.first->vertex(e.third)->point()));
      }
    };

    //! Draws in Molecular format the triangle represented by the input facet of a 3D \sbl_eql{\alpha}-complex.
    template <class Drawer, class Gt, class Cb, class ExactAlphaComparisonTag, class Weight_tag, class Allocator, bool Const>
    class Molecular_draw<Drawer, std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Alpha_shape_cell_base_3<Gt, Cb, ExactAlphaComparisonTag, Weight_tag>, Allocator>, Const>, int> >
    {
    public:
      inline Molecular_draw(Drawer& drawer, 
		      const std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Alpha_shape_cell_base_3<Gt, Cb, ExactAlphaComparisonTag, Weight_tag>, Allocator>, Const>, int>& f)
      {
	Molecular_draw<Drawer, CGAL::Triple<typename Gt::Point, typename Gt::Point, typename Gt::Point> >
	  (drawer, CGAL::make_triple(f.first->vertex((f.second + 1) % 4)->point(),
				     f.first->vertex((f.second + 2) % 4)->point(),
				     f.first->vertex((f.second + 3) % 4)->point()));
      }
    };

    //! Draws in Molecular format the edges and facets of the input 3D \sbl_eql{\alpha}-complex for its \sbl_eql{\alpha} value.
    template <class Drawer, class Dt, class ExactAlphaComparisonTag>
    class Molecular_draw<Drawer, CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*>
    {
    public:
      inline Molecular_draw(Drawer& drawer, 
		      const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>* A)
      {
	for(typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Finite_edges_iterator it = A->finite_edges_begin();
	    it != A->finite_edges_end(); it++)
     	  if(A->classify(*it) != CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::EXTERIOR)
	    Molecular_draw<Drawer, typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Edge>(drawer, *it);

	for(typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Finite_facets_iterator it = A->finite_facets_begin();
	    it != A->finite_facets_end(); it++)
     	  if(A->classify(*it) != CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::EXTERIOR)
	    Molecular_draw<Drawer, typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Facet>(drawer, *it);
      }
    };

    //! Draws in Molecular format the facet dual of the input edge of a 3D \sbl_eql{\alpha}-complex, using the underlaying Delaunay triangulation.
    template <class Drawer, class Dt, class ExactAlphaComparisonTag>
    class Molecular_draw<Drawer, std::pair<const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*, typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Edge> >
    {
    public:
      inline Molecular_draw(Drawer& drawer, 
		      const std::pair<const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*, typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Edge>& edge_dual)
      {	
	Molecular_draw<Drawer, std::pair<const Dt*, typename Dt::Edge> >(drawer, std::make_pair(edge_dual.first, edge_dual.second));
      }
      
      template <class InputIterator>
      inline Molecular_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };

    //! Draws in Molecular format the edge dual of the input facet of a 3D \sbl_eql{\alpha}-complex, using the underlaying Delaunay triangulation.
    template <class Drawer, class Dt, class ExactAlphaComparisonTag>
    class Molecular_draw<Drawer, std::pair<const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*, typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Facet> >
    {
    public:
      inline Molecular_draw(Drawer& drawer, 
		      const std::pair<const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*, typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Facet>& facet_dual)
      {	
	Molecular_draw<Drawer, std::pair<const Dt*, typename Dt::Facet> >(drawer, std::make_pair(facet_dual.first, facet_dual.second));
      }
      
      template <class InputIterator>
      inline Molecular_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };

  }//end namespace IO

}//end namespace SBL

#endif
