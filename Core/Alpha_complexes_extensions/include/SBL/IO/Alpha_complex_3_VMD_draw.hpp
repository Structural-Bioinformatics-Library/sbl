#ifndef _SBL_IO_ALPHA_COMPLEX_3_VMD_DRAW_HPP_
#define _SBL_IO_ALPHA_COMPLEX_3_VMD_DRAW_HPP_

/** \file Alpha_complex_3_VMD_draw.hpp
   \brief Enriched 3D Weighted alpha-complex with VMD draw.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 4\n

   <b>Dependency list</b>:

   \li SBL/GT/Weighted_alpha_complex_extension_3.hpp
 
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

#ifndef _SBL_IO_REGULAR_TRIANGULATION_3_VMD_DRAW_HPP_
#include <SBL/IO/Regular_triangulation_3_VMD_draw.hpp>
#endif

#ifndef _SBL_GT_WEIGHTED_ALPHA_COMPLEX_EXTENSION_3_HPP_
#include <SBL/GT/Weighted_alpha_complex_extension_3.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    template <class Drawer, class Gt, class Vb>
    struct VMD_draw<Drawer, CGAL::Fixed_alpha_shape_vertex_base_3<Gt, Vb> >
    {

      inline VMD_draw(Drawer& drawer, const CGAL::Fixed_alpha_shape_vertex_base_3<Gt, Vb>& v)
      {
    	VMD_draw<Drawer, Vb>(drawer, v);
      }

      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
    	VMD_draw<Drawer, Vb>(drawer, range);
      }
    };

    template <class Drawer, class Gt, class Cb, class Allocator, bool Const>
    struct VMD_draw<Drawer, CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Fixed_alpha_shape_cell_base_3<Gt, Cb>, Allocator>, Const>, int, int> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Fixed_alpha_shape_cell_base_3<Gt, Cb>, Allocator>, Const>, int, int>& e)
      {
	Cb* c = &*e.first;
	CGAL::internal::CC_iterator<CGAL::Compact_container<Cb, Allocator>, Const> cc(c);
	VMD_draw<Drawer, CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<Cb, Allocator>, Const>, int, int> >(drawer, CGAL::make_triple(cc, e.second, e.third));
      }
    };

    template <class Drawer, class Gt, class Cb, class Allocator, bool Const>
    struct VMD_draw<Drawer, std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Fixed_alpha_shape_cell_base_3<Gt, Cb>, Allocator>, Const>, int> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Fixed_alpha_shape_cell_base_3<Gt, Cb>, Allocator>, Const>, int>& f)
      {
	Cb* c = &*f.first;
	CGAL::internal::CC_iterator<CGAL::Compact_container<Cb, Allocator>, Const> cc(c);
	VMD_draw<Drawer, std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<Cb, Allocator>, Const>, int> >(drawer, std::make_pair(cc, f.second));
      }
    };

    template <class Drawer, class Dt>
    struct VMD_draw<Drawer, CGAL::Fixed_alpha_shape_3<Dt>*>
    {
      inline VMD_draw(Drawer& drawer, const CGAL::Fixed_alpha_shape_3<Dt>* A)
      {
	for(typename CGAL::Fixed_alpha_shape_3<Dt>::Finite_edges_iterator it = A->finite_edges_begin();
	    it != A->finite_edges_end(); it++)
     	  if(A->classify(*it) != CGAL::Fixed_alpha_shape_3<Dt>::EXTERIOR)
	    VMD_draw<Drawer, typename CGAL::Fixed_alpha_shape_3<Dt>::Edge>(drawer, *it);
	
	for(typename CGAL::Fixed_alpha_shape_3<Dt>::Finite_facets_iterator it = A->finite_facets_begin();
	    it != A->finite_facets_end(); it++)
     	  if(A->classify(*it) != CGAL::Fixed_alpha_shape_3<Dt>::EXTERIOR)
	    VMD_draw<Drawer, typename CGAL::Fixed_alpha_shape_3<Dt>::Facet>(drawer, *it);
      }
    };

    //drawing the dual of edges
    template <class Drawer, class Dt>
    struct VMD_draw<Drawer, std::pair<const CGAL::Fixed_alpha_shape_3<Dt>*, typename CGAL::Fixed_alpha_shape_3<Dt>::Edge> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const std::pair<const CGAL::Fixed_alpha_shape_3<Dt>*, typename CGAL::Fixed_alpha_shape_3<Dt>::Edge>& edge_dual)
      {	
	typename Dt::Cell_handle c(&*edge_dual.second.first);
	VMD_draw<Drawer, std::pair<const Dt*, typename Dt::Edge> >(drawer, std::make_pair(edge_dual.first, CGAL::make_triple(c, edge_dual.second.second, edge_dual.second.third)));
      }
      
      template <class InputIterator>
      inline VMD_draw(Drawer& drawer,  const std::pair<InputIterator, InputIterator>& range)
      {	
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };

    //drawing the dual of facets
    template <class Drawer, class Dt>
    struct VMD_draw<Drawer, std::pair<const CGAL::Fixed_alpha_shape_3<Dt>*, typename CGAL::Fixed_alpha_shape_3<Dt>::Facet> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const std::pair<const CGAL::Fixed_alpha_shape_3<Dt>*, typename CGAL::Fixed_alpha_shape_3<Dt>::Facet>& facet_dual)
      {	
	typename Dt::Cell_handle c(&*facet_dual.second.first);
	VMD_draw<Drawer, std::pair<const Dt*, typename Dt::Facet> >(drawer, std::make_pair(facet_dual.first, std::make_pair(c, facet_dual.second.second)));
      }
      
      template <class InputIterator>
      inline VMD_draw(Drawer& drawer,  const std::pair<InputIterator, InputIterator>& range)
      {	
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };

    template <class Drawer, class Gt, class Vb, class ExactAlphaComparisonTag, class Weight_tag>
    struct VMD_draw<Drawer, CGAL::Alpha_shape_vertex_base_3<Gt, Vb, ExactAlphaComparisonTag, Weight_tag> >
    {

      inline VMD_draw(Drawer& drawer, const CGAL::Alpha_shape_vertex_base_3<Gt, Vb, ExactAlphaComparisonTag, Weight_tag>& v)
      {
	VMD_draw<Drawer, Vb>(drawer, v);
      }

      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
    	VMD_draw<Drawer, Vb>(drawer, range);
      }

    };

    template <class Drawer, class Gt, class Cb, class ExactAlphaComparisonTag, class Weight_tag, class Allocator, bool Const>
    struct VMD_draw<Drawer, CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Alpha_shape_cell_base_3<Gt, Cb, ExactAlphaComparisonTag, Weight_tag>, Allocator>, Const>, int, int> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Alpha_shape_cell_base_3<Gt, Cb, ExactAlphaComparisonTag, Weight_tag>, Allocator>, Const>, int, int>& e)
      {
	Cb* c = &*e.first;
	CGAL::internal::CC_iterator<CGAL::Compact_container<Cb, Allocator>, Const> cc(c);
	VMD_draw<Drawer, CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<Cb, Allocator>, Const>, int, int> >(drawer, CGAL::make_triple(cc, e.second, e.third));
      }
    };

    template <class Drawer, class Gt, class Cb, class ExactAlphaComparisonTag, class Weight_tag, class Allocator, bool Const>
    struct VMD_draw<Drawer, std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Alpha_shape_cell_base_3<Gt, Cb, ExactAlphaComparisonTag, Weight_tag>, Allocator>, Const>, int> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Alpha_shape_cell_base_3<Gt, Cb, ExactAlphaComparisonTag, Weight_tag>, Allocator>, Const>, int>& f)
      {
	Cb* c = &*f.first;
	CGAL::internal::CC_iterator<CGAL::Compact_container<Cb, Allocator>, Const> cc(c);
	VMD_draw<Drawer, std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<Cb, Allocator>, Const>, int> >(drawer, std::make_pair(cc, f.second));
      }
    };

    template <class Drawer, class Dt, class ExactAlphaComparisonTag>
    struct VMD_draw<Drawer, CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*>
    {
      inline VMD_draw(Drawer& drawer, 
		      const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>* A)
      {
	for(typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Finite_edges_iterator it = A->finite_edges_begin();
	    it != A->finite_edges_end(); it++)
     	  if(A->classify(*it) != CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::EXTERIOR)
	    VMD_draw<Drawer, typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Edge>(drawer, *it);
	
	for(typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Finite_facets_iterator it = A->finite_facets_begin();
	    it != A->finite_facets_end(); it++)
     	  if(A->classify(*it) != CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::EXTERIOR)
	    VMD_draw<Drawer, typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Facet>(drawer, *it);
      }
    };

    //drawing the dual of edges
    template <class Drawer, class Dt, class ExactAlphaComparisonTag>
    struct VMD_draw<Drawer, std::pair<const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*, typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Edge> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const std::pair<const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*, typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Edge>& edge_dual)
      {	
	typename Dt::Cell_handle c(&*edge_dual.second.first);
	VMD_draw<Drawer, std::pair<const Dt*, typename Dt::Edge> >(drawer, std::make_pair(edge_dual.first, CGAL::make_triple(c, edge_dual.second.second, edge_dual.second.third)));
      }
      
      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };

    //drawing the dual of facets
    template <class Drawer, class Dt, class ExactAlphaComparisonTag>
    struct VMD_draw<Drawer, std::pair<const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*, typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Facet> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const std::pair<const CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>*, typename CGAL::Alpha_shape_3<Dt, ExactAlphaComparisonTag>::Facet>& facet_dual)
      {	
	typename Dt::Cell_handle c(&*facet_dual.second.first);
	VMD_draw<Drawer, std::pair<const Dt*, typename Dt::Facet> >(drawer, std::make_pair(facet_dual.first, std::make_pair(c, facet_dual.second.second)));
      }
      
      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
	for(InputIterator it = range.first; it != range.second; it++)
	  drawer << *it;
      }
    };

  }//end namespace IO

}//end namespace SBL

#endif
