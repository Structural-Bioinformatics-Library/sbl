#ifndef _SBL_GT_IO_WEIGHTED_ALPHA_COMPLEX_3_VMD_DRAW_HPP_
#define _SBL_GT_IO_WEIGHTED_ALPHA_COMPLEX_3_VMD_DRAW_HPP_

/** \file Weighted_alpha_complex_3_VMD_draw.hpp
   \brief Enriched 3D Weighted alpha-complex with VMD draw.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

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

#include <SBL/IO/Regular_triangulation_3_VMD_draw.hpp>

namespace SBL
{

  namespace IO
  {

    template <class Drawer, class Gt, class Vb>
    struct VMD_draw<Drawer, CGAL::Fixed_alpha_shape_vertex_base_3<Gt, Vb> >
    {

      inline VMD_draw(Drawer& drawer, const CGAL::Fixed_alpha_shape_vertex_base_3<Gt, Vb>& v)
      {
	VMD_draw<Drawer, typename Gt::Point_3>(drawer, v.point());
      }

    };

    template <class Drawer, class Gt, class Cb, class Allocator, bool Const>
    struct VMD_draw<Drawer, CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Fixed_alpha_shape_cell_base_3<Gt, Cb>, Allocator>, Const>, int, int> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Fixed_alpha_shape_cell_base_3<Gt, Cb>, Allocator>, Const>, int, int>& e)
      {
	VMD_draw<Drawer, std::pair<typename Gt::Point_3, typename Gt::Point_3> >(drawer, std::make_pair(e.first->vertex(e.second)->point(), e.first->vertex(e.third)->point()));
      }
    };

    template <class Drawer, class Gt, class Cb, class Allocator, bool Const>
    struct VMD_draw<Drawer, std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Fixed_alpha_shape_cell_base_3<Gt, Cb>, Allocator>, Const>, int> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Fixed_alpha_shape_cell_base_3<Gt, Cb>, Allocator>, Const>, int>& f)
      {
	VMD_draw<Drawer, CGAL::Triple<typename Gt::Point_3, typename Gt::Point_3, typename Gt::Point_3> >
	  (drawer, CGAL::make_triple(f.first->vertex((f.second + 1) % 4)->point(),
				     f.first->vertex((f.second + 2) % 4)->point(),
				     f.first->vertex((f.second + 3) % 4)->point()));
      }
    };

    template <class Drawer, class Dt>
    struct VMD_draw<Drawer, CGAL::Fixed_alpha_shape_3<Dt>*>
    {
      inline VMD_draw(Drawer& drawer, 
		      const CGAL::Fixed_alpha_shape_3<Dt>* A)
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



    template <class Drawer, class Gt, class Vb, class ExactAlphaComparisonTag, class Weight_tag>
    struct VMD_draw<Drawer, CGAL::Alpha_shape_vertex_base_3<Gt, Vb, ExactAlphaComparisonTag, Weight_tag> >
    {

      inline VMD_draw(Drawer& drawer, const CGAL::Alpha_shape_vertex_base_3<Gt, Vb, ExactAlphaComparisonTag, Weight_tag>& v)
      {
	VMD_draw<Drawer, typename Gt::Point_3>(drawer, v.point());
      }

    };

    template <class Drawer, class Gt, class Cb, class ExactAlphaComparisonTag, class Weight_tag, class Allocator, bool Const>
    struct VMD_draw<Drawer, CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Alpha_shape_cell_base_3<Gt, Cb, ExactAlphaComparisonTag, Weight_tag>, Allocator>, Const>, int, int> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Alpha_shape_cell_base_3<Gt, Cb, ExactAlphaComparisonTag, Weight_tag>, Allocator>, Const>, int, int>& e)
      {
	VMD_draw<Drawer, std::pair<typename Gt::Point_3, typename Gt::Point_3> >(drawer, std::make_pair(e.first->vertex(e.second)->point(), e.first->vertex(e.third)->point()));
      }
    };

    template <class Drawer, class Gt, class Cb, class ExactAlphaComparisonTag, class Weight_tag, class Allocator, bool Const>
    struct VMD_draw<Drawer, std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Alpha_shape_cell_base_3<Gt, Cb, ExactAlphaComparisonTag, Weight_tag>, Allocator>, Const>, int> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Alpha_shape_cell_base_3<Gt, Cb, ExactAlphaComparisonTag, Weight_tag>, Allocator>, Const>, int>& f)
      {
	VMD_draw<Drawer, CGAL::Triple<typename Gt::Point_3, typename Gt::Point_3, typename Gt::Point_3> >
	  (drawer, CGAL::make_triple(f.first->vertex((f.second + 1) % 4)->point(),
				     f.first->vertex((f.second + 2) % 4)->point(),
				     f.first->vertex((f.second + 3) % 4)->point()));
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

  }//end namespace IO

}//end namespace SBL

#endif
