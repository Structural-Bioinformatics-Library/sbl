#ifndef _SBL_GT_IO_REGULAR_TRIANGULATION_3_VMD_DRAW_HPP_
#define _SBL_GT_IO_REGULAR_TRIANGULATION_3_VMD_DRAW_HPP_

/** \file Regular_triangulation_3_VMD_draw.hpp
   \brief Enriched 3D Weighted alpha-complex with VMD draw.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 4\n

   <b>Dependency list</b>:

   \li SBL/GT/Regular_triangulation_extension_3.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _CGAL_REGULAR_TRIANGULATION_3_H_
#define _CGAL_REGULAR_TRIANGULATION_3_H_
#include <CGAL/Regular_triangulation_3.h>
#endif

#ifndef _SBL_IO_TRIANGULATION_3_VMD_DRAW_HPP_
#include <SBL/IO/Triangulation_3_VMD_draw.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    template <class Drawer, class Point, class Weight>
    struct VMD_draw<Drawer, CGAL::Weighted_point<Point, Weight> >
    {
      inline VMD_draw(Drawer& drawer, const CGAL::Weighted_point<Point, Weight>& p)
      {
	double x = CGAL::to_double(p.point().x());
	double y = CGAL::to_double(p.point().y());
	double z = CGAL::to_double(p.point().z());
	double w = CGAL::sqrt(CGAL::to_double(p.weight()));
	drawer << "graphics top sphere {" << x << " " << y << " " << z << "} radius " << w << " resolution " << drawer.get_vertex_resolution()
	       << "\n";
      }
    };

    template <class Drawer, class Point, class Weight>
    struct VMD_draw<Drawer, std::pair<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> > >
    {
      inline VMD_draw(Drawer& drawer, const std::pair<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> >& p)
      {
	VMD_draw<Drawer, std::pair<Point, Point> >(drawer, std::make_pair(p.first.point(), p.second.point()));
      }
    };

    template <class Drawer, class Point, class Weight>
    struct VMD_draw<Drawer, CGAL::Triple<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> > >
    {
      inline VMD_draw(Drawer& drawer, const CGAL::Triple<CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight>, CGAL::Weighted_point<Point, Weight> >& p)
      {
	VMD_draw<Drawer, CGAL::Triple<Point, Point, Point> >(drawer, CGAL::make_triple(p.first.point(), p.second.point(), p.third.point()));
      }
    }; 

    template <class Drawer, class Gt, class Cb, class Allocator, bool Const>
    struct VMD_draw<Drawer, CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Regular_triangulation_cell_base_3<Gt, Cb>, Allocator>, Const>, int, int> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const CGAL::Triple<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Regular_triangulation_cell_base_3<Gt, Cb>, Allocator>, Const>, int, int>& e)
      {
	VMD_draw<Drawer, std::pair<typename Gt::Point_3, typename Gt::Point_3> >(drawer, std::make_pair(e.first->vertex(e.second)->point(), e.first->vertex(e.third)->point()));
      }
    };

    template <class Drawer, class Gt, class Cb, class Allocator, bool Const>
    struct VMD_draw<Drawer, std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Regular_triangulation_cell_base_3<Gt, Cb>, Allocator>, Const>, int> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const std::pair<CGAL::internal::CC_iterator<CGAL::Compact_container<CGAL::Regular_triangulation_cell_base_3<Gt, Cb>, Allocator>, Const>, int>& f)
      {
	VMD_draw<Drawer, CGAL::Triple<typename Gt::Point_3, typename Gt::Point_3, typename Gt::Point_3> >
	  (drawer, CGAL::make_triple(f.first->vertex((f.second + 1) % 4)->point(),
				     f.first->vertex((f.second + 2) % 4)->point(),
				     f.first->vertex((f.second + 3) % 4)->point()));
      }
    };


    template <class Drawer, class Gt, class Tds>
    struct VMD_draw<Drawer, CGAL::Regular_triangulation_3<Gt, Tds>*>
    {
      inline VMD_draw(Drawer& drawer, const CGAL::Regular_triangulation_3<Gt, Tds>* triangulation)
      {
	for(typename CGAL::Regular_triangulation_3<Gt, Tds>::Finite_edges_iterator it = triangulation->finite_edges_begin();
	    it != triangulation->finite_edges_end(); it++)
	  VMD_draw<Drawer, typename CGAL::Regular_triangulation_3<Gt, Tds>::Edge>(drawer, *it);
	
	for(typename CGAL::Regular_triangulation_3<Gt, Tds>::Finite_facets_iterator it = triangulation->finite_facets_begin();
	    it != triangulation->finite_facets_end(); it++)
	  VMD_draw<Drawer, typename CGAL::Regular_triangulation_3<Gt, Tds>::Facet>(drawer, *it);
      }
    };

    //drawing the dual of edges
    template <class Drawer, class Gt, class Tds>
    struct VMD_draw<Drawer, std::pair<CGAL::Regular_triangulation_3<Gt, Tds>*, typename CGAL::Regular_triangulation_3<Gt, Tds>::Edge> >
    {
      inline VMD_draw(Drawer& drawer, 
		      const std::pair<CGAL::Regular_triangulation_3<Gt, Tds>*, typename CGAL::Regular_triangulation_3<Gt, Tds>::Edge>& edge_dual)
      {	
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
